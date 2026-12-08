#include "replay/checkpoint.hpp"

#include <array>
#include <charconv>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>

namespace thermal {
namespace {

constexpr std::size_t max_checkpoint = 40 * 1024 * 1024;
constexpr auto trailer_label = "checksum ";
constexpr std::size_t hex_width = 16;

std::string hex(std::uint64_t value) {
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::hex << std::setw(hex_width) << std::setfill('0') << value;
    return out.str();
}

std::uint64_t parse_hex(const std::string& word) {
    std::uint64_t value{};
    const auto parsed = std::from_chars(word.data(), word.data() + word.size(), value, 16);
    if (word.size() != hex_width || parsed.ec != std::errc{} || parsed.ptr != word.data() + word.size()) {
        throw std::runtime_error("invalid checkpoint digest");
    }
    return value;
}

std::string checked_body(std::istream& input) {
    std::string bytes;
    std::array<char, 4096> block{};
    while (input.read(block.data(), block.size()) || input.gcount()) {
        bytes.append(block.data(), static_cast<std::size_t>(input.gcount()));
        if (bytes.size() > max_checkpoint) {
            throw std::runtime_error("checkpoint exceeds 40 MiB");
        }
    }
    const auto trailer_size = std::char_traits<char>::length(trailer_label) + hex_width + 1;
    if (input.bad() || !input.eof() || bytes.size() <= trailer_size || bytes.back() != '\n') {
        throw std::runtime_error("incomplete checkpoint");
    }
    const auto marker = bytes.size() - trailer_size;
    const auto start = marker + std::char_traits<char>::length(trailer_label);
    if (bytes[marker - 1] != '\n' || bytes.compare(marker, start - marker, trailer_label) != 0) {
        throw std::runtime_error("missing checkpoint checksum");
    }
    const auto expected = parse_hex(bytes.substr(start, hex_width));
    bytes.resize(marker);
    if (checksum(bytes) != expected) {
        throw std::runtime_error("checkpoint checksum mismatch");
    }
    return bytes;
}

void require(std::istream& input, const char* label) {
    std::string word;
    if (!(input >> word) || word != label) {
        throw std::runtime_error(std::string("expected checkpoint record ") + label);
    }
}

template<typename... Values>
void read_values(std::istream& input, Values&... values) {
    if (!(input >> ... >> values)) {
        throw std::runtime_error("invalid or missing checkpoint values");
    }
}

void write_zone(std::ostream& out, const ZoneSummary& zone) {
    const auto& tally = zone.heat;
    out << "zone " << tally.start << ' ' << tally.end << ' ' << tally.generated << ' '
        << tally.boundary << ' ' << tally.exchange << ' ' << zone.maximum << ' '
        << zone.hottest_cell << ' ' << zone.maximum_at << ' ' << zone.first_over << ' '
        << zone.cell_ms_over << ' ' << zone.dose_K_cell_s << '\n';
}

void read_zone(std::istream& input, ZoneSummary& zone) {
    auto& tally = zone.heat;
    require(input, "zone");
    read_values(input, tally.start, tally.end, tally.generated, tally.boundary,
        tally.exchange, zone.maximum, zone.hottest_cell, zone.maximum_at,
        zone.first_over, zone.cell_ms_over, zone.dose_K_cell_s);
}

PhaseSummary read_phase(std::istream& input, const Plan& plan) {
    PhaseSummary frame;
    require(input, "phase");
    read_values(input, frame.begin, frame.end, frame.steps, frame.max_iterations, frame.max_residual);
    frame.zones.resize(plan.zones.size());
    for (auto& zone : frame.zones) {
        read_zone(input, zone);
    }
    frame.patch_heat.resize(plan.patches.size());
    for (auto& patch : frame.patch_heat) {
        require(input, "patch");
        read_values(input, patch);
    }
    require(input, "end");
    return frame;
}

}

void write_checkpoint(std::ostream& output, const Plan& plan, const ReplayState& state) {
    std::ostringstream body;
    body.imbue(std::locale::classic());
    body << std::setprecision(std::numeric_limits<double>::max_digits10);
    body << "thermal-checkpoint 1\nplan " << hex(plan.identity) << "\ncursor "
         << state.next_phase << "\nfield " << state.field.size() << '\n';
    for (auto temperature : state.field) {
        body << temperature << '\n';
    }
    for (const auto& frame : state.history) {
        body << "phase " << frame.begin << ' ' << frame.end << ' ' << frame.steps << ' '
             << frame.max_iterations << ' ' << frame.max_residual << '\n';
        for (const auto& zone : frame.zones) {
            write_zone(body, zone);
        }
        for (auto patch : frame.patch_heat) {
            body << "patch " << patch << '\n';
        }
        body << "end\n";
    }
    const auto bytes = body.str();
    output << bytes << trailer_label << hex(checksum(bytes)) << '\n';
    if (!output) {
        throw std::runtime_error("cannot write checkpoint");
    }
}

ReplayState read_checkpoint(std::istream& input, const Plan& plan, const Mesh& mesh) {
    std::istringstream body(checked_body(input));
    body.imbue(std::locale::classic());
    unsigned version{};
    require(body, "thermal-checkpoint");
    read_values(body, version);
    if (version != 1) {
        throw std::runtime_error("unsupported checkpoint version");
    }
    require(body, "plan");
    std::string identity;
    read_values(body, identity);
    if (parse_hex(identity) != plan.identity) {
        throw std::runtime_error("checkpoint belongs to a different plan");
    }

    ReplayState state;
    require(body, "cursor");
    read_values(body, state.next_phase);
    require(body, "field");
    std::size_t count{};
    read_values(body, count);
    if (state.next_phase > plan.phases.size() || count != plan.grid.size()) {
        throw std::runtime_error("checkpoint has incompatible dimensions or phase cursor");
    }
    state.field.resize(count);
    for (auto& temperature : state.field) {
        read_values(body, temperature);
    }
    state.history.reserve(state.next_phase);
    for (std::size_t p = 0; p < state.next_phase; ++p) {
        state.history.push_back(read_phase(body, plan));
    }
    std::string unexpected;
    if (body >> unexpected) {
        throw std::runtime_error("unexpected checkpoint contents");
    }
    validate_history(plan, mesh, state.field, state.next_phase, state.history);
    return state;
}

ReplayState load_checkpoint(const std::filesystem::path& file, const Plan& plan, const Mesh& mesh) {
    std::ifstream input(file, std::ios::binary);
    if (!input) {
        throw std::runtime_error("cannot open checkpoint: " + file.string());
    }
    return read_checkpoint(input, plan, mesh);
}

}
