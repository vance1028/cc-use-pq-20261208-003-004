#include "plans/plan.hpp"

#include <charconv>
#include <cmath>
#include <fstream>
#include <locale>
#include <map>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace thermal {
namespace {

constexpr std::size_t max_bytes = 8 * 1024 * 1024;
constexpr std::size_t max_line = 1024;

class Row {
public:
    explicit Row(std::string line) {
        auto comment = line.find('#');
        line.resize(comment == std::string::npos ? line.size() : comment);
        std::istringstream stream(line);
        stream.imbue(std::locale::classic());
        for (std::string token; stream >> token;) {
            tokens_.push_back(std::move(token));
        }
    }

    bool empty() const noexcept { return cursor_ == tokens_.size(); }

    const std::string& next(const char* label) {
        if (empty()) {
            throw std::runtime_error(std::string("expected ") + label);
        }
        return tokens_[cursor_++];
    }

    std::string name() {
        const auto& text = next("identifier");
        if (text.size() > 48 || text.find_first_not_of(
                "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_.-") != std::string::npos) {
            throw std::runtime_error("invalid identifier: " + text);
        }
        return text;
    }

    template<typename Integer>
    Integer integer(const char* label) {
        const auto& t = next(label);
        Integer value{};
        const auto converted = std::from_chars(t.data(), t.data() + t.size(), value);
        if (converted.ec != std::errc{} || converted.ptr != t.data() + t.size()) {
            throw std::runtime_error(std::string("invalid integer for ") + label + ": " + t);
        }
        return value;
    }

    double number(const char* label) {
        const auto& t = next(label);
        std::istringstream input(t);
        input.imbue(std::locale::classic());
        double value{};
        if (!(input >> value) || !input.eof() || !std::isfinite(value)) {
            throw std::runtime_error(std::string("invalid number for ") + label + ": " + t);
        }
        return value;
    }

    void finish() const {
        if (!empty()) {
            throw std::runtime_error("unexpected trailing field: " + tokens_[cursor_]);
        }
    }

private:
    std::vector<std::string> tokens_;
    std::size_t cursor_{};
};

using NameIndex = std::map<std::string, std::size_t>;

template<typename Values>
std::size_t declare_name(NameIndex& names, const Values& records, const std::string& name) {
    const auto size = records.size();
    if (size >= 256 || !names.emplace(name, size).second) {
        throw std::runtime_error("too many records or duplicate identifier: " + name);
    }
    return size;
}

std::size_t lookup(const NameIndex& names, const std::string& id) {
    auto it = names.find(id);
    if (it == names.end()) {
        throw std::runtime_error("undeclared identifier: " + id);
    }
    return it->second;
}

Side parse_side(const std::string& name) {
    for (auto side : sides) {
        if (name == side_name(side)) {
            return side;
        }
    }
    throw std::runtime_error("unknown side: " + name);
}

Boundary parse_boundary(Row& row) {
    const auto& kind = row.next("boundary kind");
    if (kind == "insulated") {
        return {};
    }
    if (kind == "temperature") {
        return {BoundaryKind::temperature, row.number("wall temperature"), 0};
    }
    if (kind == "flux") {
        return {BoundaryKind::flux, row.number("incoming heat flux"), 0};
    }
    if (kind == "convection") {
        const auto temperature = row.number("ambient temperature");
        return {BoundaryKind::convection, temperature, row.number("film coefficient")};
    }
    throw std::runtime_error("unknown boundary kind: " + kind);
}

class Reader {
public:
    void consume(Row& row) {
        if (row.empty()) {
            return;
        }
        const auto& kind = row.next("record kind");
        if (!seen_header_) {
            if (kind != "thermal-plan" || row.integer<unsigned>("format version") != 1) {
                throw std::runtime_error("expected thermal-plan format version 1");
            }
            seen_header_ = true;
        } else if (kind == "mesh") {
            read_grid(row);
        } else if (kind == "step") {
            read_step(row);
        } else if (kind == "zone") {
            read_zone(row);
        } else if (kind == "patch") {
            read_patch(row);
        } else if (kind == "phase") {
            start_phase(row);
        } else if (kind == "power") {
            read_power(row);
        } else if (kind == "edge") {
            read_edge(row);
        } else if (kind == "end") {
            end_phase();
        } else {
            throw std::runtime_error("unknown record kind: " + kind);
        }
        row.finish();
    }

    Plan finish(std::uint64_t identity) {
        if (!seen_header_ || !seen_grid_ || !seen_step_ || active_) {
            throw std::runtime_error("incomplete plan or missing phase end");
        }
        plan_.identity = identity;
        validate_plan(plan_);
        return std::move(plan_);
    }

private:
    void geometry_only() const {
        if (active_ || !plan_.phases.empty()) {
            throw std::runtime_error("geometry declarations must precede phases");
        }
    }

    void read_grid(Row& row) {
        geometry_only();
        if (seen_grid_) {
            throw std::runtime_error("duplicate mesh declaration");
        }
        plan_.grid = {row.integer<std::size_t>("nx"), row.integer<std::size_t>("ny"),
                      row.number("width"), row.number("height"), row.number("depth")};
        seen_grid_ = true;
    }

    void read_step(Row& row) {
        geometry_only();
        if (seen_step_) {
            throw std::runtime_error("duplicate step declaration");
        }
        plan_.step = row.integer<Tick>("step milliseconds");
        seen_step_ = true;
    }

    void read_zone(Row& row) {
        geometry_only();
        Zone zone;
        zone.name = row.name();
        zone.x0 = row.integer<std::size_t>("x start");
        zone.x1 = row.integer<std::size_t>("x end");
        zone.y0 = row.integer<std::size_t>("y start");
        zone.y1 = row.integer<std::size_t>("y end");
        zone.kx = row.number("x conductivity");
        zone.ky = row.number("y conductivity");
        zone.capacity = row.number("volumetric heat capacity");
        zone.initial = row.number("initial temperature");
        zone.limit = row.number("temperature limit");
        declare_name(zones_, plan_.zones, zone.name);
        plan_.zones.push_back(std::move(zone));
    }

    void read_patch(Row& row) {
        geometry_only();
        Patch patch{row.name(), parse_side(row.next("side")),
                    row.integer<std::size_t>("start"), row.integer<std::size_t>("end")};
        declare_name(patches_, plan_.patches, patch.name);
        plan_.patches.push_back(std::move(patch));
    }

    void start_phase(Row& row) {
        if (active_) {
            throw std::runtime_error("previous phase missing end");
        }
        auto name = row.name();
        auto duration = row.integer<Tick>("duration milliseconds");
        declare_name(phases_, plan_.phases, name);
        plan_.phases.push_back({std::move(name), duration,
            std::vector<double>(zones_.size()), std::vector<Boundary>(patches_.size())});
        source_seen_.assign(zones_.size(), false);
        edge_seen_.assign(patches_.size(), false);
        active_ = true;
    }

    Phase& active_phase() {
        if (!active_) {
            throw std::runtime_error("record must be inside a phase");
        }
        return plan_.phases.back();
    }

    static void mark(std::vector<bool>& seen, std::size_t index) {
        if (seen[index]) {
            throw std::runtime_error("duplicate phase assignment");
        }
        seen[index] = true;
    }

    void read_power(Row& row) {
        auto& phase = active_phase();
        const auto id = lookup(zones_, row.name());
        mark(source_seen_, id);
        phase.sources[id] = row.number("volumetric heating");
    }

    void read_edge(Row& row) {
        auto& phase = active_phase();
        const auto id = lookup(patches_, row.name());
        mark(edge_seen_, id);
        phase.boundaries[id] = parse_boundary(row);
    }

    void end_phase() {
        const auto& phase = active_phase();
        for (std::size_t i = 0; i < source_seen_.size(); ++i) {
            if (!source_seen_[i]) {
                throw std::runtime_error("phase " + phase.name + " missing power for " + plan_.zones[i].name);
            }
        }
        for (std::size_t i = 0; i < edge_seen_.size(); ++i) {
            if (!edge_seen_[i]) {
                throw std::runtime_error("phase " + phase.name + " missing edge for " + plan_.patches[i].name);
            }
        }
        active_ = false;
    }

    Plan plan_;
    NameIndex zones_, patches_, phases_;
    std::vector<bool> source_seen_, edge_seen_;
    bool active_{}, seen_header_{}, seen_grid_{}, seen_step_{};
};

}

Plan read_plan(std::istream& input) {
    std::string text;
    std::array<char, 4096> block{};
    while (input.read(block.data(), block.size()) || input.gcount()) {
        text.append(block.data(), static_cast<std::size_t>(input.gcount()));
        if (text.size() > max_bytes) {
            throw std::runtime_error("plan exceeds 8 MiB");
        }
    }
    if (input.bad() || !input.eof() || text.find('\0') != std::string::npos) {
        throw std::runtime_error("cannot read plan text");
    }
    std::istringstream lines(text);
    Reader reader;
    std::size_t line_number = 0;
    for (std::string line; std::getline(lines, line);) {
        ++line_number;
        try {
            if (line.size() > max_line) {
                throw std::runtime_error("line exceeds 1024 bytes");
            }
            Row row(line);
            reader.consume(row);
        } catch (const std::runtime_error& error) {
            throw std::runtime_error("plan line " + std::to_string(line_number) + ": " + error.what());
        }
    }
    return reader.finish(checksum(text));
}

Plan load_plan(const std::filesystem::path& path) {
    std::ifstream input(path, std::ios::binary);
    if (!input) {
        throw std::runtime_error("cannot open plan: " + path.string());
    }
    return read_plan(input);
}

}
