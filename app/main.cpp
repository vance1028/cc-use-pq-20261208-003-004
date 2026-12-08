#include "audit/report.hpp"
#include "replay/checkpoint.hpp"

#include <fstream>
#include <iostream>
#include <locale>
#include <optional>
#include <stdexcept>
#include <string_view>

namespace {

constexpr std::string_view usage =
    "Usage: thermal-replay PLAN --output DIRECTORY [--stop-after PHASE]\n"
    "                      [--resume CHECKPOINT] [--peak-rss]\n";

struct Options {
    std::filesystem::path plan;
    std::filesystem::path output;
    std::optional<std::filesystem::path> resume;
    std::optional<std::string> stop;
    bool peak_rss{};
};

Options parse_arguments(int argc, char** argv) {
    if (argc < 2 || argv[1][0] == '-') {
        throw std::invalid_argument("a local plan file is required");
    }
    Options options;
    options.plan = argv[1];
    for (int i = 2; i < argc; ++i) {
        const std::string_view flag(argv[i]);
        if (flag == "--peak-rss" && !options.peak_rss) {
            options.peak_rss = true;
            continue;
        }
        if (flag != "--output" && flag != "--resume" && flag != "--stop-after") {
            throw std::invalid_argument("unknown or repeated option: " + std::string(flag));
        }
        if (++i == argc || argv[i][0] == '\0' || std::string_view(argv[i]).substr(0, 2) == "--") {
            throw std::invalid_argument("missing value for " + std::string(flag));
        }
        if (flag == "--output" && options.output.empty()) {
            options.output = argv[i];
        } else if (flag == "--resume" && !options.resume) {
            options.resume = argv[i];
        } else if (flag == "--stop-after" && !options.stop) {
            options.stop = argv[i];
        } else {
            throw std::invalid_argument("repeated option: " + std::string(flag));
        }
    }
    if (options.output.empty()) {
        throw std::invalid_argument("--output is required");
    }
    return options;
}

std::optional<long long> peak_rss_kib() {
    std::ifstream status("/proc/self/status");
    status.imbue(std::locale::classic());
    for (std::string name; status >> name;) {
        if (name == "VmHWM:") {
            long long peak{};
            std::string units;
            if (status >> peak >> units && peak > 0 && units == "kB") {
                return peak;
            }
            break;
        }
        std::string rest;
        std::getline(status, rest);
    }
    return std::nullopt;
}

int execute(const Options& options) {
    const auto plan = thermal::load_plan(options.plan);
    const auto mesh = thermal::build_mesh(plan);
    auto state = options.resume ? thermal::load_checkpoint(*options.resume, plan, mesh) : thermal::start(plan);
    const auto end = options.stop ? thermal::find_stop(plan, *options.stop) : plan.phases.size();
    thermal::replay_until(plan, mesh, state, end);
    thermal::publish_bundle(options.output, plan, state);
    std::cout << "completed_phases=" << state.next_phase
              << " time_ms=" << state.history.back().end
              << " cells=" << state.field.size() << '\n';
    if (options.peak_rss) {
        const auto peak = peak_rss_kib();
        if (peak) {
            std::cout << "peak_rss_KiB=" << *peak << '\n';
        } else {
            std::cout << "peak_rss_KiB=unavailable\n";
        }
    }
    return 0;
}

}

int main(int argc, char** argv) {
    if (argc == 2 && std::string_view(argv[1]) == "--help") {
        std::cout << usage;
        return 0;
    }
    try {
        return execute(parse_arguments(argc, argv));
    } catch (const std::invalid_argument& error) {
        std::cerr << error.what() << '\n' << usage;
        return 2;
    } catch (const std::exception& error) {
        std::cerr << "thermal-replay: " << error.what() << '\n';
        return 1;
    }
}
