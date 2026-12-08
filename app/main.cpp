#include "audit/report.hpp"
#include "replay/checkpoint.hpp"
#include "replay/dose_study.hpp"

#include <charconv>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <locale>
#include <memory>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>

namespace {

constexpr std::string_view usage =
    "Usage: thermal-replay PLAN --output DIRECTORY [--stop-after PHASE]\n"
    "                      [--resume CHECKPOINT] [--peak-rss]\n"
    "                      [--dose-budget K_CELL_S] [--dose-compute-cap CELL_STEPS]\n"
    "                      [--dose-refine-levels LEVELS]\n";

struct Options {
    std::filesystem::path plan;
    std::filesystem::path output;
    std::optional<std::filesystem::path> resume;
    std::optional<std::string> stop;
    bool peak_rss{};
    std::optional<double> dose_budget;
    std::optional<std::uint64_t> dose_cap;
    std::optional<int> dose_max_level;
};

double parse_nonnegative_number(std::string_view text, const char* label) {
    const std::string token(text);
    std::istringstream input(token);
    input.imbue(std::locale::classic());
    double value{};
    if (!(input >> value) || !input.eof() || !std::isfinite(value) || value < 0.0) {
        throw std::invalid_argument(std::string("invalid value for ") + label + ": " + token);
    }
    return value;
}

std::uint64_t parse_cell_steps(std::string_view text, const char* label) {
    const std::string token(text);
    std::uint64_t value{};
    const auto converted = std::from_chars(token.data(), token.data() + token.size(), value);
    if (converted.ec != std::errc{} || converted.ptr != token.data() + token.size()) {
        throw std::invalid_argument(std::string("invalid integer value for ") + label + ": " + token);
    }
    return value;
}

int parse_refine_levels(std::string_view text) {
    const std::string token(text);
    int value{};
    const auto converted = std::from_chars(token.data(), token.data() + token.size(), value);
    if (converted.ec != std::errc{} || converted.ptr != token.data() + token.size() ||
        value < 0 || value > 8) {
        throw std::invalid_argument("invalid --dose-refine-levels (expected 0..8): " + token);
    }
    return value;
}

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
        const bool dose_budget_flag = flag == "--dose-budget" || flag == "--dose-error-budget";
        const bool dose_cap_flag = flag == "--dose-compute-cap" || flag == "--dose-cap" ||
                                   flag == "--compute-cap";
        const bool dose_level_flag = flag == "--dose-refine-levels" ||
                                     flag == "--dose-max-level";
        if (dose_budget_flag || dose_cap_flag || dose_level_flag) {
            if (++i == argc || argv[i][0] == '\0' ||
                std::string_view(argv[i]).substr(0, 2) == "--") {
                throw std::invalid_argument("missing value for " + std::string(flag));
            }
            const std::string_view value(argv[i]);
            if (dose_budget_flag) {
                if (options.dose_budget.has_value()) {
                    throw std::invalid_argument("repeated option: " + std::string(flag));
                }
                options.dose_budget = parse_nonnegative_number(value, "dose error budget");
            } else if (dose_cap_flag) {
                if (options.dose_cap.has_value()) {
                    throw std::invalid_argument("repeated option: " + std::string(flag));
                }
                options.dose_cap = parse_cell_steps(value, "dose compute cap");
            } else {
                if (options.dose_max_level.has_value()) {
                    throw std::invalid_argument("repeated option: " + std::string(flag));
                }
                options.dose_max_level = parse_refine_levels(value);
            }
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

    std::unique_ptr<thermal::DoseStudy> dose_study;
    if (options.dose_budget.has_value() || options.dose_cap.has_value() ||
        options.dose_max_level.has_value()) {
        thermal::DoseOptions dose_options;
        dose_options.budget_K_cell_s = options.dose_budget;
        dose_options.compute_cap_cell_steps =
            options.dose_cap.value_or(std::numeric_limits<std::uint64_t>::max());
        dose_options.max_level = options.dose_max_level.value_or(4);
        dose_study = std::make_unique<thermal::DoseStudy>(
            thermal::run_dose_study(plan, mesh, state, dose_options));
    }

    thermal::publish_bundle(options.output, plan, state, dose_study.get());
    std::cout << "completed_phases=" << state.next_phase
              << " time_ms=" << state.history.back().end
              << " cells=" << state.field.size() << '\n';
    if (dose_study) {
        std::size_t checked = 0;
        std::size_t confirmed = 0;
        for (const auto& row : dose_study->rows) {
            if (row.checked) {
                ++checked;
                if (row.confirmed) {
                    ++confirmed;
                }
            }
        }
        const std::size_t unconfirmed = checked - confirmed;
        std::cout << "dose_verdict=" << (checked == 0 ? "not_checked"
                                                       : (unconfirmed == 0 ? "confirmed" : "unconfirmed"))
                  << " dose_rows=" << dose_study->rows.size()
                  << " dose_confirmed=" << confirmed
                  << " dose_unconfirmed=" << unconfirmed
                  << " dose_spent_cell_steps=" << dose_study->spent_cell_steps
                  << " dose_cap_cell_steps=" << dose_study->cap_cell_steps << '\n';
        for (const auto& row : dose_study->rows) {
            if (row.checked && !row.confirmed) {
                std::cerr << "dose unconfirmed: phase=" << plan.phases[row.phase].name
                          << " zone=" << plan.zones[row.zone].name
                          << " dose_K_cell_s=" << row.official_dose_K_cell_s
                          << " budget_K_cell_s=" << row.budget_K_cell_s
                          << " error_estimate_K_cell_s=" << row.error_estimate_K_cell_s
                          << " reason=" << row.reason << '\n';
            }
        }
    }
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
