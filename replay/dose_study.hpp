#pragma once

#include "replay/run.hpp"

#include <cstdint>
#include <limits>
#include <optional>
#include <string>
#include <vector>

namespace thermal {

// Options for the time-refinement dose assurance.
struct DoseOptions {
    // Absolute error budget for each phase/zone dose, in K*cell*s. When
    // absent the ladder is still computed if a compute cap or level limit is
    // given, but rows are reported as not checked.
    std::optional<double> budget_K_cell_s;
    // Maximum total cell-steps spent on refinement trial passes (levels with
    // factor > 1). The level-0 value is the committed ledger dose and costs no
    // trial budget. A trial level is either run whole or not started, so a
    // cap can never leave a partially counted discarded pass.
    std::uint64_t compute_cap_cell_steps = std::numeric_limits<std::uint64_t>::max();
    // Highest refinement exponent: factor = 2^max_level (e.g. 4 -> 16x).
    int max_level = 4;
};

// One rung of the refinement ladder.
struct DoseLevel {
    int level{};            // 0 is the plan step (factor 1)
    int factor{1};
    // Total solver cell-steps represented by this rung over the horizon.
    std::uint64_t cell_steps{};
    // Flattened [phase * zone_count + zone] dose values, K*cell*s.
    std::vector<double> phase_zone_dose;
};

// Confirmation verdict for one phase/zone dose row.
struct DoseRowVerdict {
    std::size_t phase{};
    std::size_t zone{};
    double official_dose_K_cell_s{};  // committed plan-step ledger value
    bool checked{};
    bool confirmed{};
    // Stable machine reason code; report rendering adds context.
    std::string reason;
    double budget_K_cell_s{};
    // First-order Richardson estimate of the finest rung's remaining error,
    // |D_k - D_{k-1}| (for halving a first-order method the fine-level error
    // has the same magnitude as this adjacent difference).
    double error_estimate_K_cell_s{};
    // Finest computed dose candidate; finite only when at least one
    // refinement rung ran. It must only be treated as the assured value when
    // confirmed is true.
    double best_dose_K_cell_s = std::numeric_limits<double>::quiet_NaN();
    int best_level{};
};

struct DoseStudy {
    std::size_t phase_count{};
    std::size_t zone_count{};
    int max_level{};
    std::uint64_t cap_cell_steps{};
    // Cell-steps actually consumed by refinement trial passes (rungs >= 1).
    std::uint64_t spent_cell_steps{};
    bool cap_stopped{};
    bool limit_reached{};
    std::vector<DoseLevel> levels;
    std::vector<DoseRowVerdict> rows;  // phase * zone order
};

// Run the refinement ladder over the committed horizon of `state` and derive
// per phase/zone confirmation verdicts. The study is a pure read-only
// analysis: it launches independent scratch replays and never mutates the
// state, its ledger, or the checkpoint.
DoseStudy run_dose_study(const Plan& plan, const Mesh& mesh,
                         const ReplayState& state, const DoseOptions& options);

// Compute per phase/zone dose with every macro step subdivided into `factor`
// equal backward-Euler substeps. Spatial mesh is unchanged. Exposed for
// independent tests and tooling.
std::vector<double> refined_dose_pass(const Plan& plan, const Mesh& mesh,
                                     std::size_t phase_count, int factor);

// Stable reason codes shared by the CSV report and CLI output.
inline constexpr const char* dose_reason_not_requested = "budget-not-specified";
inline constexpr const char* dose_reason_no_refinement = "no-refinement-requested";
inline constexpr const char* dose_reason_cap_too_small = "compute-cap-too-small";
inline constexpr const char* dose_reason_cap_above_budget =
    "error-above-budget-cap-reached";
inline constexpr const char* dose_reason_limit_above_budget =
    "error-above-budget-refine-limit";
inline constexpr const char* dose_reason_above_budget = "error-above-budget";
inline constexpr const char* dose_reason_within_budget = "within-budget";

}  // namespace thermal
