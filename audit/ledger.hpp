#pragma once

#include "physics/advance.hpp"

#include <cstdint>

namespace thermal {

struct HeatBalance {
    double start{};
    double end{};
    double generated{};
    double boundary{};
    double exchange{};

    double change() const noexcept { return end - start; }
    double error() const noexcept { return change() - generated - boundary - exchange; }
};

struct ZoneSummary {
    HeatBalance heat;
    double maximum{};
    std::size_t hottest_cell{};
    Tick maximum_at{};
    Tick first_over{-1};
    std::uint64_t cell_ms_over{};
    // Integrated positive temperature excess over the phase's step intervals,
    // summed over the zone's cells. Units K*cell*s. The endpoint-linear
    // clipped integral is accumulated once per accepted step; refinement
    // studies live in replay/dose_study and never add to this ledger.
    double dose_K_cell_s{};
};

struct PhaseSummary {
    Tick begin{};
    Tick end{};
    std::uint64_t steps{};
    unsigned max_iterations{};
    double max_residual{};
    std::vector<ZoneSummary> zones;
    std::vector<double> patch_heat;
};

bool balances(const HeatBalance& tally) noexcept;
std::vector<double> zone_inventory(const Plan& plan, const Mesh& mesh, const std::vector<double>& field);
PhaseSummary open_phase(const Plan& plan, const Mesh& mesh, Tick begin, const std::vector<double>& field);
void record_step(const Plan& plan, const Mesh& mesh, const Loads& loads, Tick end,
                 const std::vector<double>& old, const StepResult& result, PhaseSummary& phase);
void validate_completed_phase(const Plan& plan, std::size_t index, const PhaseSummary& frame);
void validate_history(const Plan& plan, const Mesh& mesh, const std::vector<double>& field,
                      std::size_t next_phase, const std::vector<PhaseSummary>& history);

}
