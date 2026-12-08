#include "replay/dose_study.hpp"

#include "audit/dose.hpp"
#include "physics/mesh.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace thermal {

std::vector<double> refined_dose_pass(const Plan& plan, const Mesh& mesh,
                                     std::size_t phase_count, int factor) {
    if (factor < 1 || phase_count > plan.phases.size()) {
        throw std::logic_error("invalid dose refinement pass");
    }
    const auto zones = plan.zones.size();
    std::vector<double> dose(phase_count * zones, 0.0);
    auto field = initial_field(plan);
    for (std::size_t p = 0; p < phase_count; ++p) {
        const Tick begin = p == 0 ? 0 : plan.phase_ends[p - 1];
        const Tick end = plan.phase_ends[p];
        const auto loads = build_loads(plan, mesh, p);
        for (Tick clock = begin; clock < end;) {
            const Tick macro_ms = std::min(plan.step, end - clock);
            const double macro_seconds = seconds(macro_ms);
            const double sub_dt = macro_seconds / static_cast<double>(factor);
            for (int sub = 0; sub < factor; ++sub) {
                auto result = advance_field_seconds(mesh, loads, field, sub_dt);
                for (std::size_t i = 0; i < field.size(); ++i) {
                    const auto z = plan.cell_zones[i];
                    dose[p * zones + z] += dose_cell_integral(
                        field[i], result.temperatures[i], plan.zones[z].limit, sub_dt);
                }
                field = std::move(result.temperatures);
            }
            clock += macro_ms;
        }
    }
    return dose;
}

namespace {

std::uint64_t calendar_macro_steps(const Plan& plan, std::size_t phase_count) {
    std::uint64_t total = 0;
    for (std::size_t p = 0; p < phase_count; ++p) {
        const Tick duration = plan.phases[p].duration;
        total += static_cast<std::uint64_t>((duration + plan.step - 1) / plan.step);
    }
    return total;
}

}  // namespace

DoseStudy run_dose_study(const Plan& plan, const Mesh& mesh,
                         const ReplayState& state, const DoseOptions& options) {
    DoseStudy study;
    study.phase_count = state.next_phase;
    study.zone_count = plan.zones.size();
    study.max_level = std::clamp(options.max_level, 0, 8);
    study.cap_cell_steps = options.compute_cap_cell_steps;
    if (state.history.size() < study.phase_count) {
        throw std::logic_error("dose study state has fewer committed phases than its cursor");
    }
    const std::size_t P = study.phase_count;
    const std::size_t Z = study.zone_count;
    const std::size_t cells = plan.grid.size();
    const std::uint64_t macro_steps = calendar_macro_steps(plan, P);
    const std::uint64_t base_cell_steps = static_cast<std::uint64_t>(cells) * macro_steps;

    // Rung 0 is the committed ledger: the authoritative plan-step dose that
    // summary.csv already reports. It is not recomputed by the study and does
    // not consume the refinement cap.
    DoseLevel base;
    base.level = 0;
    base.factor = 1;
    base.cell_steps = base_cell_steps;
    base.phase_zone_dose.resize(P * Z);
    for (std::size_t p = 0; p < P; ++p) {
        for (std::size_t z = 0; z < Z; ++z) {
            base.phase_zone_dose[p * Z + z] = state.history[p].zones[z].dose_K_cell_s;
        }
    }
    study.levels.push_back(std::move(base));

    for (int level = 1; level <= study.max_level; ++level) {
        const int factor = 1 << level;
        const std::uint64_t level_cell_steps =
            static_cast<std::uint64_t>(factor) * base_cell_steps;
        // Whole-rung cap check: a rung that does not fit is never started, so
        // no partial trial pass can be abandoned and later counted.
        if (study.spent_cell_steps > study.cap_cell_steps ||
            level_cell_steps > study.cap_cell_steps - study.spent_cell_steps) {
            study.cap_stopped = true;
            break;
        }
        std::vector<double> rung;
        try {
            rung = refined_dose_pass(plan, mesh, P, factor);
        } catch (const std::exception& error) {
            throw std::runtime_error("dose refinement level " + std::to_string(level) +
                                     " (factor " + std::to_string(factor) + ") failed: " +
                                     error.what());
        }
        study.spent_cell_steps += level_cell_steps;
        DoseLevel next;
        next.level = level;
        next.factor = factor;
        next.cell_steps = level_cell_steps;
        next.phase_zone_dose = std::move(rung);
        study.levels.push_back(std::move(next));
        if (level == study.max_level) {
            study.limit_reached = true;
        }
    }

    study.rows.reserve(P * Z);
    for (std::size_t p = 0; p < P; ++p) {
        for (std::size_t z = 0; z < Z; ++z) {
            DoseRowVerdict row;
            row.phase = p;
            row.zone = z;
            row.official_dose_K_cell_s = study.levels[0].phase_zone_dose[p * Z + z];
            if (!options.budget_K_cell_s.has_value()) {
                row.checked = false;
                row.confirmed = false;
                row.reason = dose_reason_not_requested;
                study.rows.push_back(std::move(row));
                continue;
            }
            row.checked = true;
            row.budget_K_cell_s = *options.budget_K_cell_s;
            if (study.levels.size() < 2) {
                // No refinement rung is available: either the cap rejected the
                // first rung (explicit compute limit) or refinement was disabled.
                row.confirmed = false;
                if (study.cap_stopped) {
                    row.reason = dose_reason_cap_too_small;
                } else if (study.max_level == 0) {
                    row.reason = dose_reason_no_refinement;
                } else {
                    row.reason = dose_reason_above_budget;
                }
                row.best_level = 0;
                study.rows.push_back(std::move(row));
                continue;
            }
            const DoseLevel& finest = study.levels.back();
            const DoseLevel& previous = study.levels[study.levels.size() - 2];
            const double fine_dose = finest.phase_zone_dose[p * Z + z];
            const double previous_dose = previous.phase_zone_dose[p * Z + z];
            const double estimate = std::abs(fine_dose - previous_dose);
            row.error_estimate_K_cell_s = estimate;
            row.best_dose_K_cell_s = fine_dose;
            row.best_level = finest.level;
            const double slack = 1e-12 * std::max({1.0, std::abs(row.budget_K_cell_s),
                                                   std::abs(estimate), std::abs(fine_dose)});
            if (estimate <= row.budget_K_cell_s + slack) {
                row.confirmed = true;
                row.reason = dose_reason_within_budget;
            } else if (study.cap_stopped) {
                row.confirmed = false;
                row.reason = dose_reason_cap_above_budget;
            } else if (study.limit_reached) {
                row.confirmed = false;
                row.reason = dose_reason_limit_above_budget;
            } else {
                row.confirmed = false;
                row.reason = dose_reason_above_budget;
            }
            study.rows.push_back(std::move(row));
        }
    }
    return study;
}

}  // namespace thermal
