#include "tests/support.hpp"

#include "audit/dose.hpp"
#include "audit/report.hpp"
#include "replay/checkpoint.hpp"
#include "replay/dose_study.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <vector>

namespace {
using namespace fixture;
using namespace thermal;

// Independent closed-form oracle for the one-cell dose fixtures.
//
// The fixture has a single 1 m^3 cell with volumetric heat capacity C and a
// fixed-temperature west face. The half-cell conduction is
// G = area*k/(dx/2); the lumped ODE for each phase is
//   C dT/dt = Q - G (T - Ta)
// with analytic exponential solution. The dose is the exact integral of
// max(T(t)-limit, 0), including analytic crossing times. This code shares no
// implementation with the piecewise-linear step estimator or the solver.
double oracle_segment_dose(double t0, double t_ss, double tau, double limit, double duration) {
    const double excess_ss = t_ss - limit;
    const double excess0 = t0 - t_ss;
    auto primitive = [&](double a, double b) {
        // Integral of (T(t) - limit) over [a, b].
        return excess_ss * (b - a) +
               excess0 * tau * (std::exp(-a / tau) - std::exp(-b / tau));
    };
    std::vector<double> cuts{0.0, duration};
    if (std::abs(t0 - t_ss) > 1e-300) {
        const double ratio = (limit - t_ss) / (t0 - t_ss);  // e^{-t/tau} at a root
        if (ratio > 0.0) {
            const double root = -tau * std::log(ratio);
            if (root > 0.0 && root < duration) {
                cuts.push_back(root);
            }
        }
    }
    std::sort(cuts.begin(), cuts.end());
    double total = 0.0;
    for (std::size_t i = 0; i + 1 < cuts.size(); ++i) {
        const double a = cuts[i];
        const double b = cuts[i + 1];
        const double mid = 0.5 * (a + b);
        const double temperature = t_ss + (t0 - t_ss) * std::exp(-mid / tau);
        if (temperature > limit) {
            total += primitive(a, b);
        }
    }
    return total;
}

double oracle_total_dose(const Plan& plan) {
    const auto& grid = plan.grid;
    const auto& zone = plan.zones[0];
    check(plan.zones.size() == 1 && plan.grid.size() == 1, "oracle needs the one-cell fixture");
    const double capacity_j_per_k = zone.capacity * grid.volume();
    const auto& west = plan.patches[0];
    check(west.side == Side::west, "oracle expects west patch declared first");
    const double area = grid.dy() * grid.depth;
    const double half_distance = grid.dx() / 2.0;
    const double conductance = area * zone.kx / half_distance;
    const double tau = capacity_j_per_k / conductance;
    double temperature = zone.initial;
    double dose = 0.0;
    for (const auto& phase : plan.phases) {
        const double duration_s = seconds(phase.duration);
        const double source_watts = phase.sources[0] * grid.volume();
        const auto& law = phase.boundaries[0];
        check(law.kind == BoundaryKind::temperature, "oracle expects the west temperature law");
        const double ambient = law.value;
        const double steady = ambient + source_watts / conductance;
        dose += oracle_segment_dose(temperature, steady, tau, zone.limit, duration_s);
        temperature = steady + (temperature - steady) * std::exp(-duration_s / tau);
    }
    return dose;
}

Plan dose_fixture(double pulse_power) {
    Plan plan;
    plan.grid = {1, 1, 1, 1, 1};
    plan.step = 500;
    plan.zones = {{"core", 0, 1, 0, 1, 500, 500, 1000, 300, 302}};
    plan.patches = {{"west", Side::west, 0, 1}, {"east", Side::east, 0, 1},
                    {"south", Side::south, 0, 1}, {"north", Side::north, 0, 1}};
    plan.phases = {
        {"pulse", 1500, {pulse_power},
         {Boundary{BoundaryKind::temperature, 290, 0}, Boundary{}, Boundary{}, Boundary{}}},
        {"cool", 3000, {0},
         {Boundary{BoundaryKind::temperature, 290, 0}, Boundary{}, Boundary{}, Boundary{}}}};
    validate_plan(plan);
    return plan;
}

double ladder_total(const DoseStudy& study, std::size_t level) {
    double total = 0.0;
    for (double value : study.levels.at(level).phase_zone_dose) {
        total += value;
    }
    return total;
}

void dose_formula_matches_exact_clipped_integrals() {
    constexpr double limit = 302.0;
    constexpr double dt = 0.5;
    near(dose_cell_integral(300, 301, limit, dt), 0.0, 0.0, "both endpoints below limit");
    near(dose_cell_integral(303, 305, limit, dt), 2.0 * dt, 1e-15, "trapezoid over limit");
    near(dose_cell_integral(300, 304, limit, dt), 0.25, 1e-15, "rising crossing triangle");
    near(dose_cell_integral(304, 300, limit, dt), 0.25, 1e-15, "falling crossing triangle");
    near(dose_cell_integral(302, 304, limit, dt), 0.5 * 2.0 * dt, 1e-15, "start exactly at limit");
    near(dose_cell_integral(304, 302, limit, dt), 0.5 * 2.0 * dt, 1e-15, "end exactly at limit");
    check(dose_cell_integral(303, 304, limit, 0.0) == 0.0, "zero duration contributes nothing");
}

void pulse_dose_converges_to_independent_analytic_reference() {
    auto plan = dose_fixture(30000.0);
    const auto mesh = build_mesh(plan);
    auto state = start(plan);
    replay_until(plan, mesh, state, plan.phases.size());

    const double exact = oracle_total_dose(plan);
    std::cout << "analytic pulse dose K*cell*s: " << exact << '\n';
    near(exact, 16.040663, 1e-4, "oracle fixture calibration");

    // The legacy end-of-step metric keeps its original meaning.
    const auto& pulse_zone = state.history[0].zones[0];
    const auto& cool_zone = state.history[1].zones[0];
    check(pulse_zone.cell_ms_over == 1500, "pulse phase end samples all over limit");
    check(cool_zone.cell_ms_over == 500, "cool phase has one over-limit end sample");
    check(pulse_zone.first_over == 500 && cool_zone.first_over == 1500,
          "first over sample clocks (cool inherits the hot boundary field)");

    DoseOptions options;
    options.max_level = 5;  // factors 1,2,4,8,16,32
    options.budget_K_cell_s = 1e9;
    const auto study = run_dose_study(plan, mesh, state, options);
    check(study.levels.size() == 6, "full refinement ladder has six rungs");
    std::vector<double> totals;
    for (std::size_t k = 0; k < study.levels.size(); ++k) {
        totals.push_back(ladder_total(study, k));
        std::cout << "dose ladder factor=" << study.levels[k].factor
                  << " total=" << totals.back() << '\n';
    }
    near(totals[0], 14.35454, 1e-5, "committed plan-step dose regression");
    for (std::size_t k = 1; k < totals.size(); ++k) {
        check(totals[k] > totals[k - 1], "refinement recovers unresolved pulse exposure");
    }
    near(totals.back(), exact, 0.10, "factor-32 dose against independent analytic reference");
    check(totals.back() - exact < 0.0 && exact - totals[0] > 1.5,
          "coarse estimate materially understates the reference dose");

    // First-order temporal convergence: adjacent differences roughly halve.
    const double delta_f16 = std::abs(totals[5] - totals[4]);
    const double delta_f8 = std::abs(totals[4] - totals[3]);
    std::cout << "ladder deltas f8=" << delta_f8 << " f16=" << delta_f16 << '\n';
    check(delta_f8 / delta_f16 > 1.7 && delta_f8 / delta_f16 < 2.1,
          "dose error estimate halves under time refinement");

    check(study.rows.size() == 2, "one verdict row per phase/zone");
    for (const auto& row : study.rows) {
        check(row.checked && row.confirmed, "generous budget confirms every row");
        check(row.best_level == 5 && std::isfinite(row.best_dose_K_cell_s),
              "confirmed row carries the finest candidate");
        check(row.reason == dose_reason_within_budget, "confirmation reason code");
    }

    // The ladder's level-0 rung is exactly the committed ledger dose.
    for (std::size_t p = 0; p < 2; ++p) {
        near(study.levels[0].phase_zone_dose[p], state.history[p].zones[0].dose_K_cell_s,
             0.0, "level zero is the ledger dose");
    }
}

void no_overtemperature_case_is_exactly_zero_and_confirms() {
    auto plan = dose_fixture(5000.0);
    const auto mesh = build_mesh(plan);
    auto state = start(plan);
    replay_until(plan, mesh, state, plan.phases.size());
    near(oracle_total_dose(plan), 0.0, 0.0, "analytic no-over reference is zero");
    for (const auto& frame : state.history) {
        check(frame.zones[0].dose_K_cell_s == 0.0, "ledger dose stays exactly zero");
        check(frame.zones[0].cell_ms_over == 0 && frame.zones[0].first_over == -1,
              "legacy exposure metrics stay zero");
    }
    DoseOptions options;
    options.max_level = 3;
    options.budget_K_cell_s = 0.0;  // strictest absolute budget
    const auto study = run_dose_study(plan, mesh, state, options);
    for (const auto& level : study.levels) {
        for (double value : level.phase_zone_dose) {
            check(value == 0.0, "every refinement rung reports zero dose");
        }
    }
    for (const auto& row : study.rows) {
        check(row.checked && row.confirmed, "zero dose confirms against a zero budget");
        check(row.error_estimate_K_cell_s == 0.0 && row.reason == dose_reason_within_budget,
              "zero error estimate and reason");
    }
}

void compute_cap_and_budget_produce_separate_statuses_and_values() {
    auto plan = dose_fixture(30000.0);
    const auto mesh = build_mesh(plan);
    auto state = start(plan);
    replay_until(plan, mesh, state, plan.phases.size());

    // Horizon has 3 pulse macros + 6 cool macros = 9 cell-macro-steps for the
    // single cell; a factor-f rung costs 9*f cell-steps.
    const std::uint64_t cost_f2 = 18;
    const std::uint64_t cost_f4 = 36;
    const std::uint64_t cost_f8 = 72;
    const std::uint64_t cost_f16 = 144;

    // Tight cap: not even the factor-2 trial fits -> explicit unconfirmable.
    DoseOptions tight;
    tight.budget_K_cell_s = 0.35;
    tight.compute_cap_cell_steps = cost_f2 - 1;
    tight.max_level = 4;
    const auto tight_study = run_dose_study(plan, mesh, state, tight);
    check(tight_study.levels.size() == 1, "tight cap runs no refinement rung");
    check(tight_study.spent_cell_steps == 0 && tight_study.cap_stopped, "cap accounting");
    for (const auto& row : tight_study.rows) {
        check(row.checked && !row.confirmed, "tight cap cannot confirm");
        check(row.reason == dose_reason_cap_too_small, "tight cap reason");
        check(row.best_level == 0 && !std::isfinite(row.best_dose_K_cell_s),
              "no refined candidate is published for a blocked cap");
    }

    // Cap exactly funds factor 2: pulse row still over budget, cool row passes.
    DoseOptions mid;
    mid.budget_K_cell_s = 0.35;
    mid.compute_cap_cell_steps = cost_f2;
    mid.max_level = 4;
    const auto mid_study = run_dose_study(plan, mesh, state, mid);
    check(mid_study.levels.size() == 2 && mid_study.spent_cell_steps == cost_f2,
          "exact cap funds exactly the first refinement rung");
    check(mid_study.cap_stopped, "next rung exceeds remaining cap");
    const auto& pulse_mid = mid_study.rows[0];
    const auto& cool_mid = mid_study.rows[1];
    check(!pulse_mid.confirmed && pulse_mid.reason == dose_reason_cap_above_budget,
          "pulse row unconfirmed with cap reason");
    near(pulse_mid.error_estimate_K_cell_s, 0.96583, 2e-4, "per-phase pulse delta f2");
    near(pulse_mid.best_dose_K_cell_s, 10.52324, 2e-4, "per-phase pulse f2 dose");
    check(cool_mid.confirmed && cool_mid.reason == dose_reason_within_budget,
          "cool row is confirmed independently under the same cap");
    near(cool_mid.error_estimate_K_cell_s, 0.18296, 2e-4, "per-phase cool delta f2");

    // Cap funds through factor 8: both rows confirm against the budget.
    DoseOptions adequate;
    adequate.budget_K_cell_s = 0.35;
    adequate.compute_cap_cell_steps = cost_f2 + cost_f4 + cost_f8;  // 126
    adequate.max_level = 4;
    const auto ok_study = run_dose_study(plan, mesh, state, adequate);
    check(ok_study.levels.size() == 4 && ok_study.spent_cell_steps == 126,
          "adequate cap runs factors 2,4,8");
    check(ok_study.cap_stopped, "factor 16 rung would exceed the cap");
    for (const auto& row : ok_study.rows) {
        check(row.confirmed && row.reason == dose_reason_within_budget,
              "both phase rows confirm at factor 8");
        check(row.best_level == 3, "finest rung is factor 8 (level 3)");
    }
    near(ok_study.rows[0].best_dose_K_cell_s, 11.29630, 2e-4, "confirmed pulse candidate");
    near(ok_study.rows[1].best_dose_K_cell_s, 4.50528, 2e-4, "confirmed cool candidate");

    // Unlimited cap with max level 4 reaches factor 16 and reports convergence.
    DoseOptions generous;
    generous.budget_K_cell_s = 0.35;
    generous.max_level = 4;
    const auto full_study = run_dose_study(plan, mesh, state, generous);
    check(full_study.levels.size() == 5 && full_study.spent_cell_steps ==
                                               cost_f2 + cost_f4 + cost_f8 + cost_f16,
          "unlimited cap runs the whole ladder");
    check(full_study.limit_reached && !full_study.cap_stopped, "level limit stops ladder");
    for (const auto& row : full_study.rows) {
        check(row.confirmed, "factor 16 ladder confirms");
    }

    // Every study shares the same committed official dose: confirmation work
    // never rewrites or duplicates the ledger value.
    for (const DoseStudy* study : {&tight_study, &mid_study, &ok_study, &full_study}) {
        for (std::size_t p = 0; p < 2; ++p) {
            near(study->rows[p].official_dose_K_cell_s,
                 state.history[p].zones[0].dose_K_cell_s, 0.0, "official dose invariant");
        }
    }
}

void study_is_read_only_and_checkpoint_round_trips_dose() {
    auto plan = dose_fixture(30000.0);
    const auto mesh = build_mesh(plan);
    auto state = start(plan);
    replay_until(plan, mesh, state, 2);

    std::ostringstream before;
    write_checkpoint(before, plan, state);
    DoseOptions options;
    options.max_level = 2;
    options.budget_K_cell_s = 1.0;
    const auto study = run_dose_study(plan, mesh, state, options);
    (void)study;
    std::ostringstream after;
    write_checkpoint(after, plan, state);
    check(before.str() == after.str(), "dose study must not mutate replay state");

    std::istringstream input(before.str());
    auto restored = read_checkpoint(input, plan, mesh);
    for (std::size_t p = 0; p < 2; ++p) {
        check(restored.history[p].zones[0].dose_K_cell_s ==
                  state.history[p].zones[0].dose_K_cell_s,
              "dose survives checkpoint round trip exactly");
    }

    // A tampered dose is rejected by history validation.
    auto tampered = state;
    tampered.history[0].zones[0].dose_K_cell_s = 1e9;
    std::ostringstream bad;
    write_checkpoint(bad, plan, tampered);
    std::istringstream bad_input(bad.str());
    rejects([&] { read_checkpoint(bad_input, plan, mesh); }, "dose");
}

void resume_and_phase_switch_attribute_dose_consistently() {
    auto plan = dose_fixture(30000.0);
    const auto mesh = build_mesh(plan);

    auto direct = start(plan);
    replay_until(plan, mesh, direct, 2);

    auto partial = start(plan);
    replay_until(plan, mesh, partial, find_stop(plan, "pulse"));
    check(partial.next_phase == 1, "pulse stop boundary");
    std::ostringstream checkpoint_stream;
    write_checkpoint(checkpoint_stream, plan, partial);
    std::istringstream checkpoint_input(checkpoint_stream.str());
    auto resumed = read_checkpoint(checkpoint_input, plan, mesh);
    replay_until(plan, mesh, resumed, 2);

    std::ostringstream direct_summary, resumed_summary;
    write_summary(direct_summary, plan, direct);
    write_summary(resumed_summary, plan, resumed);
    check(direct_summary.str() == resumed_summary.str(),
          "resumed summary including dose column equals uninterrupted run");

    // The pulse-phase ladder is independent of the later cool phase and must
    // give identical verdicts whether studied alone or as part of the full
    // calendar with the same options.
    DoseOptions options;
    options.max_level = 3;
    options.budget_K_cell_s = 0.35;
    options.compute_cap_cell_steps = std::numeric_limits<std::uint64_t>::max();
    const auto partial_study = run_dose_study(plan, mesh, partial, options);
    const auto full_study = run_dose_study(plan, mesh, resumed, options);
    check(partial_study.rows.size() == 1 && full_study.rows.size() == 2, "study horizons");
    for (std::size_t k = 0; k < partial_study.levels.size(); ++k) {
        near(partial_study.levels[k].phase_zone_dose[0],
             full_study.levels[k].phase_zone_dose[0], 1e-12,
             "pulse rung dose matches across phase boundary / resume");
    }
    check(partial_study.rows[0].confirmed == full_study.rows[0].confirmed &&
              partial_study.rows[0].reason == full_study.rows[0].reason,
          "budget attribution for the pulse phase survives resume");

    // Report writers render the verdict and ladder without mixing statuses.
    std::ostringstream report;
    write_dose_report(report, plan, resumed, &full_study);
    const std::string text = report.str();
    check(text.find("phase,zone,dose_K_cell_s,status") == 0, "dose report header");
    check(text.find("pulse,core,") != std::string::npos &&
              text.find("cool,core,") != std::string::npos,
          "dose report has both phase rows");
    std::ostringstream ladder;
    write_dose_ladder(ladder, plan, resumed, &full_study);
    check(ladder.str().find("level,factor,substep_dt_s") != std::string::npos,
          "ladder header");
    const auto not_checked = [&] {
        std::ostringstream out;
        write_dose_report(out, plan, direct, nullptr);
        return out.str();
    }();
    check(not_checked.find("not_checked,,,,budget-not-specified") != std::string::npos,
          "default dose report labels rows not checked");
}

void neighbor_driven_hidden_overshoot_is_revealed_by_refinement() {
    // Two stacked cells with different initial temperatures. The preheated
    // south cell dumps heat through a strong inter-cell contact into the cool
    // north (passive) cell while a Robin sink drains the south cell. With one
    // 8 s plan step the passive cell rises far above its 315 K limit inside
    // the interval and falls back to ~314 K by the endpoint: the legacy
    // end-of-step metric and the level-0 endpoint dose both report nothing,
    // while time refinement (same spatial mesh) recovers a large dose.
    Plan plan;
    plan.grid = {1, 2, 1, 2, 1};
    plan.step = 8000;
    plan.zones = {
        {"hot", 0, 1, 0, 1, 1000, 1000, 500, 450, 2000},
        {"passive", 0, 1, 1, 2, 1000, 1000, 500, 300, 315}};
    plan.patches = {{"west", Side::west, 0, 2}, {"east", Side::east, 0, 2},
                    {"south", Side::south, 0, 1}, {"north", Side::north, 0, 1}};
    // South half-cell conduction is 2000 W/K; the Robin film h=353 gives an
    // effective sink conductance of about 300 W/K to 290 K.
    plan.phases = {{"burst", 8000, {0, 0},
                    {{}, {}, {BoundaryKind::convection, 290, 353}, {}}}};
    validate_plan(plan);
    const auto mesh = build_mesh(plan);
    auto state = start(plan);
    replay_until(plan, mesh, state, 1);

    const auto& passive = state.history[0].zones[1];
    check(passive.cell_ms_over == 0 && passive.first_over == -1,
          "end-of-step metric misses the intra-step neighbor overshoot");
    check(passive.dose_K_cell_s == 0.0,
          "coarse endpoint-linear dose also sees no over-temperature interval");
    check(state.history[0].zones[0].dose_K_cell_s == 0.0, "hot zone stays under its high limit");

    DoseOptions reveal;
    reveal.max_level = 4;
    reveal.budget_K_cell_s = 1e9;
    const auto study = run_dose_study(plan, mesh, state, reveal);
    check(study.rows.size() == 2, "two zone rows");
    const auto& passive_row = study.rows[1];
    std::cout << "neighbor hidden-overshoot passive ladder:";
    for (const auto& level : study.levels) {
        std::cout << " f" << level.factor << "=" << level.phase_zone_dose[1];
    }
    std::cout << '\n';
    check(study.levels.size() == 5, "ladder through factor 16");
    for (std::size_t k = 1; k < study.levels.size(); ++k) {
        check(study.levels[k].phase_zone_dose[1] >
                  study.levels[k - 1].phase_zone_dose[1],
              "refinement recovers and grows the hidden neighbor dose");
    }
    check(passive_row.confirmed && passive_row.best_dose_K_cell_s > 50.0,
          "refined passive dose is large and confirmed with a generous budget");

    // With a cap that funds no refinement, the zero coarse result must be
    // labeled unconfirmable rather than reported as a verified zero dose.
    DoseOptions blocked;
    blocked.max_level = 4;
    blocked.budget_K_cell_s = 10.0;
    blocked.compute_cap_cell_steps = 0;
    const auto blocked_study = run_dose_study(plan, mesh, state, blocked);
    const auto& blocked_passive = blocked_study.rows[1];
    check(!blocked_passive.confirmed &&
              blocked_passive.reason == dose_reason_cap_too_small,
          "hidden-overshoot case is unconfirmable without refinement budget");
    check(blocked_passive.official_dose_K_cell_s == 0.0,
          "the unconfirmed row still carries the exact official coarse value");

    // Funding through factor 8 makes the estimate enter a 30 K*cell*s budget.
    DoseOptions funded;
    funded.max_level = 4;
    funded.budget_K_cell_s = 30.0;
    funded.compute_cap_cell_steps = 2 * (2 + 4 + 8);  // cells=2, one macro
    const auto funded_study = run_dose_study(plan, mesh, state, funded);
    const auto& funded_passive = funded_study.rows[1];
    check(funded_study.levels.size() == 4 && funded_study.spent_cell_steps == 28,
          "funded cap runs factors 2,4,8 only");
    check(funded_passive.confirmed, "factor-8 estimate meets the chosen budget");
}

}  // namespace

int main() {
    return fixture::run([] {
        dose_formula_matches_exact_clipped_integrals();
        pulse_dose_converges_to_independent_analytic_reference();
        no_overtemperature_case_is_exactly_zero_and_confirms();
        compute_cap_and_budget_produce_separate_statuses_and_values();
        study_is_read_only_and_checkpoint_round_trips_dose();
        resume_and_phase_switch_attribute_dose_consistently();
        neighbor_driven_hidden_overshoot_is_revealed_by_refinement();
    });
}
