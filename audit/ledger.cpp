#include "audit/ledger.hpp"

#include "audit/dose.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace thermal {
namespace {

void sample(const Plan& plan, const std::vector<double>& field, Tick time,
            Tick weighted_duration, std::vector<ZoneSummary>& summary) {
    for (std::size_t i = 0; i < field.size(); ++i) {
        const auto id = plan.cell_zones[i];
        auto& zone = summary[id];
        const auto value = field[i];
        if (value > zone.maximum) {
            zone.maximum = value;
            zone.hottest_cell = i;
            zone.maximum_at = time;
        }
        if (value > plan.zones[id].limit) {
            if (zone.first_over == -1) {
                zone.first_over = time;
            }
            zone.cell_ms_over += static_cast<std::uint64_t>(weighted_duration);
        }
    }
}

struct TransferTotals {
    explicit TransferTotals(const Plan& plan)
        : generated(plan.zones.size()), boundary(plan.zones.size()),
          exchange(plan.zones.size()), patches(plan.patches.size()) {}
    std::vector<long double> generated;
    std::vector<long double> boundary;
    std::vector<long double> exchange;
    std::vector<long double> patches;
};

TransferTotals integrate_transfers(const Plan& plan, const Mesh& mesh, const Loads& loads,
                                   const std::vector<double>& field, Tick elapsed) {
    TransferTotals heat(plan);
    const auto dt = seconds(elapsed);
    for (std::size_t i = 0; i < field.size(); ++i) {
        heat.generated[plan.cell_zones[i]] += dt * loads.source_watts[i];
    }
    for (std::size_t i = 0; i < mesh.walls.size(); ++i) {
        const auto& face = mesh.walls[i];
        const auto energy = dt * loads.wall_laws[i].incoming(field[face.cell]);
        heat.boundary[plan.cell_zones[face.cell]] += energy;
        heat.patches[face.patch] += energy;
    }
    for (const auto& link : mesh.contacts) {
        const auto a = plan.cell_zones[link.a];
        const auto b = plan.cell_zones[link.b];
        if (a != b) {
            const auto into_a = dt * link.conductance * (field[link.b] - field[link.a]);
            heat.exchange[a] += into_a;
            heat.exchange[b] -= into_a;
        }
    }
    return heat;
}

bool close(double a, double b, double scale) {
    return std::isfinite(a) && std::isfinite(b) && std::abs(a - b) <= 2e-8 * scale + 1e-8;
}

void check_totals(const PhaseSummary& phase) {
    long double patch_total = 0;
    long double zone_boundary = 0;
    long double zone_exchange = 0;
    double scale = 0;
    for (auto transfer : phase.patch_heat) {
        patch_total += transfer;
        scale += std::abs(transfer);
    }
    for (const auto& summary : phase.zones) {
        const auto& h = summary.heat;
        if (!balances(h) || h.generated < 0) {
            throw std::runtime_error("zone energy does not balance");
        }
        zone_boundary += h.boundary;
        zone_exchange += h.exchange;
        scale += std::abs(h.exchange) + std::abs(h.boundary);
    }
    if (!close(static_cast<double>(patch_total), static_cast<double>(zone_boundary), scale) ||
        !close(static_cast<double>(zone_exchange), 0, scale)) {
        throw std::runtime_error("patch or inter-zone heat ledger does not reconcile");
    }
}

void validate_zone(const Plan& plan, const PhaseSummary& frame, std::size_t id, std::size_t cells) {
    const auto& zone = frame.zones[id];
    const auto scheduled = [&](Tick clock) {
        return clock >= frame.begin && clock <= frame.end &&
               (clock == frame.end || (clock - frame.begin) % plan.step == 0);
    };
    if (!std::isfinite(zone.maximum) || zone.maximum <= 0 ||
        zone.hottest_cell >= plan.grid.size() || plan.cell_zones[zone.hottest_cell] != id ||
        !scheduled(zone.maximum_at) || (zone.first_over != -1 && !scheduled(zone.first_over)) ||
        zone.cell_ms_over > cells * static_cast<std::uint64_t>(frame.end - frame.begin)) {
        throw std::runtime_error("invalid historical temperature or exposure");
    }
    if (!std::isfinite(zone.dose_K_cell_s) || zone.dose_K_cell_s < 0.0) {
        throw std::runtime_error("invalid integrated over-temperature dose");
    }
    const auto limit = plan.zones[id].limit;
    const double span_seconds = seconds(frame.end - frame.begin);
    const double dose_bound = static_cast<double>(cells) * span_seconds *
                              std::max(0.0, zone.maximum - limit);
    // Every step interval is tiled by endpoints that are all sampled, and the
    // clipped-linear integral never exceeds dt times the largest endpoint
    // excess, so the phase dose cannot exceed this endpoint-derived bound.
    if (zone.dose_K_cell_s >
        dose_bound * (1.0 + 1e-12) + 1e-9 * std::max(1.0, dose_bound)) {
        throw std::runtime_error("integrated over-temperature dose exceeds its bound");
    }
    if ((zone.maximum > limit && zone.dose_K_cell_s == 0.0) ||
        (zone.maximum <= limit && zone.dose_K_cell_s != 0.0)) {
        throw std::runtime_error("integrated dose and over-limit samples disagree");
    }
    if ((zone.maximum > limit) != (zone.first_over != -1) ||
        (zone.first_over != -1 && zone.first_over > zone.maximum_at) ||
        (zone.first_over == -1 && zone.cell_ms_over != 0)) {
        throw std::runtime_error("historical temperature and exposure disagree");
    }
}

void verify_inventory(double observed, double expected) {
    if (!close(observed, expected, std::max(std::abs(observed), std::abs(expected)))) {
        throw std::runtime_error("stored heat inventory does not match the phase boundary");
    }
}

void verify_prescribed_patch(const Plan& plan, std::size_t id, const Boundary& law,
                             Tick duration, double energy) {
    if (law.kind == BoundaryKind::insulated && energy != 0) {
        throw std::runtime_error("insulated patch has nonzero transfer");
    }
    if (law.kind == BoundaryKind::flux) {
        const auto& patch = plan.patches[id];
        const auto side = patch.side;
        const auto face_width = (side == Side::west || side == Side::east)
            ? plan.grid.dy() : plan.grid.dx();
        const double expected = law.value * face_width * plan.grid.depth *
                                static_cast<double>(patch.end - patch.begin) * seconds(duration);
        if (!close(energy, expected, std::abs(expected))) {
            throw std::runtime_error("prescribed heat flux does not match the patch ledger");
        }
    }
}

void verify_terminal_sample(const Plan& plan, const std::vector<double>& field,
                            const PhaseSummary& frame) {
    for (std::size_t i = 0; i < field.size(); ++i) {
        const auto& zone = frame.zones[plan.cell_zones[i]];
        if (field[i] > zone.maximum ||
            (frame.end == zone.maximum_at && i == zone.hottest_cell && field[i] != zone.maximum)) {
            throw std::runtime_error("last field and historical hotspot disagree");
        }
    }
}

}

bool balances(const HeatBalance& tally) noexcept {
    const auto scale = std::abs(tally.start) + std::abs(tally.end) + std::abs(tally.generated)
                     + std::abs(tally.boundary) + std::abs(tally.exchange);
    return std::isfinite(scale) && close(tally.error(), 0, scale);
}

std::vector<double> zone_inventory(const Plan& plan, const Mesh& mesh, const std::vector<double>& field) {
    std::vector<long double> sums(plan.zones.size());
    for (std::size_t i = 0; i < field.size(); ++i) {
        sums[plan.cell_zones[i]] += static_cast<long double>(mesh.capacities[i]) *
                                  (static_cast<long double>(field[i]) - reference_temperature);
    }
    return {sums.begin(), sums.end()};
}

PhaseSummary open_phase(const Plan& plan, const Mesh& mesh, Tick begin, const std::vector<double>& field) {
    PhaseSummary summary;
    summary.begin = begin;
    summary.end = begin;
    summary.zones.resize(plan.zones.size());
    summary.patch_heat.resize(plan.patches.size());
    const auto inventory = zone_inventory(plan, mesh, field);
    for (std::size_t id = 0; id < inventory.size(); ++id) {
        summary.zones[id].heat.start = inventory[id];
        summary.zones[id].heat.end = inventory[id];
    }
    sample(plan, field, begin, 0, summary.zones);
    return summary;
}

void record_step(const Plan& plan, const Mesh& mesh, const Loads& loads, Tick end,
                 const std::vector<double>& old, const StepResult& result, PhaseSummary& phase) {
    if (end <= phase.end || old.size() != plan.grid.size() ||
        result.temperatures.size() != plan.grid.size()) {
        throw std::logic_error("invalid ledger step");
    }
    const auto elapsed = end - phase.end;
    const auto& field = result.temperatures;
    const auto before = zone_inventory(plan, mesh, old);
    const auto after = zone_inventory(plan, mesh, field);
    const auto transfers = integrate_transfers(plan, mesh, loads, field, elapsed);

    // Commit the sample only after each local balance passes, including the
    // opposite signs for energy exchanged by a pair of material zones.
    std::vector<HeatBalance> step;
    step.reserve(plan.zones.size());
    for (std::size_t z = 0; z < plan.zones.size(); ++z) {
        step.push_back({before[z], after[z], static_cast<double>(transfers.generated[z]),
                        static_cast<double>(transfers.boundary[z]), static_cast<double>(transfers.exchange[z])});
        if (!balances(step.back())) {
            throw std::runtime_error("step energy imbalance in zone " + plan.zones[z].name);
        }
    }
    for (std::size_t z = 0; z < step.size(); ++z) {
        auto& total = phase.zones[z].heat;
        total.end = step[z].end;
        total.generated += step[z].generated;
        total.boundary += step[z].boundary;
        total.exchange += step[z].exchange;
    }
    for (std::size_t p = 0; p < phase.patch_heat.size(); ++p) {
        phase.patch_heat[p] += static_cast<double>(transfers.patches[p]);
    }
    // Integrate the clipped excess on this accepted interval only. Refinement
    // trials run in a separate scratch pass and are never merged here, so a
    // discarded or recomputed substep can never be counted twice.
    const double dose_dt_seconds = seconds(elapsed);
    for (std::size_t i = 0; i < field.size(); ++i) {
        const auto id = plan.cell_zones[i];
        phase.zones[id].dose_K_cell_s += dose_cell_integral(
            old[i], field[i], plan.zones[id].limit, dose_dt_seconds);
    }
    sample(plan, field, end, elapsed, phase.zones);
    phase.end = end;
    ++phase.steps;
    phase.max_iterations = std::max(phase.max_iterations, result.iterations);
    phase.max_residual = std::max(phase.max_residual, result.residual_watts);
}

void validate_completed_phase(const Plan& plan, std::size_t index, const PhaseSummary& frame) {
    const auto& phase = plan.phases.at(index);
    const auto duration = phase.duration;
    const auto steps = static_cast<std::uint64_t>((duration + plan.step - 1) / plan.step);
    if (frame.end != plan.phase_ends[index] || frame.begin != frame.end - duration ||
        frame.steps != steps || frame.max_iterations > 4000 || frame.max_residual < 0 ||
        !std::isfinite(frame.max_residual) || frame.zones.size() != plan.zones.size() ||
        frame.patch_heat.size() != plan.patches.size()) {
        throw std::runtime_error("invalid completed phase in history");
    }
    check_totals(frame);
    for (std::size_t z = 0; z < plan.zones.size(); ++z) {
        const auto& bounds = plan.zones[z];
        const auto cells = (bounds.x1 - bounds.x0) * (bounds.y1 - bounds.y0);
        validate_zone(plan, frame, z, cells);
        const double expected = phase.sources[z] * plan.grid.volume() *
                                static_cast<double>(cells) * seconds(duration);
        verify_inventory(frame.zones[z].heat.generated, expected);
    }
    for (std::size_t p = 0; p < phase.boundaries.size(); ++p) {
        verify_prescribed_patch(plan, p, phase.boundaries[p], duration, frame.patch_heat[p]);
    }
}

void validate_history(const Plan& plan, const Mesh& mesh, const std::vector<double>& field,
                      std::size_t next_phase, const std::vector<PhaseSummary>& history) {
    if (history.size() != next_phase || next_phase > plan.phases.size() || field.size() != plan.grid.size()) {
        throw std::runtime_error("history and phase cursor disagree");
    }
    for (double value : field) {
        if (!std::isfinite(value) || value <= 0) {
            throw std::runtime_error("invalid checkpoint temperature");
        }
    }
    auto prior = zone_inventory(plan, mesh, initial_field(plan));
    for (std::size_t p = 0; p < next_phase; ++p) {
        const auto& frame = history[p];
        validate_completed_phase(plan, p, frame);
        for (std::size_t z = 0; z < plan.zones.size(); ++z) {
            verify_inventory(frame.zones[z].heat.start, prior[z]);
            prior[z] = frame.zones[z].heat.end;
        }
    }
    const auto final = zone_inventory(plan, mesh, field);
    for (std::size_t z = 0; z < final.size(); ++z) {
        verify_inventory(final[z], prior[z]);
    }
    if (history.empty() && field != initial_field(plan)) {
        throw std::runtime_error("noninitial field at beginning of calendar");
    }
    if (!history.empty()) {
        verify_terminal_sample(plan, field, history.back());
    }
}

}
