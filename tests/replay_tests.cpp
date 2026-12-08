#include "tests/support.hpp"

#include "audit/report.hpp"
#include "replay/checkpoint.hpp"

#include <iomanip>
#include <string_view>

namespace {
using namespace fixture;
using namespace thermal;

Plan thermal_cycle() {
    auto p = uniform(2, 1);
    p.grid.width = 2;
    p.step = 700;
    p.identity = 0x787189ac;
    p.zones = {{"cell", 0, 1, 0, 1, 2, 3, 10, 300, 305},
               {"plate", 1, 2, 0, 1, 6, 8, 30, 298, 298}};
    p.patches = {{"left", Side::west, 0, 1}, {"right", Side::east, 0, 1},
                 {"base_core", Side::south, 0, 1}, {"base_plate", Side::south, 1, 2},
                 {"roof", Side::north, 0, 2}};
    p.phases = {
        {"load", 1100, {140, 0}, {{}, {}, {}, {BoundaryKind::flux, 6, 0}, {}}},
        {"cool", 1600, {0, 0}, {{BoundaryKind::temperature, 291, 0},
            {BoundaryKind::convection, 290, 7}, {}, {}, {}}},
        {"rest", 300, {0, 0}, std::vector<Boundary>(5)}
    };
    validate_plan(p);
    return p;
}

std::string checkpoint(const Plan& plan, const ReplayState& state) {
    std::ostringstream out;
    write_checkpoint(out, plan, state);
    return out.str();
}

ReplayState restore(const Plan& p, const Mesh& mesh, const std::string& data) {
    std::istringstream input(data);
    return read_checkpoint(input, p, mesh);
}

std::string with_checksum(std::string body) {
    std::ostringstream out;
    out << body << "checksum " << std::hex << std::setw(16) << std::setfill('0') << checksum(body) << '\n';
    return out.str();
}

void thermal_cycle_tracks_boundary_exchange_and_exposure() {
    auto p = thermal_cycle();
    const auto mesh = build_mesh(p);
    auto state = start(p);
    replay_until(p, mesh, state, 3);
    const auto& load = state.history[0];
    check(load.begin == 0 && load.end == 1100 && load.steps == 2, "load phase splits final step");
    near(load.patch_heat[3], 6.6, 1e-12, "patch source applies only to plate face");
    near(load.patch_heat[1], 0, 0, "inactive side insulation");
    near(load.zones[0].heat.generated, 154, 1e-12, "scheduled heat integral");
    near(load.zones[1].heat.generated, 0, 0, "plate has no volumetric generation");
    near(load.zones[0].heat.boundary, 0, 0, "core sees no boundary heating");
    near(load.zones[1].heat.boundary, 6.6, 1e-12, "plate has positive incoming boundary heat");
    check(load.zones[0].heat.exchange < 0, "passive plate removes heat from core");
    near(load.zones[0].heat.exchange, -load.zones[1].heat.exchange, 1e-11, "paired inter-zone transfer");
    const auto& core = load.zones[0];
    check(core.maximum > 310 && core.maximum_at == 1100 && core.hottest_cell == 0, "record hot core");
    check(core.first_over == 700 && core.cell_ms_over == 1100, "right-end weighted exposure");
    check(load.zones[1].first_over == 700, "temperature equal to limit does not count");
    const auto& cool = state.history[1];
    check(cool.begin == load.end && cool.end == 2700 && cool.steps == 3, "cooling clock and step count");
    near(cool.zones[0].heat.start, core.heat.end, 0, "next phase inventory carries over");
    check(cool.patch_heat[0] < 0 && cool.patch_heat[1] < 0, "two cooling laws remove heat");
    near(cool.zones[0].heat.generated, 0, 0, "load does not leak into cooldown");
    check(cool.zones[0].maximum_at == load.end && cool.zones[0].first_over == load.end,
          "new phase samples inherited field");
    for (const auto& frame : state.history) {
        for (const auto& zone : frame.zones) {
            near(zone.heat.error(), 0, 5e-10, "phase-local energy closure");
        }
    }
    const auto& rest = state.history.back();
    near(rest.zones[0].heat.change() + rest.zones[1].heat.change(), 0, 5e-10, "sealed cooldown conserves heat");
    check(rest.end == 3000 && rest.steps == 1, "exact calendar end");
}

void round_trip_preserves_reports_and_field() {
    const auto p = thermal_cycle();
    const auto mesh = build_mesh(p);
    auto direct = start(p);
    replay_until(p, mesh, direct, 3);
    auto partial = start(p);
    replay_until(p, mesh, partial, find_stop(p, "load"));
    check(partial.next_phase == 1 && partial.history.size() == 1, "phase before restart committed");
    const auto bytes = checkpoint(p, partial);
    auto loaded = restore(p, mesh, bytes);
    check(loaded.field == partial.field, "all persisted floating-point values round trip");
    check(checkpoint(p, loaded) == bytes, "checkpoint bytes round trip");
    replay_until(p, mesh, loaded, 1);
    check(checkpoint(p, loaded) == bytes, "same stop is idempotent");
    replay_until(p, mesh, loaded, 2);
    loaded = restore(p, mesh, checkpoint(p, loaded));
    replay_until(p, mesh, loaded, p.phases.size());
    check(checkpoint(p, loaded) == checkpoint(p, direct), "multiple resumes preserve all phase thermodynamics");
    for (auto writer : {write_summary, write_wall_report, write_field}) {
        std::ostringstream expected, resumed;
        writer(expected, p, direct);
        writer(resumed, p, loaded);
        check(resumed.str() == expected.str(), "resume report equals uninterrupted report");
    }
    rejects([&] { replay_until(p, mesh, loaded, 2); }, "stop phase precedes");
    rejects([&] { replay_until(p, mesh, loaded, 4); }, "outside the calendar");
    rejects([&] { find_stop(p, "unknown"); }, "unknown stop phase");
}

void corrupt_and_inconsistent_checkpoints_are_rejected() {
    const auto p = thermal_cycle();
    const auto mesh = build_mesh(p);
    auto state = start(p);
    replay_until(p, mesh, state, 1);
    const auto bytes = checkpoint(p, state);
    const auto marker = bytes.rfind("checksum ");
    check(marker != std::string::npos, "checkpoint checksum trailer");
    const auto body = bytes.substr(0, marker);
    const auto reject_data = [&](const std::string& contents, const std::string& reason) {
        rejects([&] { restore(p, mesh, contents); }, reason);
    };
    reject_data(bytes.substr(0, bytes.size() - 1), "incomplete");
    reject_data(bytes + "\n", "missing checkpoint checksum");
    reject_data(replace_once(bytes, "cursor 1", "cursor 0"), "checksum mismatch");
    reject_data(with_checksum(replace_once(body, "thermal-checkpoint 1", "thermal-checkpoint 2")), "version");
    reject_data(with_checksum(replace_once(body, "field 2", "field 3")), "incompatible dimensions");
    reject_data(with_checksum(replace_once(body, "cursor 1", "cursor 300")), "incompatible dimensions");
    reject_data(with_checksum(replace_once(body, "phase 0 1100", "phase 0 1099")), "invalid completed phase");
    reject_data(with_checksum(body + "trailing\n"), "unexpected checkpoint contents");
    auto incompatible = p;
    ++incompatible.identity;
    rejects([&] { restore(incompatible, mesh, bytes); }, "different plan");

    auto changed = state;
    changed.field[0] += 1;
    reject_data(checkpoint(p, changed), "inventory does not match");
    changed = state;
    changed.history[0].zones[0].hottest_cell = 1;
    reject_data(checkpoint(p, changed), "historical temperature");
    changed = state;
    changed.history[0].zones[0].first_over = -1;
    reject_data(checkpoint(p, changed), "exposure disagree");
    changed = state;
    changed.history[0].patch_heat[3] *= -1;
    reject_data(checkpoint(p, changed), "ledger does not reconcile");
    changed = state;
    changed.history[0].patch_heat[3] -= 3;
    changed.history[0].patch_heat[4] += 3;
    reject_data(checkpoint(p, changed), "prescribed heat flux does not match");
    changed = state;
    changed.history[0].zones[0].maximum -= 1;
    reject_data(checkpoint(p, changed), "field and historical hotspot disagree");
    changed = state;
    changed.history[0].zones[0].heat.exchange = 0;
    reject_data(checkpoint(p, changed), "zone energy does not balance");
    changed = state;
    changed.history[0].zones[0].cell_ms_over = 10000000;
    reject_data(checkpoint(p, changed), "invalid historical temperature or exposure");
}

void rejected_phase_leaves_last_completed_boundary_intact() {
    auto p = uniform(1, 1);
    p.phases.push_back({"fault", 1000, {0}, std::vector<Boundary>(4)});
    p.phases.back().boundaries[0] = {BoundaryKind::flux, -1e6, 0};
    validate_plan(p);
    const auto mesh = build_mesh(p);
    auto state = start(p);
    const auto initial = restore(p, mesh, checkpoint(p, state));
    check(initial.next_phase == 0 && initial.field == state.field, "initial checkpoint");
    rejects([&] { replay_until(p, mesh, state, 2); }, "phase fault at 1000 ms: computed non-physical");
    check(state.next_phase == 1 && state.history.size() == 1, "commit only complete phases");
    near(state.field[0], room, 0, "failed phase leaves committed field intact");
    const auto candidate = checkpoint(p, state);
    auto recovered = restore(p, mesh, candidate);
    check(checkpoint(p, recovered) == candidate, "last valid phase stays restorable");
    rejects([&] { replay_until(p, mesh, recovered, 2); }, "non-physical temperature");
    check(checkpoint(p, recovered) == candidate, "retry does not alter the recovery boundary");
}

}

int main() {
    return fixture::run([] {
        thermal_cycle_tracks_boundary_exchange_and_exposure();
        round_trip_preserves_reports_and_field();
        corrupt_and_inconsistent_checkpoints_are_rejected();
        rejected_phase_leaves_last_completed_boundary_intact();
    });
}
