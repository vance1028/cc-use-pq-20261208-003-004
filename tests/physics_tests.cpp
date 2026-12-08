#include "tests/support.hpp"

#include <algorithm>

namespace {
using namespace fixture;
using namespace thermal;

void insulated_equilibrium_has_zero_flux() {
    auto p = uniform(4, 3);
    const auto result = simulate(p);
    check(result.field == std::vector<double>(12, room), "sealed system must preserve constant field");
    const auto& h = result.history[0].zones[0].heat;
    near(h.change(), 0, 0, "equilibrium inventory");
    near(h.boundary, 0, 0, "equilibrium wall transfer");
    check(result.history[0].max_iterations == 0, "zero residual needs no iterations");
    check(result.history[0].zones[0].hottest_cell == 0, "row-major tie in hotspot");
}

void one_cell_checks_all_four_boundary_laws() {
    auto p = uniform(1, 1);
    p.grid.height = 3;
    p.grid.width = 2;
    p.grid.depth = 0.5;
    p.zones[0].kx = 4;
    p.zones[0].ky = 6;
    p.zones[0].capacity = 20;
    p.step = 750;
    auto& phase = p.phases[0];
    phase.duration = p.step;
    phase.sources[0] = 15;
    phase.boundaries = {{BoundaryKind::temperature, 290, 0},
                        {BoundaryKind::convection, 280, 3},
                        {BoundaryKind::flux, 12, 0},
                        {BoundaryKind::insulated, 0, 0}};
    const auto result = simulate(p);
    // The cell extends 1 m from its centre to either vertical wall.
    // Wall area is 1.5 m², the floor area 1 m², and heat capacity 60 J/K.
    const double wall = 6;
    const double film_and_solid = 1.5 / (1.0 / 4 + 1.0 / 3);
    const double exact = (80 * room + wall * 290 + film_and_solid * 280 + 45 + 12) /
                         (80 + wall + film_and_solid);
    near(result.field[0], exact, 2e-12, "implicit one-cell reference");
    const auto& totals = result.history[0];
    near(totals.zones[0].heat.generated, 33.75, 1e-12, "volume heat");
    near(totals.patch_heat[0], 0.75 * wall * (290 - exact), 1e-11, "Dirichlet half-cell");
    near(totals.patch_heat[1], 0.75 * film_and_solid * (280 - exact), 1e-11, "Robin series resistance");
    near(totals.patch_heat[2], 9, 1e-12, "Neumann sign and area");
    near(totals.patch_heat[3], 0, 0, "insulated flux");
    near(totals.zones[0].heat.error(), 0, 1e-10, "one cell energy");
}

void heterogeneous_interface_matches_two_unknown_reference() {
    auto p = uniform(2, 1);
    p.grid.width = 2;
    p.zones = {{"ceramic", 0, 1, 0, 1, 1, 50, 10, 350, 400},
               {"metal", 1, 2, 0, 1, 9, 70, 20, 300, 400}};
    p.phases[0].sources = {0, 0};
    const auto result = simulate(p);
    // Two sealed control volumes exchange equal energy, with series
    // resistances 0.5/1 and 0.5/9. Solve for joules crossing in one second.
    const double resistance = 0.5 + 0.5 / 9;
    const double transported = (350 - 300) / (resistance + 1.0 / 10 + 1.0 / 20);
    near(result.field[0], 350 - transported / 10, 1e-11, "ceramic cell");
    near(result.field[1], 300 + transported / 20, 1e-11, "metal cell");
    const auto& zones = result.history[0].zones;
    near(zones[0].heat.exchange, -transported, 1e-10, "ceramic loss");
    near(zones[1].heat.exchange, transported, 1e-10, "metal gain");
    near(zones[0].heat.change() + zones[1].heat.change(), 0, 1e-10, "sealed material interface");
}

void sealed_vertical_pair_uses_y_conductivity() {
    auto p = uniform(1, 2);
    p.grid.height = 2;
    p.zones = {{"bottom", 0, 1, 0, 1, 100, 2, 12, 280, 400},
               {"top", 0, 1, 1, 2, 200, 8, 6, 340, 400}};
    p.phases[0].sources = {0, 0};
    const auto result = simulate(p);
    const double energy = 60 / (0.5 / 2 + 0.5 / 8 + 1.0 / 12 + 1.0 / 6);
    near(result.field[0], 280 + energy / 12, 1e-11, "vertical receiving cell");
    near(result.field[1], 340 - energy / 6, 1e-11, "vertical shedding cell");
    near(result.history[0].zones[1].heat.exchange, -energy, 1e-10, "signed vertical transfer");
}

double transient_error(Tick step) {
    auto p = uniform(1, 1);
    p.step = step;
    p.zones[0].capacity = 10;
    p.zones[0].initial = 340;
    const double a = 8;
    const double b = 5;
    p.zones[0].kx = a;
    p.phases[0].boundaries[0] = {BoundaryKind::convection, 300, b};
    p.phases[0].duration = 2000;
    const auto result = simulate(p);
    const double g = 1 / (0.5 / a + 1 / b);
    const double exact = 300 + 40 * std::exp(-g * 2 / 10);
    const auto value = result.field[0];
    check(value > exact && value < 340, "backward Euler should undershoot exponential cooling");
    return value - exact;
}

void temporal_refinement_converges_to_continuous_decay() {
    const auto e1 = transient_error(200);
    const auto e2 = transient_error(100);
    const auto e3 = transient_error(50);
    const auto e4 = transient_error(25);
    std::cout << "temporal errors K: " << e1 << ' ' << e2 << ' ' << e3 << ' ' << e4 << '\n';
    check(e1 / e2 > 1.9 && e1 / e2 < 2.02, "first-order decay under first timestep halving");
    check(e2 / e3 > 1.9 && e2 / e3 < 2.02, "first-order decay under second timestep halving");
    check(e3 / e4 > 1.9 && e3 / e4 < 2.02, "first-order decay under third timestep halving");
    check(e4 < 0.07, "fine timestep absolute temperature error");
}

double spatial_error(std::size_t n) {
    auto p = uniform(n, n);
    p.zones.clear();
    p.phases[0].sources.clear();
    p.phases[0].boundaries.assign(4, {BoundaryKind::temperature, room, 0});
    const double pi = std::acos(-1.0);
    const double amplitude = 8;
    const double kx = 2;
    const double ky = 3;
    const auto mode = [&](std::size_t x, std::size_t y) {
        return std::sin(pi * (x + 0.5) / n) * std::sin(pi * (y + 0.5) / n);
    };
    for (std::size_t y = 0; y < n; ++y) {
        for (std::size_t x = 0; x < n; ++x) {
            const auto id = p.grid.index(x, y);
            p.zones.push_back({"z" + std::to_string(id), x, x + 1, y, y + 1, kx, ky, 1, room, 400});
            p.phases[0].sources.push_back(amplitude * (kx + ky) * pi * pi * mode(x, y));
        }
    }
    p.step = 1000000;
    p.phases[0].duration = 2 * p.step;
    const auto result = simulate(p);
    // Independent steady solution is room + A sin(pi x) sin(pi y).
    // Two very long implicit steps leave a negligible transient.
    double squared_error = 0;
    for (std::size_t y = 0; y < n; ++y) {
        for (std::size_t x = 0; x < n; ++x) {
            const auto expected = room + amplitude * mode(x, y);
            const auto error = result.field[p.grid.index(x, y)] - expected;
            squared_error += error * error;
        }
    }
    return std::sqrt(squared_error / p.grid.size());
}

void spatial_refinement_converges_to_manufactured_solution() {
    const auto e1 = spatial_error(4);
    const auto e2 = spatial_error(8);
    const auto e3 = spatial_error(16);
    std::cout << "spatial RMS errors K: " << e1 << ' ' << e2 << ' ' << e3 << '\n';
    check(e1 / e2 > 3.9 && e1 / e2 < 4.2, "second-order spatial convergence after first refinement");
    check(e2 / e3 > 3.9 && e2 / e3 < 4.2, "second-order spatial convergence after second refinement");
    check(e3 < 0.014, "fine-grid absolute RMS error");
}

void switched_load_stops_at_event_time() {
    auto p = uniform(4, 3);
    p.step = 700;
    p.phases = {{"pulse", 1050, {220}, std::vector<Boundary>(4)},
                {"off", 1200, {0}, std::vector<Boundary>(4)}};
    const auto result = simulate(p);
    for (double t : result.field) {
        near(t, 302.31, 2e-12, "fully insulated heating with short final step");
    }
    check(result.history[0].steps == 2 && result.history[1].steps == 2, "phase-local step count");
    near(result.history[0].zones[0].heat.generated, 231, 1e-10, "no heat beyond switch");
    near(result.history[1].zones[0].heat.generated, 0, 0, "rest has no source");
}

void strips_and_corners_are_not_double_counted() {
    auto p = uniform(2, 2);
    p.patches[2].end = 1;
    p.patches.push_back({"floor_b", Side::south, 1, 2});
    p.phases[0].boundaries = {{BoundaryKind::flux, 4, 0}, {},
        {BoundaryKind::flux, 20, 0}, {}, {BoundaryKind::flux, -18, 0}};
    const auto result = simulate(p);
    const auto& heat = result.history[0].patch_heat;
    near(heat[0], 4, 1e-13, "two west faces");
    near(heat[1], 0, 0, "east insulated");
    near(heat[2], 10, 1e-13, "south-west corner south face");
    near(heat[4], -9, 1e-13, "south-east corner south face");
    check(result.field[0] > result.field[2] && result.field[3] > result.field[1], "local boundary effect");
    near(result.history[0].zones[0].heat.change(), 5, 1e-10, "total signed flux");
}

}

int main() {
    return fixture::run([] {
        insulated_equilibrium_has_zero_flux();
        one_cell_checks_all_four_boundary_laws();
        heterogeneous_interface_matches_two_unknown_reference();
        sealed_vertical_pair_uses_y_conductivity();
        temporal_refinement_converges_to_continuous_decay();
        spatial_refinement_converges_to_manufactured_solution();
        switched_load_stops_at_event_time();
        strips_and_corners_are_not_double_counted();
    });
}
