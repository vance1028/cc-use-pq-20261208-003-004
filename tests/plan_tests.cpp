#include "tests/support.hpp"

#include <array>
#include <limits>

namespace {
using namespace fixture;
using namespace thermal;

const std::string valid = R"(# Example with a split wall and a corner occupying two faces
thermal-plan 1
mesh 3 2 0.3 0.2 0.01
step 5
zone interior 0 2 0 2 2 1 1e5 290 325
zone skin 2 3 0 2 7 8 2e5 300 310
patch left west 0 2
patch right east 0 2
patch floor0 south 0 2
patch floor1 south 2 3
patch roof north 0 3
phase charge 7
power skin 500
power interior 10500
edge left insulated
edge right convection 290 9
edge floor0 flux -8
edge floor1 flux 2
edge roof temperature 293
end
phase rest 11
power interior 0
power skin 0
edge left temperature 290
edge right convection 290 7
edge floor0 insulated
edge floor1 insulated
edge roof flux -1
end # comment
)";

void valid_plan_resolves_geometry_and_calendar() {
    const auto p = parse(valid);
    check(p.grid.size() == 6, "mesh dimension");
    near(p.grid.volume(), 0.0001, 1e-16, "cell volume");
    check(p.cell_zones == std::vector<std::size_t>({0, 0, 1, 0, 0, 1}), "row-major ownership");
    check(p.zones[0].name == "interior" && p.zones[1].capacity == 200000, "material declarations");
    check(p.patches[3].side == Side::south && p.patches[3].begin == 2, "split floor mapping");
    check(p.phases[0].sources == std::vector<double>({10500, 500}), "name-based power mapping");
    check(p.phases[0].boundaries[1].kind == BoundaryKind::convection, "wall kind");
    near(p.phases[0].boundaries[1].coefficient, 9, 0, "film coefficient");
    near(p.phases[0].boundaries[2].value, -8, 0, "flux sign");
    check(p.phases[1].boundaries[4].kind == BoundaryKind::flux, "phase updates same physical patch");
    check(p.phase_ends == std::vector<Tick>({7, 18}), "calendar ends");
    check(p.phase_at(0) == 0 && p.phase_at(6) == 0, "first half-open phase");
    check(p.phase_at(7) == 1 && p.phase_at(17) == 1, "right-continuous phase lookup");
    rejects([&] { p.phase_at(18); }, "outside run calendar");
    rejects([&] { p.phase_at(-1); }, "outside run calendar");
}

void declaration_order_and_identity() {
    const auto p = parse(valid);
    const auto q = parse(valid + "# same values, exact bytes differ\n");
    check(q.phases[0].sources == p.phases[0].sources, "comment is not a load");
    check(p.identity != q.identity, "resume identity covers exact bytes");
    std::string windows;
    for (const char c : valid) {
        if (c == '\n') {
            windows += '\r';
        }
        windows += c;
    }
    const auto r = parse(windows);
    check(r.phases[0].sources == p.phases[0].sources, "CRLF parses identically");
    check(r.identity != p.identity, "CRLF changes identity");
    check(parse(valid.substr(0, valid.size() - 1)).phases.size() == 2, "terminal newline optional");
}

void malformed_records_have_diagnostics() {
    struct BadCase {
        const char* from;
        const char* to;
        const char* message;
    };
    const std::array cases{
        BadCase{"thermal-plan 1", "thermal-plan 2", "format version"},
        BadCase{"mesh 3 2", "mesh -3 2", "invalid integer"},
        BadCase{"0.3 0.2", "0.3e 0.2", "invalid number"},
        BadCase{"0.3 0.2", "nan 0.2", "invalid number"},
        BadCase{"0.3 0.2", "1e309 0.2", "invalid number"},
        BadCase{"step 5", "step 4.5", "invalid integer"},
        BadCase{"step 5", "step 5 something", "unexpected trailing field"},
        BadCase{"step 5", "step", "expected step milliseconds"},
        BadCase{"step 5", "step 5\nstep 5", "duplicate step"},
        BadCase{"step 5", "mesh 3 2 1 1 1\nstep 5", "duplicate mesh"},
        BadCase{"zone skin", "zone interior", "duplicate identifier"},
        BadCase{"zone skin", "zone s,kin", "invalid identifier"},
        BadCase{"patch roof north", "patch roof top", "unknown side"},
        BadCase{"patch roof north", "patch right north", "duplicate identifier"},
        BadCase{"edge roof temperature 293", "edge roof sudden 293", "unknown boundary kind"},
        BadCase{"edge roof temperature 293", "edge roof temperature", "expected wall temperature"},
        BadCase{"power skin 500", "power skin 500\npower skin 500", "duplicate phase assignment"},
        BadCase{"edge right convection 290 9", "edge right insulated\nedge right insulated", "duplicate phase assignment"},
        BadCase{"power skin 500", "power missing 500", "undeclared identifier"},
        BadCase{"edge floor0 flux -8", "edge floor_0 flux -8", "undeclared identifier"},
        BadCase{"power skin 500\n", "", "missing power for skin"},
        BadCase{"edge floor0 flux -8\n", "", "missing edge for floor0"},
        BadCase{"phase rest 11", "phase charge 11", "duplicate identifier"},
        BadCase{"end\nphase rest", "phase rest", "missing end"},
        BadCase{"phase rest 11", "step 23\nphase rest 11", "geometry declarations"},
        BadCase{"end # comment", "# comment", "incomplete plan"}
    };
    for (const auto& bad : cases) {
        rejects([&] { parse(replace_once(valid, bad.from, bad.to)); }, bad.message);
    }
    rejects([&] { parse(replace_once(valid, "step 5", "step -5")); }, "step must be positive");
    rejects([&] { parse(valid + std::string(1100, 'x')); }, "line exceeds 1024");
    rejects([&] { parse(valid + std::string(1, '\0')); }, "cannot read plan text");
    rejects([&] { parse(std::string(8 * 1024 * 1024 + 1, ' ')); }, "plan exceeds 8 MiB");
}

void invalid_geometry_never_reaches_solver() {
    rejects([&] { parse(replace_once(valid, "skin 2 3", "skin 1 3")); }, "overlapping zone");
    rejects([&] { parse(replace_once(valid, "interior 0 2", "interior 0 1")); }, "zones do not cover");
    rejects([&] { parse(replace_once(valid, "skin 2 3", "skin 3 3")); }, "empty or out-of-grid zone");
    rejects([&] { parse(replace_once(valid, "right east 0 2", "right east 0 3")); }, "out-of-grid patch");
    rejects([&] { parse(replace_once(valid, "floor1 south 2 3", "floor1 south 1 3")); }, "overlapping boundary");
    rejects([&] { parse(replace_once(valid, "roof north 0 3", "roof north 0 2")); }, "uncovered boundary");
    rejects([&] { parse(replace_once(valid, "mesh 3 2", "mesh 0 2")); }, "invalid grid");
    rejects([&] { parse(replace_once(valid, "mesh 3 2", "mesh 262145 2")); }, "invalid grid");
    rejects([&] { parse(replace_once(valid, "mesh 3 2", "mesh 3 18446744073709551615")); }, "invalid grid");
}

void invalid_physics_and_time_never_reach_solver() {
    rejects([&] { parse(replace_once(valid, "2 1 1e5", "0 1 1e5")); }, "zone properties");
    rejects([&] { parse(replace_once(valid, "1e5 290", "1e5 0")); }, "zone properties");
    rejects([&] { parse(replace_once(valid, "1e5 290", "0 290")); }, "zone properties");
    rejects([&] { parse(replace_once(valid, "power skin 500", "power skin -1")); }, "invalid heat source");
    rejects([&] { parse(replace_once(valid, "convection 290 9", "convection 290 0")); }, "invalid boundary");
    rejects([&] { parse(replace_once(valid, "convection 290 9", "convection 0 9")); }, "invalid boundary");
    rejects([&] { parse(replace_once(valid, "temperature 293", "temperature 4000")); }, "invalid boundary");
    rejects([&] { parse(replace_once(valid, "flux -8", "flux -1e9")); }, "invalid boundary");
    rejects([&] { parse(replace_once(valid, "phase charge 7", "phase charge 0")); }, "invalid phase duration");
    rejects([&] { parse(replace_once(valid, "phase charge 7", "phase charge 604800000")); }, "invalid phase duration");
    auto p = uniform(512, 512);
    p.step = 1;
    p.phases[0].duration = 5000;
    rejects([&] { validate_plan(p); }, "cell-step budget");
    p.grid.width = std::numeric_limits<double>::infinity();
    rejects([&] { validate_plan(p); }, "invalid grid dimensions");
}

}

int main() {
    return fixture::run([] {
        valid_plan_resolves_geometry_and_calendar();
        declaration_order_and_identity();
        malformed_records_have_diagnostics();
        invalid_geometry_never_reaches_solver();
        invalid_physics_and_time_never_reach_solver();
    });
}
