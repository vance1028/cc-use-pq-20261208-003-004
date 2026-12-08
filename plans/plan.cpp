#include "plans/plan.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>

namespace thermal {
namespace {

constexpr auto unassigned = std::numeric_limits<std::size_t>::max();
constexpr Tick max_time = 7 * 24 * 60 * 60 * 1000LL;
constexpr std::uint64_t max_work = 1000000000;

bool within(double value, double low, double high) {
    return std::isfinite(value) && value >= low && value <= high;
}

template<typename Records>
void unique_names(const Records& records, const char* kind) {
    std::set<std::string> names;
    for (const auto& record : records) {
        if (record.name.empty() || !names.insert(record.name).second) {
            throw std::runtime_error(std::string("missing or duplicate ") + kind + " name: " + record.name);
        }
    }
}

void assign_zones(Plan& plan) {
    const auto& grid = plan.grid;
    auto& cells = plan.cell_zones;
    cells.assign(grid.size(), unassigned);
    for (std::size_t id = 0; id < plan.zones.size(); ++id) {
        const auto& z = plan.zones[id];
        if (z.x0 >= z.x1 || z.x1 > grid.nx || z.y0 >= z.y1 || z.y1 > grid.ny) {
            throw std::runtime_error("empty or out-of-grid zone: " + z.name);
        }
        if (!within(z.kx, 0.001, 10000) || !within(z.ky, 0.001, 10000)
            || !within(z.capacity, 1, 1e9) || !within(z.initial, 1, 3000)
            || !within(z.limit, 1, 3000)) {
            throw std::runtime_error("zone properties outside supported range: " + z.name);
        }
        for (auto y = z.y0; y < z.y1; ++y) {
            for (auto x = z.x0; x < z.x1; ++x) {
                auto& owner = cells[grid.index(x, y)];
                if (owner != unassigned) {
                    throw std::runtime_error("overlapping zone: " + z.name);
                }
                owner = id;
            }
        }
    }
    if (std::find(cells.begin(), cells.end(), unassigned) != cells.end()) {
        throw std::runtime_error("zones do not cover the grid");
    }
}

void check_patches(const Plan& plan) {
    std::array<std::vector<bool>, 4> coverage;
    for (auto side : sides) {
        coverage[static_cast<std::size_t>(side)].resize(plan.grid.length(side));
    }
    for (const auto& patch : plan.patches) {
        auto& covered = coverage.at(static_cast<std::size_t>(patch.side));
        if (patch.begin >= patch.end || patch.end > covered.size()) {
            throw std::runtime_error("empty or out-of-grid patch: " + patch.name);
        }
        for (auto i = patch.begin; i < patch.end; ++i) {
            if (covered[i]) {
                throw std::runtime_error("overlapping boundary patch: " + patch.name);
            }
            covered[i] = true;
        }
    }
    for (auto side : sides) {
        const auto& covered = coverage[static_cast<std::size_t>(side)];
        if (std::find(covered.begin(), covered.end(), false) != covered.end()) {
            throw std::runtime_error(std::string("uncovered boundary: ") + side_name(side));
        }
    }
}

bool valid_boundary(const Boundary& bc) {
    switch (bc.kind) {
    case BoundaryKind::insulated:
        return bc.value == 0 && bc.coefficient == 0;
    case BoundaryKind::temperature:
        return within(bc.value, 1, 3000) && bc.coefficient == 0;
    case BoundaryKind::flux:
        return within(bc.value, -1e7, 1e7) && bc.coefficient == 0;
    case BoundaryKind::convection:
        return within(bc.value, 1, 3000) && within(bc.coefficient, 0.001, 1e6);
    }
    return false;
}

void compile_calendar(Plan& plan) {
    plan.phase_ends.clear();
    Tick end = 0;
    std::uint64_t steps = 0;
    for (const auto& phase : plan.phases) {
        if (phase.duration <= 0 || phase.duration > max_time - end) {
            throw std::runtime_error("invalid phase duration: " + phase.name);
        }
        if (phase.sources.size() != plan.zones.size() || phase.boundaries.size() != plan.patches.size()) {
            throw std::runtime_error("phase does not describe every zone and patch: " + phase.name);
        }
        for (auto source : phase.sources) {
            if (!within(source, 0, 1e9)) {
                throw std::runtime_error("invalid heat source in phase: " + phase.name);
            }
        }
        for (const auto& boundary : phase.boundaries) {
            if (!valid_boundary(boundary)) {
                throw std::runtime_error("invalid boundary value in phase: " + phase.name);
            }
        }
        end += phase.duration;
        steps += (phase.duration + plan.step - 1) / plan.step;
        if (steps > max_work / plan.grid.size()) {
            throw std::runtime_error("planned cell-step budget exceeded");
        }
        plan.phase_ends.push_back(end);
    }
}

}

std::size_t Grid::length(Side side) const noexcept {
    return (side == Side::west || side == Side::east) ? ny : nx;
}

double seconds(Tick duration) noexcept {
    return static_cast<double>(duration) / 1000.0;
}

const char* side_name(Side side) noexcept {
    switch (side) {
    case Side::west: return "west";
    case Side::east: return "east";
    case Side::south: return "south";
    case Side::north: return "north";
    }
    return "unknown";
}

const char* boundary_name(BoundaryKind kind) noexcept {
    switch (kind) {
    case BoundaryKind::insulated: return "insulated";
    case BoundaryKind::temperature: return "temperature";
    case BoundaryKind::flux: return "flux";
    case BoundaryKind::convection: return "convection";
    }
    return "unknown";
}

std::uint64_t checksum(const std::string& bytes) noexcept {
    std::uint64_t hash = 14695981039346656037ULL;
    for (unsigned char c : bytes) {
        hash ^= c;
        hash *= 1099511628211ULL;
    }
    return hash;
}

std::size_t Plan::phase_at(Tick clock) const {
    if (clock < 0 || clock >= duration()) {
        throw std::out_of_range("time outside run calendar");
    }
    return static_cast<std::size_t>(std::upper_bound(phase_ends.begin(), phase_ends.end(), clock)
                                    - phase_ends.begin());
}

void validate_plan(Plan& plan) {
    const auto& g = plan.grid;
    if (g.nx == 0 || g.ny == 0 || g.nx > max_cells / g.ny
        || !within(g.width, 0.001, 100) || !within(g.height, 0.001, 100)
        || !within(g.depth, 0.0001, 10)) {
        throw std::runtime_error("invalid grid dimensions");
    }
    if (plan.step < 1 || plan.step > max_time) {
        throw std::runtime_error("step must be positive and within run horizon limit");
    }
    if (plan.zones.empty() || plan.patches.empty() || plan.phases.empty()
        || plan.zones.size() > 256 || plan.patches.size() > 256 || plan.phases.size() > 256) {
        throw std::runtime_error("expected 1 to 256 zones, patches and phases");
    }
    unique_names(plan.zones, "zone");
    unique_names(plan.patches, "patch");
    unique_names(plan.phases, "phase");
    assign_zones(plan);
    check_patches(plan);
    compile_calendar(plan);
}

}
