#include "physics/mesh.hpp"

#include <stdexcept>

namespace thermal {
namespace {

bool normal_x(Side side) {
    return side == Side::west || side == Side::east;
}

double face_conductance(double half_width, double area, double left, double right) {
    return area / (half_width / left + half_width / right);
}

std::size_t wall_cell(const Grid& grid, Side side, std::size_t offset) {
    switch (side) {
    case Side::west: return grid.index(0, offset);
    case Side::east: return grid.index(grid.nx - 1, offset);
    case Side::south: return grid.index(offset, 0);
    case Side::north: return grid.index(offset, grid.ny - 1);
    }
    throw std::logic_error("invalid wall side");
}

void add_contact(const Plan& plan, Mesh& mesh, std::size_t a, std::size_t b, bool x_axis) {
    const auto& left = plan.zones[plan.cell_zones[a]];
    const auto& right = plan.zones[plan.cell_zones[b]];
    const auto& g = plan.grid;
    double conductance;
    if (x_axis) {
        conductance = face_conductance(g.dx() / 2, g.dy() * g.depth, left.kx, right.kx);
    } else {
        conductance = face_conductance(g.dy() / 2, g.dx() * g.depth, left.ky, right.ky);
    }
    mesh.contacts.push_back({a, b, conductance});
}

WallLaw wall_law(const WallFace& face, const Boundary& bc) {
    switch (bc.kind) {
    case BoundaryKind::insulated:
        return {};
    case BoundaryKind::flux:
        return {0, 0, face.area * bc.value};
    case BoundaryKind::temperature:
        return {face.conduction, bc.value, 0};
    case BoundaryKind::convection: {
        const double film = face.area * bc.coefficient;
        const double g = 1.0 / (1.0 / face.conduction + 1.0 / film);
        return {g, bc.value, 0};
    }
    }
    throw std::logic_error("invalid wall condition");
}

}

Mesh build_mesh(const Plan& plan) {
    const auto& g = plan.grid;
    Mesh mesh;
    mesh.capacities.resize(g.size());
    mesh.contacts.reserve(g.ny * (g.nx - 1) + g.nx * (g.ny - 1));
    mesh.walls.reserve(2 * (g.nx + g.ny));
    for (std::size_t j = 0; j < g.ny; ++j) {
        for (std::size_t i = 0; i < g.nx; ++i) {
            const auto a = g.index(i, j);
            mesh.capacities[a] = g.volume() * plan.zones[plan.cell_zones[a]].capacity;
            if (i + 1 < g.nx) {
                add_contact(plan, mesh, a, a + 1, true);
            }
            if (j + 1 < g.ny) {
                add_contact(plan, mesh, a, a + g.nx, false);
            }
        }
    }
    for (std::size_t id = 0; id < plan.patches.size(); ++id) {
        const auto& patch = plan.patches[id];
        const auto x = normal_x(patch.side);
        const auto area = (x ? g.dy() : g.dx()) * g.depth;
        const auto distance = (x ? g.dx() : g.dy()) / 2;
        for (auto i = patch.begin; i < patch.end; ++i) {
            const auto cell = wall_cell(g, patch.side, i);
            const auto& z = plan.zones[plan.cell_zones[cell]];
            const auto k = x ? z.kx : z.ky;
            mesh.walls.push_back({cell, id, area, area * k / distance});
        }
    }
    return mesh;
}

std::vector<double> initial_field(const Plan& plan) {
    std::vector<double> field;
    field.reserve(plan.grid.size());
    for (auto zone : plan.cell_zones) {
        field.push_back(plan.zones[zone].initial);
    }
    return field;
}

double WallLaw::incoming(double cell_temperature) const noexcept {
    return drive + conductance * (temperature - cell_temperature);
}

Loads build_loads(const Plan& plan, const Mesh& mesh, std::size_t phase) {
    const auto& duty = plan.phases.at(phase);
    Loads loads;
    loads.source_watts.reserve(plan.grid.size());
    loads.wall_laws.reserve(mesh.walls.size());
    for (auto zone : plan.cell_zones) {
        loads.source_watts.push_back(duty.sources[zone] * plan.grid.volume());
    }
    for (const auto& face : mesh.walls) {
        loads.wall_laws.push_back(wall_law(face, duty.boundaries[face.patch]));
    }
    return loads;
}

}
