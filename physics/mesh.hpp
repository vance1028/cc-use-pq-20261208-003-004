#pragma once

#include "plans/plan.hpp"

#include <vector>

namespace thermal {

struct Contact {
    std::size_t a{};
    std::size_t b{};
    double conductance{};
};

struct WallFace {
    std::size_t cell{};
    std::size_t patch{};
    double area{};
    double conduction{};
};

struct Mesh {
    std::vector<double> capacities;
    std::vector<Contact> contacts;
    std::vector<WallFace> walls;
};

Mesh build_mesh(const Plan& plan);
std::vector<double> initial_field(const Plan& plan);

struct WallLaw {
    double conductance{};
    double temperature{};
    double drive{};
    double incoming(double cell_temperature) const noexcept;
};

struct Loads {
    std::vector<double> source_watts;
    std::vector<WallLaw> wall_laws;
};

Loads build_loads(const Plan& plan, const Mesh& mesh, std::size_t phase);

}
