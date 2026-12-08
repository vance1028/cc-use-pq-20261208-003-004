#pragma once

#include "physics/mesh.hpp"

namespace thermal {

struct StepResult {
    std::vector<double> temperatures;
    unsigned iterations{};
    double residual_watts{};
};

StepResult advance_field(const Mesh& mesh, const Loads& loads,
                         const std::vector<double>& previous, Tick duration);

// Same backward-Euler advance with an explicit duration in seconds. Used by
// the time-refinement dose study, whose subdivided macro steps can be shorter
// than one plan millisecond.
StepResult advance_field_seconds(const Mesh& mesh, const Loads& loads,
                                 const std::vector<double>& previous,
                                 double dt_seconds);

}
