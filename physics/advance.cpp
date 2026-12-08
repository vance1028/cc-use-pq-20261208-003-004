#include "physics/advance.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace thermal {
namespace {

using Vector = std::vector<double>;

double inner_product(const Vector& left, const Vector& right) {
    long double sum = 0;
    for (std::size_t i = 0; i < left.size(); ++i) {
        sum += static_cast<long double>(left[i]) * right[i];
    }
    return static_cast<double>(sum);
}

double norm(const Vector& values) {
    return std::sqrt(inner_product(values, values));
}

// Increment form avoids subtracting large absolute-temperature terms in the
// convergence check. Each contact contributes equal and opposite power.
class IncrementSystem {
public:
    IncrementSystem(const Mesh& mesh, const Loads& loads, const Vector& old, double dt)
        : mesh_(mesh), anchor_(old.size()), diagonal_(old.size()), rhs_(loads.source_watts) {
        for (std::size_t i = 0; i < old.size(); ++i) {
            anchor_[i] = mesh.capacities[i] / dt;
        }
        for (std::size_t i = 0; i < mesh.walls.size(); ++i) {
            const auto cell = mesh.walls[i].cell;
            const auto& law = loads.wall_laws[i];
            anchor_[cell] += law.conductance;
            rhs_[cell] += law.incoming(old[cell]);
        }
        diagonal_ = anchor_;
        for (const auto& contact : mesh.contacts) {
            const double power = contact.conductance * (old[contact.b] - old[contact.a]);
            diagonal_[contact.a] += contact.conductance;
            diagonal_[contact.b] += contact.conductance;
            rhs_[contact.a] += power;
            rhs_[contact.b] -= power;
        }
    }

    const Vector& rhs() const noexcept { return rhs_; }

    void apply(const Vector& x, Vector& out) const {
        for (std::size_t i = 0; i < x.size(); ++i) {
            out[i] = anchor_[i] * x[i];
        }
        for (const auto& contact : mesh_.contacts) {
            const double term = contact.conductance * (x[contact.a] - x[contact.b]);
            out[contact.a] += term;
            out[contact.b] -= term;
        }
    }

    void precondition(const Vector& r, Vector& z) const {
        for (std::size_t i = 0; i < r.size(); ++i) {
            z[i] = r[i] / diagonal_[i];
        }
    }

private:
    const Mesh& mesh_;
    Vector anchor_;
    Vector diagonal_;
    Vector rhs_;
};

struct Increment {
    Vector values;
    unsigned iterations{};
    double residual{};
};

Increment solve(const IncrementSystem& system) {
    const auto& rhs = system.rhs();
    const auto n = rhs.size();
    Vector x(n), r(rhs), z(n), p(n), ap(n);
    const double initial_norm = norm(r);
    const double tolerance = std::max(1e-13, 1e-12 * initial_norm);
    if (initial_norm <= tolerance) {
        return {std::move(x), 0, initial_norm};
    }
    system.precondition(r, p);
    double rz = inner_product(r, p);
    const auto max_iterations = static_cast<unsigned>(std::min<std::size_t>(4000, 4 * n + 16));
    for (unsigned iteration = 1; iteration <= max_iterations; ++iteration) {
        system.apply(p, ap);
        const double denominator = inner_product(p, ap);
        if (!(denominator > 0 && std::isfinite(denominator) && rz > 0 && std::isfinite(rz))) {
            throw std::runtime_error("linear solve lost positive definiteness");
        }
        const double alpha = rz / denominator;
        for (std::size_t i = 0; i < n; ++i) {
            x[i] += alpha * p[i];
            r[i] -= alpha * ap[i];
        }
        if (norm(r) <= tolerance) {
            system.apply(x, ap);
            for (std::size_t i = 0; i < n; ++i) {
                r[i] = rhs[i] - ap[i];
            }
            const double residual = norm(r);
            if (residual <= tolerance) {
                return {std::move(x), iteration, residual};
            }
            // Restart with the explicitly measured residual if recurrence
            // round-off gave an overly optimistic stopping estimate.
            system.precondition(r, p);
            rz = inner_product(r, p);
            continue;
        }
        system.precondition(r, z);
        const double next_rz = inner_product(r, z);
        const double beta = next_rz / rz;
        for (std::size_t i = 0; i < n; ++i) {
            p[i] = z[i] + beta * p[i];
        }
        rz = next_rz;
    }
    throw std::runtime_error("linear solve exceeded its iteration budget");
}

}

StepResult advance_field_seconds(const Mesh& mesh, const Loads& loads,
                                 const std::vector<double>& previous,
                                 double dt_seconds) {
    if (previous.size() != mesh.capacities.size() || previous.empty() ||
        loads.source_watts.size() != previous.size() ||
        loads.wall_laws.size() != mesh.walls.size() ||
        !std::isfinite(dt_seconds) || dt_seconds <= 0.0) {
        throw std::logic_error("inconsistent field, loads or step");
    }
    IncrementSystem system(mesh, loads, previous, dt_seconds);
    auto increment = solve(system);
    for (std::size_t i = 0; i < previous.size(); ++i) {
        increment.values[i] += previous[i];
        if (!std::isfinite(increment.values[i]) || increment.values[i] <= 0) {
            throw std::runtime_error("computed non-physical temperature at cell " + std::to_string(i));
        }
    }
    return {std::move(increment.values), increment.iterations, increment.residual};
}

StepResult advance_field(const Mesh& mesh, const Loads& loads,
                         const std::vector<double>& previous, Tick duration) {
    if (duration <= 0) {
        throw std::logic_error("inconsistent field, loads or step");
    }
    return advance_field_seconds(mesh, loads, previous, seconds(duration));
}

}
