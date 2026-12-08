#pragma once

#include "replay/run.hpp"

#include <cmath>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

namespace fixture {

inline constexpr double room = 300;

inline void check(bool condition, const std::string& label) {
    if (!condition) {
        throw std::runtime_error(label);
    }
}

inline void near(double actual, double expected, double tolerance, const std::string& label) {
    if (!std::isfinite(actual) || std::abs(actual - expected) > tolerance) {
        std::ostringstream message;
        message << label << ": expected " << expected << " +/- " << tolerance << ", got " << actual;
        throw std::runtime_error(message.str());
    }
}

template<typename Operation>
void rejects(Operation operation, const std::string& diagnostic) {
    try {
        operation();
    } catch (const std::exception& error) {
        check(std::string(error.what()).find(diagnostic) != std::string::npos,
              "unexpected diagnostic: " + std::string(error.what()));
        return;
    }
    throw std::runtime_error("expected rejection containing " + diagnostic);
}

template<typename Work>
int run(Work work) {
    try {
        work();
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}

inline thermal::Plan uniform(std::size_t nx, std::size_t ny) {
    using thermal::Side;
    thermal::Plan p;
    p.grid = {nx, ny, 1, 1, 1};
    p.step = 1000;
    p.zones = {{"core", 0, nx, 0, ny, 1, 1, 100, room, 310}};
    p.patches = {{"left", Side::west, 0, ny}, {"right", Side::east, 0, ny},
                 {"floor", Side::south, 0, nx}, {"roof", Side::north, 0, nx}};
    p.phases = {{"hold", 1000, {0}, std::vector<thermal::Boundary>(4)}};
    return p;
}

inline thermal::ReplayState simulate(thermal::Plan& plan) {
    thermal::validate_plan(plan);
    const auto mesh = thermal::build_mesh(plan);
    auto state = thermal::start(plan);
    thermal::replay_until(plan, mesh, state, plan.phases.size());
    return state;
}

inline thermal::Plan parse(const std::string& text) {
    std::istringstream in(text);
    return thermal::read_plan(in);
}

inline std::string replace_once(std::string original, const std::string& from, const std::string& to) {
    const auto index = original.find(from);
    check(index != std::string::npos, "fixture token missing: " + from);
    original.replace(index, from.size(), to);
    return original;
}

}
