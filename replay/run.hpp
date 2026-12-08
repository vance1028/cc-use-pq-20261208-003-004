#pragma once

#include "audit/ledger.hpp"

namespace thermal {

struct ReplayState {
    std::size_t next_phase{};
    std::vector<double> field;
    std::vector<PhaseSummary> history;
};

ReplayState start(const Plan& plan);
void replay_until(const Plan& plan, const Mesh& mesh, ReplayState& state, std::size_t stop_after);
std::size_t find_stop(const Plan& plan, const std::string& phase);

}
