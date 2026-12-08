#pragma once

#include "replay/run.hpp"

namespace thermal {

void write_summary(std::ostream& out, const Plan& plan, const ReplayState& state);
void write_wall_report(std::ostream& out, const Plan& plan, const ReplayState& state);
void write_field(std::ostream& out, const Plan& plan, const ReplayState& state);
void publish_bundle(const std::filesystem::path& destination, const Plan& plan, const ReplayState& state);

}
