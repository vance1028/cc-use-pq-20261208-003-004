#pragma once

#include "replay/run.hpp"

#include <iosfwd>

namespace thermal {

void write_checkpoint(std::ostream& output, const Plan& plan, const ReplayState& state);
ReplayState read_checkpoint(std::istream& input, const Plan& plan, const Mesh& mesh);
ReplayState load_checkpoint(const std::filesystem::path& file, const Plan& plan, const Mesh& mesh);

}
