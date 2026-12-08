#pragma once

#include "replay/dose_study.hpp"

namespace thermal {

void write_summary(std::ostream& out, const Plan& plan, const ReplayState& state);
void write_wall_report(std::ostream& out, const Plan& plan, const ReplayState& state);
void write_field(std::ostream& out, const Plan& plan, const ReplayState& state);

// Per phase/zone integrated dose plus its budget confirmation verdict. When
// `study` is null the rows are emitted as not checked (the dose itself is
// still the committed ledger value).
void write_dose_report(std::ostream& out, const Plan& plan, const ReplayState& state,
                       const DoseStudy* study);
// Full refinement ladder behind the verdicts.
void write_dose_ladder(std::ostream& out, const Plan& plan, const ReplayState& state,
                       const DoseStudy* study);

void publish_bundle(const std::filesystem::path& destination, const Plan& plan,
                    const ReplayState& state, const DoseStudy* dose_study = nullptr);

}  // namespace thermal
