#pragma once

namespace thermal {

// Integral of the positive temperature excess above a zone limit over one
// time interval, using piecewise-linear interpolation between the two
// endpoint temperatures.
//
// For a cell with endpoint excesses a = T_old - limit and b = T_new - limit,
// the interpolated excess is linear in time, so the clipped integral has an
// exact closed form (trapezoid when both endpoints are over the limit, and a
// triangle whose apex is the crossing when the interval straddles it). The
// result is in K*s for one cell; summing over a zone's cells gives K*cell*s.
//
// This is deliberately separate from the legacy end-of-step exposure count
// (cell_ms_over): that metric counts over-limit step-end samples and multiplies
// by the full step duration, while this quantity weights every instant by
// how far the cell is above its limit.
double dose_cell_integral(double old_temperature_k, double new_temperature_k,
                          double limit_k, double dt_seconds) noexcept;

}  // namespace thermal
