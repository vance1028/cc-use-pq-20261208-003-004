#include "audit/dose.hpp"

#include <algorithm>
#include <cmath>

namespace thermal {

double dose_cell_integral(double old_temperature_k, double new_temperature_k,
                          double limit_k, double dt_seconds) noexcept {
    if (!(dt_seconds > 0.0) || !std::isfinite(dt_seconds)) {
        return 0.0;
    }
    const double a = old_temperature_k - limit_k;
    const double b = new_temperature_k - limit_k;
    if (a <= 0.0) {
        if (b <= 0.0) {
            return 0.0;
        }
        // Rising crossing: the positive part is a triangle of height b whose
        // base occupies the fraction b / (b - a) of the interval.
        const double fraction = b / (b - a);
        return 0.5 * b * fraction * dt_seconds;
    }
    if (b <= 0.0) {
        // Falling crossing: triangle of height a over fraction a / (a - b).
        const double fraction = a / (a - b);
        return 0.5 * a * fraction * dt_seconds;
    }
    // Both endpoints above the limit: trapezoid of the positive excess.
    return 0.5 * (a + b) * dt_seconds;
}

}  // namespace thermal
