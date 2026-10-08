#pragma once

#include <cmath>
#include <numbers>

namespace volsurface::math {

// Standard normal density, phi(x).
inline double norm_pdf(double x) noexcept {
    constexpr double inv_sqrt_2pi = 0.398942280401432677939946059934;
    return inv_sqrt_2pi * std::exp(-0.5 * x * x);
}

// Standard normal CDF, N(x), via erfc for accuracy in the tails.
inline double norm_cdf(double x) noexcept {
    return 0.5 * std::erfc(-x / std::numbers::sqrt2);
}

} // namespace volsurface::math
