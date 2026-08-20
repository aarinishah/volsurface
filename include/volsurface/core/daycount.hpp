#pragma once

#include <chrono>

namespace volsurface {

using Date = std::chrono::sys_days;

// ACT/365F: actual calendar days divided by a fixed 365-day year.
constexpr double year_fraction_act365(Date from, Date to) noexcept {
    return static_cast<double>((to - from).count()) / 365.0;
}

} // namespace volsurface
