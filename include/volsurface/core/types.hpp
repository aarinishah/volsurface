#pragma once

#include <compare>

namespace volsurface {

enum class OptionType { Call, Put };

// Strong typedef: wraps a double in a distinct type per Tag so that, e.g., a
// Strike can't be passed where a Spot is expected — the compiler catches
// argument-order mistakes that plain `double` parameters would let through.
template <typename Tag>
class Quantity {
public:
    constexpr Quantity() noexcept = default;
    constexpr explicit Quantity(double value) noexcept : value_(value) {}

    constexpr double value() const noexcept { return value_; }
    constexpr explicit operator double() const noexcept { return value_; }

    friend constexpr bool operator==(Quantity, Quantity) noexcept = default;
    friend constexpr auto operator<=>(Quantity, Quantity) noexcept = default;

private:
    double value_ = 0.0;
};

namespace detail {
struct SpotTag {};
struct StrikeTag {};
struct VolTag {};
struct RateTag {};
struct TimeTag {};
} // namespace detail

using Spot   = Quantity<detail::SpotTag>;
using Strike = Quantity<detail::StrikeTag>;
using Vol    = Quantity<detail::VolTag>;
using Rate   = Quantity<detail::RateTag>;
using Time   = Quantity<detail::TimeTag>;

} // namespace volsurface
