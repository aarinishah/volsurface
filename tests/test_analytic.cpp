#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <stdexcept>

#include "volsurface/pricers/analytic.hpp"

using namespace volsurface;
using namespace volsurface::pricers;
using Catch::Approx;

namespace {
// Shared reference parameters: S = K = 100, r = 5%, q = 0, sigma = 20%, T = 1y.
// d1 = 0.35, d2 = 0.15 (hand-derivable, see docs/technical_note).
constexpr Spot S{100.0};
constexpr Strike K{100.0};
constexpr Rate r{0.05};
constexpr Rate q{0.0};
constexpr Vol sigma{0.20};
constexpr Time T{1.0};
} // namespace

TEST_CASE("Black-Scholes matches known closed-form reference values", "[analytic]") {
    CHECK(black_scholes_price(OptionType::Call, S, K, r, q, sigma, T) == Approx(10.450584).epsilon(0).margin(1e-6));
    CHECK(black_scholes_price(OptionType::Put, S, K, r, q, sigma, T) == Approx(5.573526).epsilon(0).margin(1e-6));

    const auto call_greeks = black_scholes_greeks(OptionType::Call, S, K, r, q, sigma, T);
    CHECK(call_greeks.delta == Approx(0.636831).epsilon(0).margin(1e-6));
    CHECK(call_greeks.gamma == Approx(0.018762).epsilon(0).margin(1e-6));
    CHECK(call_greeks.vega == Approx(37.524035).epsilon(0).margin(1e-6));
    CHECK(call_greeks.rho == Approx(53.232482).epsilon(0).margin(1e-5));
}

TEST_CASE("Put-call parity holds to 1e-10", "[analytic]") {
    const double call = black_scholes_price(OptionType::Call, S, K, r, q, sigma, T);
    const double put = black_scholes_price(OptionType::Put, S, K, r, q, sigma, T);
    const double forward = S.value() - K.value() * std::exp(-r.value() * T.value());
    CHECK((call - put) == Approx(forward).epsilon(0).margin(1e-10));
}

TEST_CASE("Deep in/out of the money limits", "[analytic]") {
    const Strike deep_itm_call_strike{1.0};
    const double deep_itm_call = black_scholes_price(OptionType::Call, S, deep_itm_call_strike, r, q, sigma, T);
    const double expected_itm = S.value() - deep_itm_call_strike.value() * std::exp(-r.value() * T.value());
    CHECK(deep_itm_call == Approx(expected_itm).epsilon(0).margin(1e-6));

    const Strike deep_otm_call_strike{100000.0};
    const double deep_otm_call = black_scholes_price(OptionType::Call, S, deep_otm_call_strike, r, q, sigma, T);
    CHECK(deep_otm_call == Approx(0.0).margin(1e-6));
}

TEST_CASE("Gamma and Vega are positive; call Delta is bounded", "[analytic]") {
    for (const double strike : {60.0, 80.0, 100.0, 120.0, 140.0}) {
        const auto g = black_scholes_greeks(OptionType::Call, S, Strike{strike}, r, q, sigma, T);
        CHECK(g.gamma > 0.0);
        CHECK(g.vega > 0.0);
        CHECK(g.delta >= 0.0);
        CHECK(g.delta <= 1.0);
    }
}

TEST_CASE("Central-difference dC/dsigma agrees with analytic Vega", "[analytic]") {
    constexpr double h = 1e-4;
    const double up = black_scholes_price(OptionType::Call, S, K, r, q, Vol{sigma.value() + h}, T);
    const double down = black_scholes_price(OptionType::Call, S, K, r, q, Vol{sigma.value() - h}, T);
    const double fd_vega = (up - down) / (2.0 * h);

    const auto analytic = black_scholes_greeks(OptionType::Call, S, K, r, q, sigma, T);
    CHECK(fd_vega == Approx(analytic.vega).epsilon(0).margin(1e-4));
}

TEST_CASE("Implied vol round-trip recovers the input volatility", "[analytic]") {
    // Price at a known sigma, then invert: Brent's method should recover
    // that same sigma to tight tolerance (§4.1's round-trip invariant).
    const double price = black_scholes_price(OptionType::Call, S, K, r, q, sigma, T);
    const double recovered = implied_vol(OptionType::Call, S, K, r, q, T, price);
    CHECK(recovered == Approx(sigma.value()).epsilon(0).margin(1e-8));

    // Should hold away from the ATM case too.
    const Strike otm_strike{130.0};
    const double otm_price = black_scholes_price(OptionType::Put, S, otm_strike, r, q, sigma, T);
    const double otm_recovered = implied_vol(OptionType::Put, S, otm_strike, r, q, T, otm_price);
    CHECK(otm_recovered == Approx(sigma.value()).epsilon(0).margin(1e-8));
}

TEST_CASE("Implied vol throws on a price outside no-arbitrage bounds", "[analytic]") {
    // A call price below intrinsic value (here, below S - K*disc at K=50)
    // isn't achievable at any volatility -- that's a bad quote, not
    // something the root finder should silently paper over.
    CHECK_THROWS_AS(implied_vol(OptionType::Call, S, Strike{50.0}, r, q, T, 1.0), std::domain_error);
}
