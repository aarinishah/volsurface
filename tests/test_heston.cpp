#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <numbers>

#include "volsurface/math/complex_integration.hpp"
#include "volsurface/models/black_scholes.hpp"
#include "volsurface/models/heston.hpp"
#include "volsurface/pricers/analytic.hpp"
#include "volsurface/pricers/carr_madan.hpp"
#include "volsurface/pricers/gil_pelaez.hpp"
#include "volsurface/pricers/monte_carlo.hpp"

using namespace volsurface;
using namespace volsurface::models;
using namespace volsurface::pricers;
using Catch::Approx;

namespace {
constexpr Spot S{100.0};
constexpr Rate r{0.05};
constexpr Rate q{0.0};
} // namespace

TEST_CASE("Fourier pricers reproduce Black-Scholes from its characteristic function", "[fourier]") {
    // Black-Scholes has a known closed-form answer AND a known characteristic
    // function, so feeding the latter to the Fourier machinery must give back
    // the former. This validates the pricers themselves, independent of Heston.
    const Vol sigma{0.20};
    const Time T{1.0};
    const auto phi = black_scholes_characteristic_fn(S, r, q, sigma, T);

    for (const double strike : {70.0, 90.0, 100.0, 110.0, 130.0}) {
        const double exact = black_scholes_price(OptionType::Call, S, Strike{strike}, r, q, sigma, T);
        INFO("K = " << strike);
        CHECK(gil_pelaez_call_price(phi, S, Strike{strike}, r, q, T) == Approx(exact).epsilon(0).margin(1e-8));
        CHECK(carr_madan_call_price(phi, Strike{strike}, r, T) == Approx(exact).epsilon(0).margin(1e-6));
    }
}

TEST_CASE("Heston converges to Black-Scholes as vol-of-vol goes to zero", "[heston]") {
    // With xi -> 0 and v0 = theta = sigma^2, variance is deterministic and
    // constant, so Heston must collapse to Black-Scholes with sigma = 0.2.
    const Time T{1.0};
    const Strike K{100.0};
    const double bs = black_scholes_price(OptionType::Call, S, K, r, q, Vol{0.20}, T);

    double previous_error = 1e9;
    for (const double xi : {0.1, 1e-2, 1e-3, 1e-4}) {
        const HestonParams p{0.04, 2.0, 0.04, xi, -0.7};
        const auto phi = heston_characteristic_fn(p, S, r, q, T);
        const double error = std::abs(gil_pelaez_call_price(phi, S, K, r, q, T) - bs);
        INFO("xi = " << xi << ", |Heston - BS| = " << error);

        // The error is first-order in xi (the leading effect is the
        // correlation-driven skew, proportional to rho * xi), so it must
        // shrink every time xi shrinks.
        CHECK(error < previous_error);
        previous_error = error;
    }
    CHECK(previous_error < 1e-4); // spec tolerance at xi = 1e-4
}

TEST_CASE("Gil-Pelaez and Carr-Madan agree on Heston prices", "[heston]") {
    // Two independent Fourier inversions of the same characteristic function.
    // Agreement rules out integration/FFT mistakes (it cannot, by itself,
    // rule out a mistake in the characteristic function: both share it. That
    // is what the Monte Carlo cross-validation is for.)
    const HestonParams p{0.04, 2.0, 0.04, 0.3, -0.7};
    for (const double maturity : {0.25, 0.5, 1.0, 2.0, 5.0}) {
        const Time T{maturity};
        const auto phi = heston_characteristic_fn(p, S, r, q, T);
        for (const double strike : {70.0, 90.0, 100.0, 110.0, 130.0}) {
            INFO("T = " << maturity << ", K = " << strike);
            CHECK(gil_pelaez_call_price(phi, S, Strike{strike}, r, q, T) ==
                  Approx(carr_madan_call_price(phi, Strike{strike}, r, T)).epsilon(0).margin(1e-5));
        }
    }
}

TEST_CASE("Heston call prices respect no-arbitrage bounds and monotonicity in strike", "[heston]") {
    const HestonParams p{0.04, 1.5, 0.05, 0.5, -0.6};
    const Time T{1.0};
    const auto phi = heston_characteristic_fn(p, S, r, q, T);

    double previous_price = 1e9;
    for (const double strike : {60.0, 80.0, 100.0, 120.0, 140.0}) {
        const double price = gil_pelaez_call_price(phi, S, Strike{strike}, r, q, T);
        const double intrinsic = std::max(S.value() - strike * std::exp(-r.value() * T.value()), 0.0);
        INFO("K = " << strike);
        CHECK(price >= intrinsic - 1e-8);
        CHECK(price <= S.value());
        CHECK(price < previous_price); // a call gets cheaper as the strike rises
        previous_price = price;
    }
}

TEST_CASE("Original Heston formulation breaks at long maturities; Little Trap does not", "[heston][branch-cut]") {
    // Parameters chosen (by scanning) where the failure is large. Feller is
    // violated (2*kappa*theta = 0.12 < xi^2 = 1), as is typical of equity fits.
    const HestonParams p{0.04, 1.5, 0.04, 1.0, -0.9};
    constexpr double log_K = 4.605170185988092; // ln(100)

    // P2 = Q(S_T > K) = 1/2 + (1/pi) * Int Re[...] du, from real-u evaluations
    // only. Returns the probability and the largest jump of the integrand
    // between neighbouring grid points (a discontinuity detector).
    auto p2_and_max_jump = [&](HestonFormulation form, double maturity) {
        const auto phi = heston_characteristic_fn(p, S, Rate{0.0}, q, Time{maturity}, form);
        auto f = [&](double u) { return gil_pelaez_p2_integrand(phi, log_K, u); };
        const double prob = 0.5 + math::integrate_composite(f, 0.0, 100.0, 100) / std::numbers::pi;
        double max_jump = 0.0, previous = f(0.025);
        for (int i = 2; i <= 4000; ++i) {
            const double value = f(i * 0.025);
            max_jump = std::max(max_jump, std::abs(value - previous));
            previous = value;
        }
        return std::pair{prob, max_jump};
    };

    SECTION("short maturity: the two formulations are the same function") {
        const auto [orig_p, orig_jump] = p2_and_max_jump(HestonFormulation::Original, 0.5);
        const auto [trap_p, trap_jump] = p2_and_max_jump(HestonFormulation::LittleTrap, 0.5);
        CHECK(orig_p == Approx(trap_p).epsilon(0).margin(1e-9));
        CHECK(orig_jump == Approx(trap_jump).epsilon(1e-6));
    }

    SECTION("long maturity: Original gives a wrong probability with a visible jump in the integrand") {
        const auto [orig_p, orig_jump] = p2_and_max_jump(HestonFormulation::Original, 5.0);
        const auto [trap_p, trap_jump] = p2_and_max_jump(HestonFormulation::LittleTrap, 5.0);

        CHECK(trap_jump < 0.01);                   // smooth integrand
        CHECK(orig_jump > 0.1);                    // discontinuous integrand
        CHECK(std::abs(orig_p - trap_p) > 0.1);    // and a materially wrong probability
        CHECK(trap_p > 0.0);
        CHECK(trap_p < 1.0);                       // the stable form returns a valid probability
    }
}

TEST_CASE("Heston Monte Carlo agrees with the Fourier price (independent cross-validation)", "[heston][monte_carlo]") {
    // The Monte Carlo engine simulates the SDE directly and never touches the
    // characteristic function, so agreement with Carr-Madan checks the Heston
    // formula itself, which the Fourier-vs-Fourier test above cannot. The
    // bound is in standard errors, not a fixed number, so it does not depend
    // on which random draws a given compiler's standard library produces.
    const HestonParams p{0.04, 2.0, 0.04, 0.3, -0.7}; // Feller satisfied
    const Time T{1.0};
    const auto phi = heston_characteristic_fn(p, S, r, q, T);

    for (const double strike : {90.0, 100.0, 110.0}) {
        const double fourier = carr_madan_call_price(phi, Strike{strike}, r, T);
        const auto mc = monte_carlo_price_heston(OptionType::Call, p, S, Strike{strike}, r, q, T,
                                                  /*num_paths=*/60'000, /*num_steps=*/100, /*seed=*/2024,
                                                  {/*antithetic=*/true, /*control_variate=*/true});
        INFO("K = " << strike << ", Fourier = " << fourier << ", MC = " << mc.price << " +/- " << mc.std_error);
        CHECK(std::abs(mc.price - fourier) < 4.0 * mc.std_error);
    }
}

TEST_CASE("Heston Monte Carlo satisfies put-call parity", "[heston][monte_carlo]") {
    // Call and put are simulated with DIFFERENT seeds, so this is a real
    // statistical check (with a shared seed the identity would hold path by
    // path and prove nothing). It holds for the discrete scheme because each
    // Euler step multiplies S by a factor whose conditional mean is exactly
    // e^{(r-q)dt}.
    const HestonParams p{0.04, 2.0, 0.04, 0.3, -0.7};
    const Time T{1.0};
    const Strike K{100.0};
    const auto call = monte_carlo_price_heston(OptionType::Call, p, S, K, r, q, T, 60'000, 100, 11, {true, false});
    const auto put = monte_carlo_price_heston(OptionType::Put, p, S, K, r, q, T, 60'000, 100, 12, {true, false});

    const double forward_value = S.value() * std::exp(-q.value() * T.value()) - K.value() * std::exp(-r.value() * T.value());
    const double combined_se = std::sqrt(call.std_error * call.std_error + put.std_error * put.std_error);
    CHECK(std::abs((call.price - put.price) - forward_value) < 4.0 * combined_se);
}

TEST_CASE("Euler discretisation bias shrinks as time steps increase", "[heston][monte_carlo]") {
    // Feller-violating parameters make the bias large enough to see clearly.
    // Full-truncation Euler has weak order 1: halving dt should roughly halve
    // the bias, so going from 5 to 40 steps (8x) should cut it by far more than 4x.
    const HestonParams p{0.04, 1.0, 0.04, 0.8, -0.7};
    const Time T{1.0};
    const Strike K{100.0};
    const double fourier = carr_madan_call_price(heston_characteristic_fn(p, S, r, q, T), K, r, T);

    auto error_at = [&](int steps) {
        const auto mc = monte_carlo_price_heston(OptionType::Call, p, S, K, r, q, T, 100'000, steps, 99, {true, true});
        return std::pair{mc.price - fourier, mc.std_error};
    };
    const auto [bias5, se5] = error_at(5);
    const auto [bias40, se40] = error_at(40);
    const auto [bias160, se160] = error_at(160);

    CHECK_FALSE(p.satisfies_feller());
    CHECK(bias5 > 20.0 * se5);              // coarse grid: a large, unmistakable positive bias
    CHECK(std::abs(bias40) < bias5 / 4.0);  // 8x more steps, far less bias
    CHECK(std::abs(bias160) < std::abs(bias40) + 4.0 * se160); // and it does not get worse
}
