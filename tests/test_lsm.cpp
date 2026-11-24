#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <cmath>

#include "volsurface/pricers/analytic.hpp"
#include "volsurface/pricers/binomial.hpp"
#include "volsurface/pricers/lsm.hpp"

using namespace volsurface;
using namespace volsurface::pricers;
using Catch::Approx;

namespace {
constexpr Strike K{40.0};
constexpr Rate r{0.06};
constexpr Rate q{0.0};

// Fewer paths than the benchmark runs so the suite stays fast; the bounds
// below are in standard errors, so they stay valid at any path count and do
// not depend on which random draws a given standard library produces.
LsmSettings test_settings() {
    LsmSettings s;
    s.num_paths = 40'000;
    s.out_of_sample_paths = 40'000;
    return s;
}
} // namespace

TEST_CASE("Binomial tree: European converges to Black-Scholes", "[binomial]") {
    for (const OptionType type : {OptionType::Call, OptionType::Put}) {
        const double tree = binomial_price(type, ExerciseStyle::European, Spot{40}, K, r, q, Vol{0.3}, Time{1.0}, 4000);
        const double exact = black_scholes_price(type, Spot{40}, K, r, q, Vol{0.3}, Time{1.0});
        CHECK(tree == Approx(exact).epsilon(0).margin(5e-3)); // CRR error is O(1/steps)
    }
}

TEST_CASE("American call on a non-dividend stock equals the European call", "[binomial]") {
    // Early exercise of a call without dividends is never optimal, so the
    // American tree must reproduce the European tree EXACTLY (not just closely).
    const double american = binomial_price(OptionType::Call, ExerciseStyle::American, Spot{40}, K, r, q, Vol{0.3}, Time{1.0}, 2000);
    const double european = binomial_price(OptionType::Call, ExerciseStyle::European, Spot{40}, K, r, q, Vol{0.3}, Time{1.0}, 2000);
    CHECK(american == Approx(european).epsilon(0).margin(1e-12));
}

TEST_CASE("American put exceeds the European put, and the premium grows with r and T", "[binomial]") {
    auto premium = [&](double rate, double maturity) {
        const double a = binomial_price(OptionType::Put, ExerciseStyle::American, Spot{40}, K, Rate{rate}, q, Vol{0.3}, Time{maturity}, 3000);
        const double e = binomial_price(OptionType::Put, ExerciseStyle::European, Spot{40}, K, Rate{rate}, q, Vol{0.3}, Time{maturity}, 3000);
        return a - e;
    };
    CHECK(premium(0.06, 1.0) > 0.0);
    CHECK(premium(0.06, 1.0) > premium(0.02, 1.0)); // higher rate: more value in receiving K early
    CHECK(premium(0.06, 2.0) > premium(0.06, 1.0)); // longer maturity: more time for early exercise to matter
}

TEST_CASE("LSM put is a lower bound on the Bermudan and American prices, and close to them", "[lsm]") {
    // Two benchmarks, both from deterministic trees:
    //   - American: continuously exercisable.
    //   - Bermudan: exercisable only on LSM's own dates (the tree restricted to them).
    // The lower-bound property belongs to the OUT-OF-SAMPLE value: a fixed exercise
    // rule is a feasible strategy, so it cannot beat the optimal one. So LSM must
    // not exceed the Bermudan price (beyond sampling error). It will typically sit
    // a little BELOW it, because a few basis functions give a suboptimal rule; that
    // gap is real, systematic bias, not noise, so it is bounded in price terms
    // rather than in standard errors (which would shrink as paths are added).
    for (const double sigma : {0.2, 0.4}) {
        for (const double maturity : {1.0, 2.0}) {
            for (const double spot : {36.0, 44.0}) {
                INFO("S = " << spot << ", sigma = " << sigma << ", T = " << maturity);
                const LsmSettings cfg = test_settings();
                const auto lsm = lsm_price_american(OptionType::Put, Spot{spot}, K, r, q, Vol{sigma}, Time{maturity}, cfg);

                const double american = binomial_price(OptionType::Put, ExerciseStyle::American, Spot{spot}, K, r, q, Vol{sigma}, Time{maturity}, 5000);
                const int steps = static_cast<int>(cfg.steps_per_year * maturity) * 100;
                const double bermudan = binomial_price(OptionType::Put, ExerciseStyle::American, Spot{spot}, K, r, q, Vol{sigma}, Time{maturity},
                                                        steps, /*exercise_every=*/100);

                CHECK(bermudan <= american + 1e-9); // fewer exercise dates can only lower the value
                CHECK(lsm.out_of_sample_price <= bermudan + 3.0 * lsm.out_of_sample_std_error);
                CHECK(lsm.out_of_sample_price >= bermudan - 0.08); // regression bias stays small (measured: 0.005 - 0.036)
            }
        }
    }
}

TEST_CASE("LSM American call without dividends equals the European call", "[lsm]") {
    const double european = black_scholes_price(OptionType::Call, Spot{40}, K, r, q, Vol{0.3}, Time{1.0});
    const auto lsm = lsm_price_american(OptionType::Call, Spot{40}, K, r, q, Vol{0.3}, Time{1.0}, test_settings());
    CHECK(std::abs(lsm.price - european) < 4.0 * lsm.std_error);
    CHECK(std::abs(lsm.out_of_sample_price - european) < 4.0 * lsm.out_of_sample_std_error);
}

TEST_CASE("LSM American put is at least the European put", "[lsm]") {
    for (const double spot : {36.0, 40.0, 44.0}) {
        const double european = black_scholes_price(OptionType::Put, Spot{spot}, K, r, q, Vol{0.2}, Time{1.0});
        const auto lsm = lsm_price_american(OptionType::Put, Spot{spot}, K, r, q, Vol{0.2}, Time{1.0}, test_settings());
        INFO("S = " << spot);
        CHECK(lsm.out_of_sample_price > european - 3.0 * lsm.out_of_sample_std_error);
    }
}

TEST_CASE("Lower-bound property holds for every basis and degree tried", "[lsm]") {
    const double american = binomial_price(OptionType::Put, ExerciseStyle::American, Spot{40}, K, r, q, Vol{0.4}, Time{1.0}, 5000);
    for (const BasisType basis : {BasisType::WeightedLaguerre, BasisType::Polynomial}) {
        for (const int degree : {2, 3, 4}) {
            LsmSettings cfg = test_settings();
            cfg.basis = basis;
            cfg.basis_degree = degree;
            const auto lsm = lsm_price_american(OptionType::Put, Spot{40}, K, r, q, Vol{0.4}, Time{1.0}, cfg);
            INFO("basis = " << (basis == BasisType::Polynomial ? "polynomial" : "laguerre") << ", degree = " << degree);
            CHECK(lsm.out_of_sample_price <= american + 3.0 * lsm.out_of_sample_std_error);
            CHECK(lsm.out_of_sample_price > american - 0.15); // sanity: even a poor basis is in the right neighbourhood
        }
    }
}
