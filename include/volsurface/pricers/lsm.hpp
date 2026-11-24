#pragma once

#include <cstddef>
#include <cstdint>

#include "volsurface/core/types.hpp"

namespace volsurface::pricers {

// Regression basis for estimating the continuation value E[future cash flow | S_t].
enum class BasisType {
    Polynomial,       // 1, x, x^2, ...
    WeightedLaguerre, // e^{-x/2} L_k(x), k = 0, 1, ... (the basis used in Longstaff & Schwartz 2001)
};

struct LsmSettings {
    std::size_t num_paths = 100'000;
    int steps_per_year = 50;      // exercise dates per year (the option is Bermudan on this grid)
    int basis_degree = 2;         // highest basis index: degree d uses d + 1 functions (constant included)
    BasisType basis = BasisType::WeightedLaguerre;
    bool antithetic = true;
    std::uint64_t seed = 12345;
    std::size_t out_of_sample_paths = 100'000; // fresh paths used to re-value the estimated policy
};

struct LsmResult {
    // The classic estimate: the same paths are used to fit the exercise rule
    // and to value it. Because the rule is tuned to those very paths, it
    // peeks at the future a little, which biases the estimate UPWARD.
    double price;
    double std_error;

    // The estimated exercise rule re-applied to INDEPENDENT fresh paths. Any
    // fixed rule is a feasible (possibly suboptimal) strategy, so its true
    // value can never exceed the true American price: this is a genuine
    // lower bound (up to sampling error), which is the property the textbook
    // states for LSM. The gap price - out_of_sample_price measures the
    // in-sample bias.
    double out_of_sample_price;
    double out_of_sample_std_error;
};

// American (here: Bermudan on a fine grid) option price by the Longstaff &
// Schwartz (2001) least-squares Monte Carlo method.
//
// Idea: at each exercise date, holding the option is worth the discounted
// expected future cash flow given the current stock price. That conditional
// expectation is unknown, but it is a function of S_t, so we ESTIMATE it by
// regressing the realised (discounted) future cash flows on basis functions of
// S_t across the simulated paths. Exercise where the immediate payoff exceeds
// the fitted continuation value. Working backwards from maturity gives an
// exercise rule at every date. Only in-the-money paths are used in each
// regression: out-of-the-money paths will not exercise, and including them
// would force the fit to spend accuracy where it is not needed.
LsmResult lsm_price_american(OptionType type, Spot S, Strike K, Rate r, Rate q, Vol sigma, Time T,
                             const LsmSettings& settings = {});

} // namespace volsurface::pricers
