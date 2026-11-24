#pragma once

#include <cstddef>
#include <cstdint>

#include "volsurface/core/types.hpp"
#include "volsurface/models/heston.hpp"

namespace volsurface::pricers {

struct MonteCarloResult {
    double price;
    double std_error; // standard error of `price` -- sqrt(sample variance / effective sample count)
};

struct VarianceReduction {
    bool antithetic = false;
    // Control variate = the discounted terminal stock price e^{-rT} S_T.
    // Its true risk-neutral mean, S e^{-qT}, is known in closed form (it's
    // just the discounted forward price) -- so any gap between our *sample*
    // mean of that quantity and its true mean is pure Monte Carlo noise we
    // can measure and subtract from the option-price estimate. This is the
    // textbook control variate for GBM option pricing (Glasserman, "Monte
    // Carlo Methods in Financial Engineering", ch. 4.1) -- NOT "use the
    // already-known Black-Scholes price as its own control", which would be
    // circular here since that's the very quantity we're validating against.
    bool control_variate = false;
};

// Prices a European option by simulating the same GBM dynamics that
// black_scholes_price prices in closed form -- useful mainly as a
// validation harness (Monte Carlo should converge to the analytic price)
// and as a place to demonstrate variance-reduction technique before this
// engine is reused for Heston, where no closed form exists.
//
// num_paths counts total simulated draws. With antithetic=true, draws are
// consumed in (z, -z) pairs, so the number of *independent* samples going
// into the price estimate is num_paths / 2.
MonteCarloResult monte_carlo_price_european(
    OptionType type, Spot S, Strike K, Rate r, Rate q, Vol sigma, Time T,
    std::size_t num_paths, std::uint64_t seed, VarianceReduction reduction = {});

// Prices a European option under Heston by full-truncation Euler
// discretisation of (ln S, v) with num_steps time steps per path. Unlike the
// GBM engine this is NOT exact for any finite num_steps: the scheme has a
// discretisation bias (weak order 1, i.e. shrinking like 1/num_steps) on top of
// the usual 1/sqrt(N) sampling error. It is the independent check on the
// Fourier prices: it never touches the characteristic function.
MonteCarloResult monte_carlo_price_heston(
    OptionType type, const models::HestonParams& params, Spot S, Strike K, Rate r, Rate q, Time T,
    std::size_t num_paths, int num_steps, std::uint64_t seed, VarianceReduction reduction = {});

} // namespace volsurface::pricers
