#pragma once

#include "volsurface/core/types.hpp"

namespace volsurface::pricers {

struct Greeks {
    double delta;
    double gamma;
    double vega;  // per 1.00 change in volatility (not per 1 vol point)
    double theta; // per 1.00 year (not per calendar day)
    double rho;   // per 1.00 change in the risk-free rate
};

// Black-Scholes-Merton closed-form price under continuous dividend yield q.
double black_scholes_price(OptionType type, Spot S, Strike K, Rate r, Rate q, Vol sigma, Time T);

Greeks black_scholes_greeks(OptionType type, Spot S, Strike K, Rate r, Rate q, Vol sigma, Time T);

// Inverts the Black-Scholes formula for sigma given an observed market
// price: finds the volatility that makes black_scholes_price(...) equal
// market_price. Well-posed because price is strictly increasing in sigma
// (Vega > 0), so at most one root exists. Brackets the search in
// [1e-6, 5.0] (i.e. 0% to 500% annualized vol) and throws std::domain_error
// if market_price falls outside what's achievable in that range (e.g. below
// intrinsic value, or above the deep-ITM ceiling) -- that's an arbitrage
// violation in the quote, not a bug in the solver.
double implied_vol(OptionType type, Spot S, Strike K, Rate r, Rate q, Time T, double market_price);

} // namespace volsurface::pricers
