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

} // namespace volsurface::pricers
