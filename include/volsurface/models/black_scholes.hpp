#pragma once

#include <cmath>
#include <complex>

#include "volsurface/core/types.hpp"
#include "volsurface/models/model.hpp"

namespace volsurface::models {

// Characteristic function of ln S_T under Black-Scholes. Since
//     ln S_T ~ Normal( ln S + (r - q - sigma^2/2) T ,  sigma^2 T ),
// and the characteristic function of a Normal(m, s^2) is exp(i u m - s^2 u^2 / 2):
//     phi(u) = exp( i u (ln S + (r - q - sigma^2/2) T) - sigma^2 u^2 T / 2 ).
//
// Its job in this project is to be a TEST: the closed-form BS price is
// already known, so if the Fourier pricers fed this function reproduce it,
// the Fourier machinery (not just the Heston formulas) is trustworthy.
inline CharacteristicFn black_scholes_characteristic_fn(Spot S, Rate r, Rate q, Vol sigma, Time T) {
    const double drift = std::log(S.value()) + (r.value() - q.value() - 0.5 * sigma.value() * sigma.value()) * T.value();
    const double variance = sigma.value() * sigma.value() * T.value();
    return [drift, variance](std::complex<double> u) {
        return std::exp(std::complex<double>(0.0, 1.0) * u * drift - 0.5 * variance * u * u);
    };
}

} // namespace volsurface::models
