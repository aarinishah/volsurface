#pragma once

#include <vector>

#include "volsurface/core/types.hpp"
#include "volsurface/models/model.hpp"

namespace volsurface::pricers {

struct CarrMadanSettings {
    // Damping exponent. The undamped call price C(k) tends to S as k -> -inf,
    // so it is not integrable and has no Fourier transform. Multiplying by
    // e^{alpha k} fixes that, but requires E[S_T^{alpha+1}] < infinity, which
    // limits how large alpha (and the maturity) can be for Heston.
    double alpha = 1.5;
    int n = 4096;      // FFT size (power of two)
    double eta = 0.25; // spacing of the frequency grid nu_j = j * eta
};

// European call prices for many strikes at ONE maturity from a single FFT
// (Carr & Madan 1999):
//
//     C(k) = e^{-alpha k}/pi * Int_0^inf Re[ e^{-i nu k} psi(nu) ] d nu ,
//     psi(nu) = e^{-rT} phi(nu - (alpha+1) i) / ( alpha^2 + alpha - nu^2 + i (2 alpha + 1) nu ),
//
// with k = ln K. The integral is discretised with Simpson weights so that it
// becomes exactly the sum an FFT computes, producing prices on a whole grid
// of log-strikes at once. Prices at the requested strikes are then read off
// the grid by cubic interpolation. This "one FFT prices every strike" property
// is why the method suits calibration, which reprices a full chain repeatedly.
std::vector<double> carr_madan_call_prices(const models::CharacteristicFn& phi, Rate r, Time T,
                                           const std::vector<double>& strikes, CarrMadanSettings settings = {});

double carr_madan_call_price(const models::CharacteristicFn& phi, Strike K, Rate r, Time T,
                             CarrMadanSettings settings = {});

} // namespace volsurface::pricers
