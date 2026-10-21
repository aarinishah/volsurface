#pragma once

#include <complex>
#include <functional>

namespace volsurface::models {

// A characteristic function of the LOG terminal price:
//     phi(u) = E[ exp(i * u * ln S_T) ]      (expectation under the risk-neutral measure)
//
// The key idea behind Fourier pricing: for many models (Heston, Variance
// Gamma, ...) the density of S_T has no closed form, but phi(u) does. Option
// prices can be recovered from phi alone, so every Fourier pricer in this
// project takes one of these instead of knowing anything about the model.
// That separation is why the same pricer works for Black-Scholes (used as a
// test, since its answer is known) and for Heston.
//
// u is complex because Carr-Madan evaluates phi at shifted complex arguments
// (u - (alpha+1) i) to make the call-price integral converge.
using CharacteristicFn = std::function<std::complex<double>(std::complex<double>)>;

} // namespace volsurface::models
