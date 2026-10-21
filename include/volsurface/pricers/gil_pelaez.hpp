#pragma once

#include "volsurface/core/types.hpp"
#include "volsurface/models/model.hpp"

namespace volsurface::pricers {

// Settings for the numerical integral over u in [0, u_max].
struct GilPelaezSettings {
    double u_max = 200.0; // truncation point: the integrand decays, so the tail beyond this is negligible
    int panels = 200;     // composite Gauss-Legendre panels (width u_max/panels each)
    int nodes_per_panel = 16;
};

// European call price from a characteristic function by direct numerical
// integration (the "Gil-Pelaez" inversion, as used in Heston's original paper):
//
//     C = S e^{-qT} P1  -  K e^{-rT} P2 ,
//     P2 = 1/2 + (1/pi) * Int_0^inf Re[ e^{-iu ln K} phi(u) / (i u) ] du
//     P1 = 1/2 + (1/pi) * Int_0^inf Re[ e^{-iu ln K} phi(u - i) / (i u phi(-i)) ] du
//
// Interpretation: P2 = Q(S_T > K), the risk-neutral probability of finishing
// in the money; P1 is the same probability under the measure that uses the
// stock itself as numeraire (this is exactly the N(d2) / N(d1) pair in
// Black-Scholes). Inverting the characteristic function recovers these
// probabilities without ever knowing the density of S_T.
double gil_pelaez_call_price(const models::CharacteristicFn& phi, Spot S, Strike K, Rate r, Rate q, Time T,
                             GilPelaezSettings settings = {});

// The P2 integrand Re[ e^{-iu ln K} phi(u) / (i u) ] at a single u. Exposed so
// the branch-cut demonstration can plot it for both Heston formulations.
double gil_pelaez_p2_integrand(const models::CharacteristicFn& phi, double log_strike, double u);

} // namespace volsurface::pricers
