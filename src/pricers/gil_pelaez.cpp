#include "volsurface/pricers/gil_pelaez.hpp"

#include <cmath>
#include <complex>
#include <numbers>

#include "volsurface/math/complex_integration.hpp"

namespace volsurface::pricers {

namespace {
const std::complex<double> kI(0.0, 1.0);
}

double gil_pelaez_p2_integrand(const models::CharacteristicFn& phi, double log_strike, double u) {
    return std::real(std::exp(-kI * u * log_strike) * phi(u) / (kI * u));
}

double gil_pelaez_call_price(const models::CharacteristicFn& phi, Spot S_, Strike K_, Rate r_, Rate q_, Time T_,
                             GilPelaezSettings settings) {
    const double S = S_.value(), K = K_.value(), r = r_.value(), q = q_.value(), T = T_.value();
    const double log_K = std::log(K);

    // phi(-i) = E[S_T] = S e^{(r-q)T}. Dividing by it turns the characteristic
    // function of ln S_T into that under the stock-numeraire measure.
    const std::complex<double> phi_minus_i = phi(-kI);

    auto p1_integrand = [&](double u) {
        return std::real(std::exp(-kI * u * log_K) * phi(u - kI) / (kI * u * phi_minus_i));
    };
    auto p2_integrand = [&](double u) { return gil_pelaez_p2_integrand(phi, log_K, u); };

    const double integral1 = math::integrate_composite(p1_integrand, 0.0, settings.u_max, settings.panels, settings.nodes_per_panel);
    const double integral2 = math::integrate_composite(p2_integrand, 0.0, settings.u_max, settings.panels, settings.nodes_per_panel);

    const double P1 = 0.5 + integral1 / std::numbers::pi;
    const double P2 = 0.5 + integral2 / std::numbers::pi;

    return S * std::exp(-q * T) * P1 - K * std::exp(-r * T) * P2;
}

} // namespace volsurface::pricers
