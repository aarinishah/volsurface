#include "volsurface/pricers/analytic.hpp"
#include "volsurface/math/normal.hpp"

#include <algorithm>
#include <cmath>

namespace volsurface::pricers {

namespace {

struct D1D2 {
    double d1;
    double d2;
};

D1D2 compute_d1_d2(double S, double K, double r, double q, double sigma, double T) {
    const double sqrt_T = std::sqrt(T);
    const double d1 = (std::log(S / K) + (r - q + 0.5 * sigma * sigma) * T) / (sigma * sqrt_T);
    return {d1, d1 - sigma * sqrt_T};
}

} // namespace

double black_scholes_price(OptionType type, Spot S_, Strike K_, Rate r_, Rate q_, Vol sigma_, Time T_) {
    const double S = S_.value(), K = K_.value(), r = r_.value();
    const double q = q_.value(), sigma = sigma_.value(), T = T_.value();

    if (T <= 0.0 || sigma <= 0.0) {
        const double forward_intrinsic = S * std::exp(-q * T) - K * std::exp(-r * T);
        return type == OptionType::Call ? std::max(forward_intrinsic, 0.0)
                                         : std::max(-forward_intrinsic, 0.0);
    }

    const auto [d1, d2] = compute_d1_d2(S, K, r, q, sigma, T);
    const double disc_q = std::exp(-q * T);
    const double disc_r = std::exp(-r * T);

    if (type == OptionType::Call) {
        return S * disc_q * math::norm_cdf(d1) - K * disc_r * math::norm_cdf(d2);
    }
    return K * disc_r * math::norm_cdf(-d2) - S * disc_q * math::norm_cdf(-d1);
}

Greeks black_scholes_greeks(OptionType type, Spot S_, Strike K_, Rate r_, Rate q_, Vol sigma_, Time T_) {
    const double S = S_.value(), K = K_.value(), r = r_.value();
    const double q = q_.value(), sigma = sigma_.value(), T = T_.value();

    const auto [d1, d2] = compute_d1_d2(S, K, r, q, sigma, T);
    const double sqrt_T = std::sqrt(T);
    const double disc_q = std::exp(-q * T);
    const double disc_r = std::exp(-r * T);
    const double pdf_d1 = math::norm_pdf(d1);

    const double gamma = disc_q * pdf_d1 / (S * sigma * sqrt_T);
    const double vega = S * disc_q * pdf_d1 * sqrt_T;

    if (type == OptionType::Call) {
        const double delta = disc_q * math::norm_cdf(d1);
        const double theta = -(S * disc_q * pdf_d1 * sigma) / (2.0 * sqrt_T)
                              - r * K * disc_r * math::norm_cdf(d2)
                              + q * S * disc_q * math::norm_cdf(d1);
        const double rho = K * T * disc_r * math::norm_cdf(d2);
        return {delta, gamma, vega, theta, rho};
    }

    const double delta = disc_q * (math::norm_cdf(d1) - 1.0);
    const double theta = -(S * disc_q * pdf_d1 * sigma) / (2.0 * sqrt_T)
                          + r * K * disc_r * math::norm_cdf(-d2)
                          - q * S * disc_q * math::norm_cdf(-d1);
    const double rho = -K * T * disc_r * math::norm_cdf(-d2);
    return {delta, gamma, vega, theta, rho};
}

} // namespace volsurface::pricers
