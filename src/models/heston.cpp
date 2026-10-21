#include "volsurface/models/heston.hpp"

#include <cmath>
#include <complex>

namespace volsurface::models {

CharacteristicFn heston_characteristic_fn(const HestonParams& p, Spot S_, Rate r_, Rate q_, Time T_,
                                          HestonFormulation formulation) {
    const double log_S = std::log(S_.value());
    const double r = r_.value(), q = q_.value(), T = T_.value();

    return [=](std::complex<double> u) -> std::complex<double> {
        using C = std::complex<double>;
        const C i(0.0, 1.0);
        const C iu = i * u;
        const double xi2 = p.xi * p.xi;

        // The Heston characteristic function has the affine form
        //     phi(u) = exp( C(T,u) + D(T,u) * v0 + i u (ln S + (r - q) T) ),
        // where D and C solve a Riccati ODE in time-to-maturity. Solving it
        // gives the closed forms below.
        //
        // beta and d are the building blocks. d is the square root of the
        // Riccati discriminant; std::sqrt returns the root with Re(d) >= 0,
        // which both formulations rely on.
        const C beta = p.kappa - p.rho * p.xi * iu;
        const C d = std::sqrt(beta * beta + xi2 * (u * u + iu));

        C C_term, D_term;
        if (formulation == HestonFormulation::Original) {
            // Heston (1993) form, with exp(+d T): this exponential GROWS with
            // T, and the quantity inside the log below circles the origin as u
            // varies. The principal-branch log then jumps by 2*pi*i, which
            // breaks continuity in u (the "branch cut" problem).
            const C g1 = (beta + d) / (beta - d);
            const C e1 = std::exp(d * T);
            D_term = (beta + d) / xi2 * (1.0 - e1) / (1.0 - g1 * e1);
            C_term = p.kappa * p.theta / xi2 *
                     ((beta + d) * T - 2.0 * std::log((1.0 - g1 * e1) / (1.0 - g1)));
        } else {
            // "Little Heston Trap" form, with exp(-d T): g2 = 1/g1, and the
            // exponential now DECAYS, so the log argument stays in a region
            // where the principal branch is continuous.
            const C g2 = (beta - d) / (beta + d);
            const C e2 = std::exp(-d * T);
            D_term = (beta - d) / xi2 * (1.0 - e2) / (1.0 - g2 * e2);
            C_term = p.kappa * p.theta / xi2 *
                     ((beta - d) * T - 2.0 * std::log((1.0 - g2 * e2) / (1.0 - g2)));
        }

        return std::exp(C_term + D_term * p.v0 + iu * (log_S + (r - q) * T));
    };
}

} // namespace volsurface::models
