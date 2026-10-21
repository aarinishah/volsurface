#pragma once

#include "volsurface/core/types.hpp"
#include "volsurface/models/model.hpp"

namespace volsurface::models {

// The Heston (1993) stochastic-volatility model under the risk-neutral measure:
//
//     dS_t = (r - q) S_t dt + sqrt(v_t) S_t dW1_t
//     dv_t = kappa (theta - v_t) dt + xi sqrt(v_t) dW2_t ,    dW1 dW2 = rho dt
//
// Unlike Black-Scholes, variance v_t is itself random. It is pulled back
// toward a long-run level theta at speed kappa (mean reversion), its own
// volatility is xi ("vol of vol"), and rho links the stock's shocks to the
// variance's shocks. rho < 0 (stock falls -> vol rises) is what produces the
// equity volatility skew that Black-Scholes cannot.
struct HestonParams {
    double v0;    // initial variance (NOT volatility: v0 = 0.04 means 20% vol)
    double kappa; // speed of mean reversion
    double theta; // long-run variance
    double xi;    // volatility of variance ("sigma_v" in the spec)
    double rho;   // correlation between the stock and variance shocks, in (-1, 1)

    // Feller condition 2*kappa*theta > xi^2. When it holds, v_t can never hit
    // zero; when it fails (typical for real equity fits) v_t touches zero and
    // Monte Carlo schemes need a rule for what to do there.
    bool satisfies_feller() const noexcept { return 2.0 * kappa * theta > xi * xi; }
};

// Which algebraic form of the characteristic function to use. The two are
// IDENTICAL as mathematical functions, but they differ numerically:
//
//   Original   - the form in Heston's 1993 paper. Contains exp(+d T). A
//                complex logarithm of a quantity that winds around the origin
//                as u grows picks up 2*pi*i jumps when the principal branch is
//                used, so for long maturities the function becomes
//                discontinuous in u and prices come out silently wrong.
//
//   LittleTrap - Albrecher, Mayer, Schoutens & Tistaert (2007). Contains
//                exp(-d T) instead, which never winds around the origin, so
//                the principal-branch log is continuous and prices are right.
enum class HestonFormulation { Original, LittleTrap };

// Characteristic function of ln S_T under Heston, as a ready-to-use
// CharacteristicFn that the Fourier pricers can call.
CharacteristicFn heston_characteristic_fn(const HestonParams& params, Spot S, Rate r, Rate q, Time T,
                                          HestonFormulation formulation = HestonFormulation::LittleTrap);

} // namespace volsurface::models
