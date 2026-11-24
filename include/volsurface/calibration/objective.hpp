#pragma once

#include <cstddef>
#include <vector>

#include "volsurface/core/types.hpp"
#include "volsurface/market/chain.hpp"
#include "volsurface/models/heston.hpp"
#include "volsurface/pricers/carr_madan.hpp"

namespace volsurface::calibration {

// One market option that enters the fit, with everything needed to score a
// model price against it.
struct MarketOption {
    double strike;
    OptionType type;
    double mid;        // market mid price
    double market_iv;  // Black-Scholes implied vol of the mid (at this expiry's forward)
    double vega;       // Black-Scholes vega at market_iv, used to weight the residual
};

// All options sharing one expiry, plus the forward price for that expiry.
struct ExpiryData {
    double T;        // time to expiry, years (ACT/365F)
    double forward;  // forward price implied by put-call parity
    double carry_q;  // effective dividend yield q_T = r - ln(F/S)/T that reproduces `forward`
    std::vector<MarketOption> options;
};

struct CalibrationData {
    Spot spot;
    Rate r;
    std::vector<ExpiryData> expiries;

    std::size_t num_options() const {
        std::size_t n = 0;
        for (const auto& e : expiries) n += e.options.size();
        return n;
    }
};

struct DataSettings {
    double min_moneyness = 0.85; // keep K/F in [min, max]
    double max_moneyness = 1.15;
    double min_mid = 0.10;       // drop quotes at the tick-size noise floor
    double parity_band = 0.04;   // |K/S - 1| window of strikes used to infer the forward
    std::size_t min_strikes_for_forward = 3;
};

// FFT settings used inside calibration: smaller grid than the validation
// default (speed matters when the objective is called thousands of times),
// checked against Gil-Pelaez in tests/test_calibration.cpp.
pricers::CarrMadanSettings calibration_fft_settings();

// Turns a (liquidity-filtered) option chain into calibration targets:
//
//  1. FORWARD. For each expiry, put-call parity says C - P = (F - K) e^{-rT} at
//     every strike, so each strike with both a call and a put gives an estimate
//     of F; we take the median over near-the-money strikes. This replaces
//     guessing a dividend yield. It also absorbs a stale spot price (the chain
//     was captured against the previous close) and the risk-free-rate proxy:
//     all of them only matter through F. Caveat: SPY options are American, so
//     put prices carry a small early-exercise premium that biases F slightly.
//
//  2. OUT-OF-THE-MONEY ONLY. Use calls above the forward and puts below it.
//     Those are the liquid, informative quotes, and they carry the least
//     early-exercise premium, which matters because Heston here is European.
//
//  3. IMPLIED VOL + VEGA. Invert each mid to a Black-Scholes implied vol and
//     record vega, for the weighting described at heston_residuals().
CalibrationData build_calibration_data(const market::OptionChain& liquid_chain, DataSettings settings = {});

// Heston model price of every option in `data`, in the same order as the
// data (expiry by expiry). Calls come from one Carr-Madan FFT per expiry;
// puts follow from put-call parity. Prices are computed for S = 1 and strikes
// K/S, then scaled by S (Heston is scale-invariant). That centres the FFT's
// log-strike grid on zero, where the Fourier integrand oscillates slowly, which
// is markedly more accurate than pricing at ln(K) ~ 6.6 for SPY.
std::vector<double> heston_model_prices(const models::HestonParams& params, const CalibrationData& data,
                                        pricers::CarrMadanSettings fft = calibration_fft_settings());

// Residual for option i:  (model price - market mid) / vega.
// A price error divided by vega is, to first order, an IMPLIED-VOLATILITY
// error (dC = vega * d sigma). Weighting this way makes every option count in
// the unit a trader cares about (vol points) rather than letting expensive
// near-the-money options dominate a plain price-space fit, without paying for
// an implied-vol root-find inside the optimiser's inner loop. The cost: far-
// wing options with tiny vega get large residuals from small price errors,
// which is why min_mid filters out quotes at the tick-size floor.
std::vector<double> heston_residuals(const models::HestonParams& params, const CalibrationData& data,
                                     pricers::CarrMadanSettings fft = calibration_fft_settings());

// Mean squared residual (units: vol^2; sqrt(objective) * 100 = RMSE in vol points).
// Returns a large finite penalty if the model prices are not finite (e.g. the
// parameters cause moment explosion), so optimisers can step away from there.
double heston_objective(const models::HestonParams& params, const CalibrationData& data,
                        pricers::CarrMadanSettings fft = calibration_fft_settings());

} // namespace volsurface::calibration
