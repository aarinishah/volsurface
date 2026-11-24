#pragma once

#include <array>

#include "volsurface/calibration/objective.hpp"
#include "volsurface/models/heston.hpp"

namespace volsurface::calibration {

// Box constraints on (v0, kappa, theta, xi, rho). They keep the optimiser out
// of regions where the model is degenerate or where the Fourier pricer's
// moment condition fails (very large xi with positive rho can make E[S_T^2]
// infinite, and then the call price integral does not exist).
struct ParameterBounds {
    std::array<double, 5> lower{1e-4, 0.1, 1e-4, 0.05, -0.99};
    std::array<double, 5> upper{1.0, 10.0, 1.0, 2.5, 0.50};
};

struct CalibratorSettings {
    ParameterBounds bounds;
    int global_max_evals = 2500; // DIRECT-L budget
    int local_max_evals = 1500;  // L-BFGS budget
    double local_ftol_rel = 1e-12;
    pricers::CarrMadanSettings fft = calibration_fft_settings();
};

struct CalibrationResult {
    models::HestonParams params;
    double objective;         // mean squared vega-weighted residual
    double rmse_vol_points;   // 100 * sqrt(objective): typical implied-vol error in vol points
    int evaluations;          // objective evaluations used
};

// Stage 2 only: L-BFGS from a given starting point. Fast and gradient-based,
// but it can only descend into whichever minimum the start sits in.
CalibrationResult calibrate_local(const CalibrationData& data, const models::HestonParams& start,
                                  const CalibratorSettings& settings = {});

// Both stages. The Heston objective is NON-CONVEX: several parameter
// combinations can produce similar smiles, so a local optimiser started from
// a poor guess settles in a poor minimum. Stage 1 (DIRECT-L, a deterministic
// global search that divides the parameter box into ever-smaller hyper-
// rectangles) locates the right basin; stage 2 (L-BFGS with finite-difference
// gradients) then polishes to high precision, which DIRECT alone is too slow
// to do.
CalibrationResult calibrate_heston(const CalibrationData& data, const CalibratorSettings& settings = {});

} // namespace volsurface::calibration
