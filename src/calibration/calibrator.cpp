#include "volsurface/calibration/calibrator.hpp"

#include <cmath>
#include <stdexcept>
#include <vector>

#include <nlopt.hpp>

namespace volsurface::calibration {

namespace {

// The optimiser works in the unit cube [0,1]^5 and we map to real parameter
// values with the bounds. Raw parameters live on very different scales (v0 ~
// 0.04, kappa ~ 2, rho ~ -0.7), which badly conditions a gradient method;
// normalising puts every direction on equal footing.
models::HestonParams from_unit(const std::vector<double>& u, const ParameterBounds& b) {
    auto map = [&](int i) { return b.lower[i] + u[i] * (b.upper[i] - b.lower[i]); };
    return {map(0), map(1), map(2), map(3), map(4)};
}

std::vector<double> to_unit(const models::HestonParams& p, const ParameterBounds& b) {
    const double raw[5] = {p.v0, p.kappa, p.theta, p.xi, p.rho};
    std::vector<double> u(5);
    for (int i = 0; i < 5; ++i) u[i] = (raw[i] - b.lower[i]) / (b.upper[i] - b.lower[i]);
    return u;
}

struct Problem {
    Problem(const CalibrationData* d, const CalibratorSettings* s) : data(d), settings(s) {}

    const CalibrationData* data;
    const CalibratorSettings* settings;
    int evaluations = 0;
    // Best point evaluated so far. NLopt can end a run with a generic failure
    // (e.g. L-BFGS line search stalls on a flat penalty region); the exception
    // carries no result, so we keep our own record and fall back to it.
    std::vector<double> best_u;
    double best_f = 1e300;
};

double objective_fn(const std::vector<double>& u, std::vector<double>& grad, void* raw) {
    auto* prob = static_cast<Problem*>(raw);
    const auto value_at = [&](const std::vector<double>& x) {
        ++prob->evaluations;
        const double value = heston_objective(from_unit(x, prob->settings->bounds), *prob->data, prob->settings->fft);
        if (value < prob->best_f) {
            prob->best_f = value;
            prob->best_u = x;
        }
        return value;
    };

    const double f = value_at(u);
    if (!grad.empty()) {
        // Central finite differences. The objective is smooth (deterministic
        // FFT + cubic interpolation, no random numbers), so FD gradients are
        // reliable; this is also why we do not need an analytic Jacobian.
        constexpr double h = 1e-5;
        std::vector<double> x = u;
        for (std::size_t i = 0; i < u.size(); ++i) {
            const double hi = std::min(u[i] + h, 1.0), lo = std::max(u[i] - h, 0.0);
            x[i] = hi;
            const double f_hi = value_at(x);
            x[i] = lo;
            const double f_lo = value_at(x);
            x[i] = u[i];
            grad[i] = (f_hi - f_lo) / (hi - lo);
        }
    }
    return f;
}

CalibrationResult finish(const std::vector<double>& u, const Problem& prob) {
    const models::HestonParams p = from_unit(u, prob.settings->bounds);
    const double obj = heston_objective(p, *prob.data, prob.settings->fft);
    return {p, obj, 100.0 * std::sqrt(obj), prob.evaluations};
}

} // namespace

CalibrationResult calibrate_local(const CalibrationData& data, const models::HestonParams& start,
                                  const CalibratorSettings& settings) {
    Problem prob(&data, &settings);
    nlopt::opt opt(nlopt::LD_LBFGS, 5);
    opt.set_lower_bounds(std::vector<double>(5, 0.0));
    opt.set_upper_bounds(std::vector<double>(5, 1.0));
    opt.set_min_objective(objective_fn, &prob);
    opt.set_ftol_rel(settings.local_ftol_rel);
    opt.set_maxeval(settings.local_max_evals);

    std::vector<double> u = to_unit(start, settings.bounds);
    double minf = 0.0;
    try {
        opt.optimize(u, minf);
    } catch (const nlopt::roundoff_limited&) {
        // Hit floating-point precision before the tolerance: u is still the best point found.
    } catch (const std::runtime_error&) {
        // Generic NLopt failure: fall back to the best point we evaluated.
        if (!prob.best_u.empty()) u = prob.best_u;
    }
    // Never return anything worse than the best point seen along the way.
    if (!prob.best_u.empty() && prob.best_f < heston_objective(from_unit(u, settings.bounds), data, settings.fft)) {
        u = prob.best_u;
    }
    return finish(u, prob);
}

CalibrationResult calibrate_heston(const CalibrationData& data, const CalibratorSettings& settings) {
    Problem prob(&data, &settings);

    // Stage 1: global search.
    nlopt::opt global(nlopt::GN_DIRECT_L, 5);
    global.set_lower_bounds(std::vector<double>(5, 0.0));
    global.set_upper_bounds(std::vector<double>(5, 1.0));
    global.set_min_objective(objective_fn, &prob);
    global.set_maxeval(settings.global_max_evals);

    std::vector<double> u(5, 0.5);
    double minf = 0.0;
    try {
        global.optimize(u, minf);
    } catch (const nlopt::roundoff_limited&) {
    } catch (const std::runtime_error&) {
        if (!prob.best_u.empty()) u = prob.best_u;
    }

    // Stage 2: local polish from the global answer.
    CalibrationResult local = calibrate_local(data, from_unit(u, settings.bounds), settings);
    local.evaluations += prob.evaluations;
    return local;
}

} // namespace volsurface::calibration
