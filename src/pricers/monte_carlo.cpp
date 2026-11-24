#include "volsurface/pricers/monte_carlo.hpp"
#include "volsurface/math/rng.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace volsurface::pricers {

namespace {

double payoff(OptionType type, double S_T, double K) {
    return type == OptionType::Call ? std::max(S_T - K, 0.0) : std::max(K - S_T, 0.0);
}

// Closed-form terminal price of the risk-neutral GBM SDE
//   dS = (r - q) S dt + sigma S dW
// for a single standard normal draw z. The -sigma^2/2 term is the Ito
// correction: without it, E[S_T] would drift above S*exp((r-q)T).
double terminal_price(double S, double r, double q, double sigma, double T, double z) {
    return S * std::exp((r - q - 0.5 * sigma * sigma) * T + sigma * std::sqrt(T) * z);
}

struct MeanVar {
    double mean;
    double variance; // unbiased (N-1) sample variance
};

MeanVar mean_and_variance(const std::vector<double>& x) {
    const double n = static_cast<double>(x.size());
    double mean = 0.0;
    for (double v : x) mean += v;
    mean /= n;

    double var = 0.0;
    for (double v : x) var += (v - mean) * (v - mean);
    var /= (n - 1.0);

    return {mean, var};
}

// Turns per-sample discounted payoffs (and, optionally, the matching control
// variable) into a price estimate and its standard error. Shared by the GBM
// and Heston engines so both get identical, tested variance-reduction logic.
MonteCarloResult finalize_estimate(const std::vector<double>& payoffs, const std::vector<double>& controls,
                                   double control_mean_true, bool use_control_variate) {
    const std::size_t num_samples = payoffs.size();

    if (!use_control_variate) {
        const auto [mean, var] = mean_and_variance(payoffs);
        return {mean, std::sqrt(var / static_cast<double>(num_samples))};
    }

    // Optimal control-variate coefficient: beta* = Cov(payoff, control) / Var(control).
    // Estimating beta* from the same sample it's applied to introduces a
    // small O(1/N) bias -- negligible at the sample sizes used here, and the
    // standard practice (Glasserman ch. 4.1.3).
    const double payoff_mean = mean_and_variance(payoffs).mean;
    const auto [control_mean, control_var] = mean_and_variance(controls);

    double covariance = 0.0;
    for (std::size_t i = 0; i < num_samples; ++i) {
        covariance += (payoffs[i] - payoff_mean) * (controls[i] - control_mean);
    }
    covariance /= static_cast<double>(num_samples - 1);
    const double beta = covariance / control_var;

    std::vector<double> adjusted(num_samples);
    for (std::size_t i = 0; i < num_samples; ++i) {
        // Subtract off beta times the (known-to-be-pure-noise) error in our
        // sample mean of the control variable.
        adjusted[i] = payoffs[i] - beta * (controls[i] - control_mean_true);
    }

    const auto [mean, var] = mean_and_variance(adjusted);
    return {mean, std::sqrt(var / static_cast<double>(num_samples))};
}

} // namespace

MonteCarloResult monte_carlo_price_european(
    OptionType type, Spot S_, Strike K_, Rate r_, Rate q_, Vol sigma_, Time T_,
    std::size_t num_paths, std::uint64_t seed, VarianceReduction reduction) {

    const double S = S_.value(), K = K_.value(), r = r_.value();
    const double q = q_.value(), sigma = sigma_.value(), T = T_.value();
    const double discount = std::exp(-r * T);

    math::NormalRng rng(seed);

    // With antithetic pairing, each (z, -z) pair produces ONE averaged
    // sample, so the number of independent samples feeding the price
    // estimate is halved even though the number of simulated draws isn't.
    const std::size_t num_samples = reduction.antithetic ? num_paths / 2 : num_paths;

    std::vector<double> payoffs;
    payoffs.reserve(num_samples);

    // Only populated when control_variate is requested; see monte_carlo.hpp
    // for why the discounted terminal stock price is the right control here.
    std::vector<double> controls;
    const double control_mean_true = S * std::exp(-q * T);
    if (reduction.control_variate) {
        controls.reserve(num_samples);
    }

    for (std::size_t i = 0; i < num_samples; ++i) {
        const double z = rng.next();
        const double S_T = terminal_price(S, r, q, sigma, T, z);
        double disc_payoff = discount * payoff(type, S_T, K);
        double disc_control = discount * S_T;

        if (reduction.antithetic) {
            const double S_T_anti = terminal_price(S, r, q, sigma, T, -z);
            disc_payoff = 0.5 * (disc_payoff + discount * payoff(type, S_T_anti, K));
            disc_control = 0.5 * (disc_control + discount * S_T_anti);
        }

        payoffs.push_back(disc_payoff);
        if (reduction.control_variate) {
            controls.push_back(disc_control);
        }
    }

    return finalize_estimate(payoffs, controls, control_mean_true, reduction.control_variate);
}


MonteCarloResult monte_carlo_price_heston(
    OptionType type, const models::HestonParams& p, Spot S_, Strike K_, Rate r_, Rate q_, Time T_,
    std::size_t num_paths, int num_steps, std::uint64_t seed, VarianceReduction reduction) {

    const double S = S_.value(), K = K_.value(), r = r_.value(), q = q_.value(), T = T_.value();
    const double discount = std::exp(-r * T);
    const double dt = T / num_steps;
    const double sqrt_dt = std::sqrt(dt);
    const double rho_perp = std::sqrt(1.0 - p.rho * p.rho);

    math::NormalRng rng(seed);

    const std::size_t num_samples = reduction.antithetic ? num_paths / 2 : num_paths;
    std::vector<double> payoffs, controls;
    payoffs.reserve(num_samples);
    if (reduction.control_variate) controls.reserve(num_samples);

    // Simulates ONE path from stored normal draws and returns S_T. With
    // antithetic variates the same draws are replayed with flipped signs.
    // Full-truncation Euler (Lord, Koekkoek & van Dijk 2010): the variance
    // process can step below zero under Euler even though the true process
    // cannot (or only touches zero when Feller fails). Taking v+ = max(v, 0)
    // wherever v appears in a drift or a square root keeps the scheme
    // well-defined without special cases; v itself is allowed to go negative
    // and recover. Empirically this has the smallest bias among simple
    // fixes (as opposed to reflecting or absorbing at zero).
    std::vector<double> z_vol(static_cast<std::size_t>(num_steps)), z_perp(static_cast<std::size_t>(num_steps));
    auto simulate = [&](double sign) {
        double log_s = std::log(S);
        double v = p.v0;
        for (int i = 0; i < num_steps; ++i) {
            const double v_plus = std::max(v, 0.0);
            const double zv = sign * z_vol[static_cast<std::size_t>(i)];
            // Correlate the stock shock with the variance shock: Z1 = rho Z2 + sqrt(1-rho^2) Z_perp.
            const double zs = p.rho * zv + rho_perp * sign * z_perp[static_cast<std::size_t>(i)];
            log_s += (r - q - 0.5 * v_plus) * dt + std::sqrt(v_plus) * sqrt_dt * zs;
            v += p.kappa * (p.theta - v_plus) * dt + p.xi * std::sqrt(v_plus) * sqrt_dt * zv;
        }
        return std::exp(log_s);
    };

    for (std::size_t i = 0; i < num_samples; ++i) {
        for (int k = 0; k < num_steps; ++k) {
            z_vol[static_cast<std::size_t>(k)] = rng.next();
            z_perp[static_cast<std::size_t>(k)] = rng.next();
        }
        const double S_T = simulate(1.0);
        double disc_payoff = discount * payoff(type, S_T, K);
        double disc_control = discount * S_T;

        if (reduction.antithetic) {
            const double S_T_anti = simulate(-1.0);
            disc_payoff = 0.5 * (disc_payoff + discount * payoff(type, S_T_anti, K));
            disc_control = 0.5 * (disc_control + discount * S_T_anti);
        }
        payoffs.push_back(disc_payoff);
        if (reduction.control_variate) controls.push_back(disc_control);
    }

    // E[e^{-rT} S_T] = S e^{-qT} holds for the DISCRETE scheme too: each step
    // multiplies S by exp(drift*dt + sqrt(v+ dt) Z - v+ dt/2), whose
    // conditional mean is exactly e^{(r-q)dt} because v+ is known at the start
    // of the step. So the same control variate as in the GBM engine is valid.
    return finalize_estimate(payoffs, controls, S * std::exp(-q * T), reduction.control_variate);
}

} // namespace volsurface::pricers
