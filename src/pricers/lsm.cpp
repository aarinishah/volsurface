#include "volsurface/pricers/lsm.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

#include <Eigen/Dense>

#include "volsurface/math/rng.hpp"

namespace volsurface::pricers {

namespace {

double payoff(OptionType type, double s, double K) {
    return type == OptionType::Call ? std::max(s - K, 0.0) : std::max(K - s, 0.0);
}

// Fills out[0..n) with the basis functions evaluated at x = S / K. Dividing by
// the strike keeps x near 1, which keeps the regression well conditioned
// (raw stock prices of ~40 would make high powers span many orders of magnitude).
void basis_row(BasisType type, int n, double x, double* out) {
    if (type == BasisType::Polynomial) {
        double power = 1.0;
        for (int k = 0; k < n; ++k) {
            out[k] = power;
            power *= x;
        }
        return;
    }
    // Weighted Laguerre: e^{-x/2} L_k(x), using the recurrence
    //   L_0 = 1,  L_{k+1} = ((2k + 1 - x) L_k - k L_{k-1}) / (k + 1)
    // (which gives L_1 = 1 - x when k = 0 because L_{-1} is multiplied by k = 0).
    const double weight = std::exp(-0.5 * x);
    double l_prev = 0.0, l_curr = 1.0;
    for (int k = 0; k < n; ++k) {
        out[k] = weight * l_curr;
        const double l_next = ((2.0 * k + 1.0 - x) * l_curr - k * l_prev) / (k + 1.0);
        l_prev = l_curr;
        l_curr = l_next;
    }
}

struct MeanSe {
    double mean;
    double se;
};

MeanSe mean_and_se(const std::vector<double>& x) {
    const double n = static_cast<double>(x.size());
    double mean = 0.0;
    for (double v : x) mean += v;
    mean /= n;
    double var = 0.0;
    for (double v : x) var += (v - mean) * (v - mean);
    var /= (n - 1.0);
    return {mean, std::sqrt(var / n)};
}

} // namespace

LsmResult lsm_price_american(OptionType type, Spot S_, Strike K_, Rate r_, Rate q_, Vol sigma_, Time T_,
                             const LsmSettings& cfg) {
    const double S0 = S_.value(), K = K_.value(), r = r_.value(), q = q_.value(), sigma = sigma_.value(), T = T_.value();
    const int M = std::max(1, static_cast<int>(std::lround(cfg.steps_per_year * T))); // exercise dates
    const double dt = T / M;
    const double drift = (r - q - 0.5 * sigma * sigma) * dt;
    const double vol_step = sigma * std::sqrt(dt);
    const double disc = std::exp(-r * dt);
    const int nb = cfg.basis_degree + 1;

    // ---- 1. Simulate paths: S[t][i] is path i at exercise date t. -----------------
    // With antithetic variates the second half of the paths reuses the first
    // half's normal draws with flipped sign.
    const std::size_t n = cfg.antithetic ? (cfg.num_paths / 2) * 2 : cfg.num_paths;
    const std::size_t half = n / 2;
    std::vector<std::vector<double>> S(static_cast<std::size_t>(M) + 1, std::vector<double>(n, S0));
    {
        math::NormalRng rng(cfg.seed);
        for (int t = 1; t <= M; ++t) {
            auto& cur = S[static_cast<std::size_t>(t)];
            const auto& prev = S[static_cast<std::size_t>(t - 1)];
            const std::size_t fresh = cfg.antithetic ? half : n;
            for (std::size_t i = 0; i < fresh; ++i) {
                const double z = rng.next();
                cur[i] = prev[i] * std::exp(drift + vol_step * z);
                if (cfg.antithetic) cur[i + half] = prev[i + half] * std::exp(drift - vol_step * z);
            }
        }
    }

    // ---- 2. Backward induction. ----------------------------------------------------
    // value[i] = discounted-to-date-t value of the cash flow path i will receive
    // under the exercise rule fitted so far (initially: hold to maturity).
    std::vector<double> value(n);
    for (std::size_t i = 0; i < n; ++i) value[i] = payoff(type, S[static_cast<std::size_t>(M)][i], K);

    // coefficients[t]: fitted continuation-value regression at date t (empty =
    // no rule fitted there, i.e. never exercise; used when too few paths are ITM).
    std::vector<Eigen::VectorXd> coefficients(static_cast<std::size_t>(M) + 1);

    std::vector<std::size_t> itm;
    std::vector<double> row(static_cast<std::size_t>(nb));
    for (int t = M - 1; t >= 1; --t) {
        for (double& v : value) v *= disc; // bring every path's value back one date

        const auto& s = S[static_cast<std::size_t>(t)];
        itm.clear();
        for (std::size_t i = 0; i < n; ++i) {
            if (payoff(type, s[i], K) > 0.0) itm.push_back(i);
        }
        // Need clearly more observations than unknowns for a meaningful fit.
        if (itm.size() < static_cast<std::size_t>(4 * nb)) continue;

        Eigen::MatrixXd A(static_cast<Eigen::Index>(itm.size()), nb);
        Eigen::VectorXd y(static_cast<Eigen::Index>(itm.size()));
        for (std::size_t k = 0; k < itm.size(); ++k) {
            basis_row(cfg.basis, nb, s[itm[k]] / K, row.data());
            for (int c = 0; c < nb; ++c) A(static_cast<Eigen::Index>(k), c) = row[static_cast<std::size_t>(c)];
            y(static_cast<Eigen::Index>(k)) = value[itm[k]];
        }
        // Column-pivoted QR least squares: more stable than the normal equations
        // (A^T A squares the condition number, which matters for higher degrees).
        const Eigen::VectorXd beta = A.colPivHouseholderQr().solve(y);
        coefficients[static_cast<std::size_t>(t)] = beta;

        for (std::size_t k = 0; k < itm.size(); ++k) {
            const double continuation = A.row(static_cast<Eigen::Index>(k)).dot(beta);
            const double exercise = payoff(type, s[itm[k]], K);
            if (exercise > continuation) value[itm[k]] = exercise; // exercise now: replaces the later cash flow
        }
    }

    // value is now as of date 1; one more step of discounting gives date 0.
    // Antithetic partners are averaged first so the standard error reflects
    // the independent units.
    std::vector<double> pv;
    if (cfg.antithetic) {
        pv.resize(half);
        for (std::size_t i = 0; i < half; ++i) pv[i] = disc * 0.5 * (value[i] + value[i + half]);
    } else {
        pv.resize(n);
        for (std::size_t i = 0; i < n; ++i) pv[i] = disc * value[i];
    }
    const MeanSe in_sample = mean_and_se(pv);
    LsmResult result{in_sample.mean, in_sample.se, 0.0, 0.0};

    // ---- 3. Re-value the fitted rule on independent paths (genuine lower bound). ----
    {
        math::NormalRng rng(cfg.seed + 0x9E3779B97F4A7C15ULL);
        const std::size_t pairs = cfg.antithetic ? cfg.out_of_sample_paths / 2 : cfg.out_of_sample_paths;
        std::vector<double> pvs;
        pvs.reserve(pairs);
        std::vector<double> z(static_cast<std::size_t>(M));

        auto run_path = [&](double sign) {
            double s = S0;
            for (int t = 1; t <= M; ++t) {
                s *= std::exp(drift + vol_step * sign * z[static_cast<std::size_t>(t - 1)]);
                const double ex = payoff(type, s, K);
                if (t == M) return ex * std::exp(-r * T);
                if (ex > 0.0 && coefficients[static_cast<std::size_t>(t)].size() > 0) {
                    basis_row(cfg.basis, nb, s / K, row.data());
                    double continuation = 0.0;
                    for (int c = 0; c < nb; ++c) continuation += row[static_cast<std::size_t>(c)] * coefficients[static_cast<std::size_t>(t)](c);
                    if (ex > continuation) return ex * std::exp(-r * t * dt);
                }
            }
            return 0.0; // unreachable: t == M always returns
        };

        for (std::size_t k = 0; k < pairs; ++k) {
            for (double& zi : z) zi = rng.next();
            double v = run_path(1.0);
            if (cfg.antithetic) v = 0.5 * (v + run_path(-1.0));
            pvs.push_back(v);
        }
        const MeanSe oos = mean_and_se(pvs);
        result.out_of_sample_price = oos.mean;
        result.out_of_sample_std_error = oos.se;
    }
    return result;
}

} // namespace volsurface::pricers
