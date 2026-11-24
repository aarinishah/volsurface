// Calibrates Heston to the most recent cached SPY option chain and writes the
// results that python/plot_calibration.py turns into figures:
//
//   data/results/heston_fit.csv     per-option market vs model (price, implied vol, residual)
//   data/results/multistart.csv     many local optimisations from random starts (local-minima evidence)
//   data/results/slices.csv         2-D slices of the objective around the optimum
//
// Usage:  ./build/calibrate_heston [path/to/chain.csv]
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <limits>
#include <random>
#include <string>

#include "volsurface/calibration/calibrator.hpp"
#include "volsurface/market/chain.hpp"
#include "volsurface/pricers/analytic.hpp"

using namespace volsurface;
using namespace volsurface::calibration;
namespace fs = std::filesystem;

namespace {

fs::path results_dir() { return fs::path(VOLSURFACE_SOURCE_DIR) / "data" / "results"; }

std::string newest_chain_csv() {
    fs::path newest;
    fs::file_time_type newest_time{};
    for (const auto& entry : fs::directory_iterator(fs::path(VOLSURFACE_SOURCE_DIR) / "data" / "chains")) {
        if (entry.path().extension() == ".csv" && (newest.empty() || entry.last_write_time() > newest_time)) {
            newest = entry.path();
            newest_time = entry.last_write_time();
        }
    }
    return newest.string();
}

// Best single Black-Scholes volatility for the whole dataset (golden-section
// search on the same vega-weighted objective), the baseline Heston must beat.
double flat_vol_rmse(const CalibrationData& data, double& best_sigma) {
    auto objective = [&](double sigma) {
        double sum = 0.0;
        std::size_t n = 0;
        for (const auto& e : data.expiries) {
            for (const auto& o : e.options) {
                const double m = pricers::black_scholes_price(o.type, data.spot, Strike{o.strike}, data.r,
                                                               Rate{e.carry_q}, Vol{sigma}, Time{e.T});
                const double res = (m - o.mid) / o.vega;
                sum += res * res;
                ++n;
            }
        }
        return sum / static_cast<double>(n);
    };
    double lo = 0.05, hi = 0.60;
    const double phi = 0.5 * (std::sqrt(5.0) - 1.0);
    for (int i = 0; i < 80; ++i) {
        const double a = hi - phi * (hi - lo), b = lo + phi * (hi - lo);
        (objective(a) < objective(b)) ? hi = b : lo = a;
    }
    best_sigma = 0.5 * (lo + hi);
    return 100.0 * std::sqrt(objective(best_sigma));
}

void print_params(const char* label, const CalibrationResult& r) {
    const auto& p = r.params;
    std::printf("%-14s v0=%.4f kappa=%.3f theta=%.4f xi=%.3f rho=%+.3f | RMSE %.3f vol pts | Feller %s (2*kappa*theta=%.3f vs xi^2=%.3f) | %d evals\n",
                label, p.v0, p.kappa, p.theta, p.xi, p.rho, r.rmse_vol_points,
                p.satisfies_feller() ? "holds" : "VIOLATED", 2 * p.kappa * p.theta, p.xi * p.xi, r.evaluations);
}

} // namespace

int main(int argc, char** argv) {
    const std::string path = argc > 1 ? argv[1] : newest_chain_csv();
    const auto raw = market::OptionChain::load_csv(path);
    const auto liquid = raw.filter_liquid();
    const CalibrationData data = build_calibration_data(liquid);

    std::printf("Chain: %s\n", path.c_str());
    std::printf("Spot %.2f, r %.3f%%; %zu raw quotes -> %zu liquid -> %zu calibration options over %zu expiries\n\n",
                data.spot.value(), 100 * data.r.value(), raw.size(), liquid.size(), data.num_options(), data.expiries.size());
    std::printf("%-8s %-9s %-10s %-9s %-8s\n", "T(yr)", "forward", "implied q", "#options", "ATM IV");
    for (const auto& e : data.expiries) {
        double atm_iv = 0, best = 1e9;
        for (const auto& o : e.options) {
            if (std::abs(o.strike / e.forward - 1.0) < best) { best = std::abs(o.strike / e.forward - 1.0); atm_iv = o.market_iv; }
        }
        std::printf("%-8.3f %-9.2f %+8.3f%% %-9zu %.1f%%\n", e.T, e.forward, 100 * e.carry_q, e.options.size(), 100 * atm_iv);
    }

    double flat_sigma = 0;
    const double flat_rmse = flat_vol_rmse(data, flat_sigma);
    std::printf("\nBaseline  Black-Scholes, one flat vol sigma=%.2f%% : RMSE %.3f vol points\n", 100 * flat_sigma, flat_rmse);

    // ---- Two-stage calibration -------------------------------------------------
    const CalibratorSettings settings;
    const auto t0 = std::chrono::steady_clock::now();
    const CalibrationResult best = calibrate_heston(data, settings);
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    print_params("Heston (2-stage)", best);
    std::printf("(calibration took %.1f s)\n", secs);

    // ---- Per-option fit --------------------------------------------------------
    fs::create_directories(results_dir());
    {
        std::ofstream out(results_dir() / "heston_fit.csv");
        out << "T,strike,forward,type,market_mid,model_price,market_iv,model_iv,residual_vol_pts\n";
        const auto model = heston_model_prices(best.params, data);
        std::size_t i = 0;
        for (const auto& e : data.expiries) {
            for (const auto& o : e.options) {
                double model_iv = std::numeric_limits<double>::quiet_NaN();
                try {
                    model_iv = pricers::implied_vol(o.type, data.spot, Strike{o.strike}, data.r, Rate{e.carry_q}, Time{e.T}, model[i]);
                } catch (const std::domain_error&) {}
                out << e.T << ',' << o.strike << ',' << e.forward << ',' << (o.type == OptionType::Call ? "call" : "put") << ','
                    << o.mid << ',' << model[i] << ',' << o.market_iv << ',' << model_iv << ',' << 100.0 * (model_iv - o.market_iv) << '\n';
                ++i;
            }
        }
    }

    // ---- Multi-start: is the minimum unique? ------------------------------------
    std::printf("\nMulti-start (local L-BFGS from 20 random points in the parameter box):\n");
    {
        std::ofstream out(results_dir() / "multistart.csv");
        out << "v0,kappa,theta,xi,rho,rmse_vol_pts,start_v0,start_kappa,start_theta,start_xi,start_rho\n";
        std::mt19937_64 rng(2026);
        std::uniform_real_distribution<double> unif(0.0, 1.0);
        const auto& b = settings.bounds;
        for (int k = 0; k < 20; ++k) {
            double s[5];
            for (int j = 0; j < 5; ++j) s[j] = b.lower[j] + unif(rng) * (b.upper[j] - b.lower[j]);
            const models::HestonParams start{s[0], s[1], s[2], s[3], s[4]};
            const CalibrationResult r = calibrate_local(data, start, settings);
            const auto& p = r.params;
            out << p.v0 << ',' << p.kappa << ',' << p.theta << ',' << p.xi << ',' << p.rho << ',' << r.rmse_vol_points
                << ',' << s[0] << ',' << s[1] << ',' << s[2] << ',' << s[3] << ',' << s[4] << '\n';
            std::printf("  start %2d -> v0=%.4f kappa=%6.3f theta=%.4f xi=%.3f rho=%+.3f  RMSE %.3f\n", k, p.v0, p.kappa, p.theta, p.xi, p.rho, r.rmse_vol_points);
        }
    }

    // ---- Identifiability: fit ONE expiry at a time ------------------------------
    // A single maturity constrains the smile's shape at one horizon but says
    // little about how fast variance mean-reverts or where it reverts to, so
    // parameters that are well pinned by the full surface can wander here.
    std::printf("\nSingle-expiry fits (12 random starts each; parameter ranges among fits within 0.05 vol pts of that expiry's best):\n");
    {
        std::ofstream out(results_dir() / "single_expiry.csv");
        out << "T,v0,kappa,theta,xi,rho,rmse_vol_pts\n";
        std::mt19937_64 rng(7);
        std::uniform_real_distribution<double> unif(0.0, 1.0);
        const auto& b = settings.bounds;
        for (const auto& e : data.expiries) {
            CalibrationData one{data.spot, data.r, {e}};
            std::vector<CalibrationResult> fits;
            for (int k = 0; k < 12; ++k) {
                double s0[5];
                for (int j = 0; j < 5; ++j) s0[j] = b.lower[j] + unif(rng) * (b.upper[j] - b.lower[j]);
                fits.push_back(calibrate_local(one, {s0[0], s0[1], s0[2], s0[3], s0[4]}, settings));
            }
            double best_rmse = 1e9;
            for (const auto& f : fits) best_rmse = std::min(best_rmse, f.rmse_vol_points);
            double lo[5], hi[5];
            std::fill(lo, lo + 5, 1e9); std::fill(hi, hi + 5, -1e9);
            int n_good = 0;
            for (const auto& f : fits) {
                const auto& p = f.params;
                out << e.T << ',' << p.v0 << ',' << p.kappa << ',' << p.theta << ',' << p.xi << ',' << p.rho << ',' << f.rmse_vol_points << '\n';
                if (f.rmse_vol_points > best_rmse + 0.05) continue;
                ++n_good;
                const double v[5] = {p.v0, p.kappa, p.theta, p.xi, p.rho};
                for (int j = 0; j < 5; ++j) { lo[j] = std::min(lo[j], v[j]); hi[j] = std::max(hi[j], v[j]); }
            }
            std::printf("  T=%.3f best RMSE %.3f (%2d/12 fits): v0 [%.3f,%.3f] kappa [%.2f,%.2f] theta [%.3f,%.3f] xi [%.2f,%.2f] rho [%+.2f,%+.2f]\n",
                        e.T, best_rmse, n_good, lo[0], hi[0], lo[1], hi[1], lo[2], hi[2], lo[3], hi[3], lo[4], hi[4]);
        }
    }

    // ---- 2-D objective slices around the optimum -------------------------------
    // Windows are +-50% of each optimal value (+-0.25 for rho) so the picture
    // shows the local shape of the valley rather than the whole parameter box.
    {
        std::ofstream out(results_dir() / "slices.csv");
        out << "pair,x_name,y_name,x,y,rmse_vol_pts\n";
        const auto& b = settings.bounds;
        struct Pair { const char* name; int xi, yi; const char* xn; const char* yn; };
        const Pair pairs[] = {{"kappa_xi", 1, 3, "kappa", "xi"}, {"rho_xi", 4, 3, "rho", "xi"}, {"v0_theta", 0, 2, "v0", "theta"}};
        const double base[5] = {best.params.v0, best.params.kappa, best.params.theta, best.params.xi, best.params.rho};
        auto window = [&](int j, double frac) {
            const double half = j == 4 ? 0.25 : 0.5 * base[j];
            const double lo = std::max(b.lower[j], base[j] - half), hi = std::min(b.upper[j], base[j] + half);
            return lo + (hi - lo) * frac;
        };
        constexpr int G = 41;
        for (const auto& pr : pairs) {
            for (int a = 0; a < G; ++a) {
                for (int c = 0; c < G; ++c) {
                    double v[5] = {base[0], base[1], base[2], base[3], base[4]};
                    v[pr.xi] = window(pr.xi, static_cast<double>(a) / (G - 1));
                    v[pr.yi] = window(pr.yi, static_cast<double>(c) / (G - 1));
                    const double obj = heston_objective({v[0], v[1], v[2], v[3], v[4]}, data);
                    out << pr.name << ',' << pr.xn << ',' << pr.yn << ',' << v[pr.xi] << ',' << v[pr.yi] << ',' << 100 * std::sqrt(obj) << '\n';
                }
            }
        }
    }
    std::printf("\nWrote results to %s\n", results_dir().string().c_str());
    return 0;
}
