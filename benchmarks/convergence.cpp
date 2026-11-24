// Measures convergence rates empirically (build spec section 4.4):
//
//   1. Monte Carlo sampling error vs number of paths N         expected log-log slope -0.5
//   2. Heston Euler discretisation bias vs number of steps     expected log-log slope -1.0
//
// Output (stdout, CSV-ish, consumed by python/plot_convergence.py):
//   mc,N,rmse
//   euler,steps,bias,std_error
//
// Not measured here: finite-difference schemes (explicit Euler stability bound,
// Crank-Nicolson second-order) are not implemented in this project.
#include <cmath>
#include <cstdio>
#include <vector>

#include "volsurface/models/heston.hpp"
#include "volsurface/pricers/analytic.hpp"
#include "volsurface/pricers/gil_pelaez.hpp"
#include "volsurface/pricers/monte_carlo.hpp"

using namespace volsurface;
using namespace volsurface::pricers;

int main() {
    // ---- 1. Plain Monte Carlo error vs N (GBM European call, exact analytic reference) ----
    // One run's error is itself random, so for each N we repeat with 100 independent seeds and
    // report the ROOT-MEAN-SQUARE error, which is a stable estimate of the typical error ~ sigma/sqrt(N).
    {
        const Spot S{100.0};
        const Strike K{100.0};
        const Rate r{0.05}, q{0.0};
        const Vol sigma{0.20};
        const Time T{1.0};
        const double exact = black_scholes_price(OptionType::Call, S, K, r, q, sigma, T);
        for (const std::size_t n : {1000u, 3000u, 10000u, 30000u, 100000u, 300000u, 1000000u}) {
            const int runs = 100;
            double sum_sq = 0.0;
            for (int i = 0; i < runs; ++i) {
                const auto res = monte_carlo_price_european(OptionType::Call, S, K, r, q, sigma, T, n, 5000u + static_cast<unsigned>(i));
                sum_sq += (res.price - exact) * (res.price - exact);
            }
            std::printf("mc,%zu,%.8g\n", n, std::sqrt(sum_sq / runs));
        }
    }

    // ---- 2. Euler bias vs number of steps (Heston, Feller violated so the bias is large) ----
    // bias = MC price - Fourier price. It is only measurable while it exceeds the
    // sampling error, hence the large path count; the plotting script fits the
    // slope only over points where |bias| is several standard errors.
    {
        const models::HestonParams p{0.04, 1.0, 0.04, 0.8, -0.7};
        const Spot S{100.0};
        const Strike K{100.0};
        const Rate r{0.05}, q{0.0};
        const Time T{1.0};
        const double fourier = gil_pelaez_call_price(models::heston_characteristic_fn(p, S, r, q, T), S, K, r, q, T);
        for (const int steps : {2, 4, 8, 16, 32, 64, 128}) {
            const auto mc = monte_carlo_price_heston(OptionType::Call, p, S, K, r, q, T, 1'000'000, steps, 31337,
                                                      VarianceReduction{true, true});
            std::printf("euler,%d,%.8g,%.8g\n", steps, mc.price - fourier, mc.std_error);
        }
    }
    return 0;
}
