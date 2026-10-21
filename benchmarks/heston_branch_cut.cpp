// Dumps the data behind the "Little Heston Trap" figure.
//
// For several maturities it evaluates the Gil-Pelaez integrand
//     Re[ e^{-iu ln K} phi(u) / (i u) ]
// (the quantity whose area is the in-the-money probability P2) under BOTH
// Heston formulations, and the resulting probabilities. The output is CSV on
// stdout; python/plot_branch_cut.py turns it into docs/figures/heston_branch_cut.png.
//
// Row types:
//   integrand,T,u,original,little_trap
//   probability,T,original,little_trap
#include <cmath>
#include <cstdio>
#include <numbers>

#include "volsurface/math/complex_integration.hpp"
#include "volsurface/models/heston.hpp"
#include "volsurface/pricers/gil_pelaez.hpp"

using namespace volsurface;
using namespace volsurface::models;

int main() {
    // Feller-violating parameters (2*kappa*theta = 0.12 < xi^2 = 1), typical
    // of what equity calibrations produce, and a regime where the original
    // formulation visibly fails.
    const HestonParams params{0.04, 1.5, 0.04, 1.0, -0.9};
    const Spot S{100.0};
    const Rate r{0.0}, q{0.0};
    const double log_K = std::log(100.0);

    std::printf("# v0=%.2f kappa=%.2f theta=%.2f xi=%.2f rho=%.2f, S=K=100, r=q=0\n", params.v0, params.kappa,
                params.theta, params.xi, params.rho);

    for (const double T : {0.5, 1.0, 5.0, 10.0}) {
        const auto original = heston_characteristic_fn(params, S, r, q, Time{T}, HestonFormulation::Original);
        const auto trap = heston_characteristic_fn(params, S, r, q, Time{T}, HestonFormulation::LittleTrap);

        for (int i = 1; i <= 1600; ++i) {
            const double u = i * 0.025; // u in (0, 40]
            std::printf("integrand,%.1f,%.4f,%.10g,%.10g\n", T, u,
                        pricers::gil_pelaez_p2_integrand(original, log_K, u),
                        pricers::gil_pelaez_p2_integrand(trap, log_K, u));
        }

        auto probability = [&](const CharacteristicFn& phi) {
            auto f = [&](double u) { return pricers::gil_pelaez_p2_integrand(phi, log_K, u); };
            return 0.5 + math::integrate_composite(f, 0.0, 100.0, 100) / std::numbers::pi;
        };
        std::printf("probability,%.1f,%.10g,%.10g\n", T, probability(original), probability(trap));
    }
    return 0;
}
