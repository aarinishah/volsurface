// Longstaff-Schwartz validation study on the Longstaff & Schwartz (2001) Table 1
// parameter grid: American puts with K = 40, r = 6%, no dividends, over
// S in {36,...,44}, sigma in {0.2, 0.4}, T in {1, 2}.
//
// For each case it prints and writes (data/results/lsm_table1.csv):
//   - the American price from a 20,000-step binomial tree (the benchmark)
//   - the Bermudan price on LSM's own exercise grid (the tree restricted to those dates)
//   - the European price (Black-Scholes)
//   - LSM in-sample and out-of-sample estimates with standard errors
// followed by a basis-function sensitivity study (data/results/lsm_basis.csv).
//
// The paper's own columns are NOT included: they must be transcribed from the
// published table, not recalled, and that has not been done yet.
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>

#include "volsurface/pricers/analytic.hpp"
#include "volsurface/pricers/binomial.hpp"
#include "volsurface/pricers/lsm.hpp"

using namespace volsurface;
using namespace volsurface::pricers;

int main() {
    const std::filesystem::path out_dir = std::filesystem::path(VOLSURFACE_SOURCE_DIR) / "data" / "results";
    std::filesystem::create_directories(out_dir);

    constexpr Strike K{40.0};
    constexpr Rate r{0.06}, q{0.0};
    LsmSettings cfg; // defaults: 100,000 paths (antithetic), 50 dates/yr, weighted Laguerre, 3 basis functions

    std::printf("LSM setup: %zu paths (antithetic=%d), %d exercise dates/yr, basis degree %d (%d functions), K=40, r=6%%\n\n",
                cfg.num_paths, cfg.antithetic, cfg.steps_per_year, cfg.basis_degree, cfg.basis_degree + 1);
    std::printf("%3s %5s %3s | %8s %9s %8s | %8s %6s | %8s %6s | %s\n", "S", "sigma", "T", "American", "Bermudan", "Europ.",
                "LSM in", "se", "LSM oos", "se", "(oos - Bermudan)/se");

    std::ofstream csv(out_dir / "lsm_table1.csv");
    csv << "S,sigma,T,american,bermudan,european,lsm_in_sample,lsm_in_se,lsm_oos,lsm_oos_se\n";

    int below_american = 0, within_3se_of_bermudan = 0, cases = 0;
    for (const double sigma : {0.2, 0.4}) {
        for (const double T : {1.0, 2.0}) {
            for (const double S : {36.0, 38.0, 40.0, 42.0, 44.0}) {
                const int dates = static_cast<int>(std::lround(cfg.steps_per_year * T));
                const double american = binomial_price(OptionType::Put, ExerciseStyle::American, Spot{S}, K, r, q, Vol{sigma}, Time{T}, 20000);
                const double bermudan = binomial_price(OptionType::Put, ExerciseStyle::American, Spot{S}, K, r, q, Vol{sigma}, Time{T},
                                                        dates * 200, /*exercise_every=*/200);
                const double european = black_scholes_price(OptionType::Put, Spot{S}, K, r, q, Vol{sigma}, Time{T});
                const auto lsm = lsm_price_american(OptionType::Put, Spot{S}, K, r, q, Vol{sigma}, Time{T}, cfg);

                const double z = (lsm.out_of_sample_price - bermudan) / lsm.out_of_sample_std_error;
                std::printf("%3.0f %5.2f %3.0f | %8.4f %9.4f %8.4f | %8.4f %6.4f | %8.4f %6.4f | %+5.2f\n", S, sigma, T, american,
                            bermudan, european, lsm.price, lsm.std_error, lsm.out_of_sample_price, lsm.out_of_sample_std_error, z);
                csv << S << ',' << sigma << ',' << T << ',' << american << ',' << bermudan << ',' << european << ',' << lsm.price
                    << ',' << lsm.std_error << ',' << lsm.out_of_sample_price << ',' << lsm.out_of_sample_std_error << '\n';

                ++cases;
                if (lsm.out_of_sample_price <= american + 3.0 * lsm.out_of_sample_std_error) ++below_american;
                if (std::abs(z) < 3.0) ++within_3se_of_bermudan;
            }
        }
    }
    std::printf("\nOut-of-sample LSM <= American (+3 se) in %d/%d cases; within 3 se of the Bermudan benchmark in %d/%d.\n",
                below_american, cases, within_3se_of_bermudan, cases);

    // ---- Basis-function sensitivity ---------------------------------------------------
    // Same paths, same seed, only the regression basis changes, at three cases that
    // stress it: near the money / long maturity / high vol.
    std::printf("\nBasis sensitivity (out-of-sample price; Bermudan benchmark in the last column):\n");
    std::printf("%-22s %-9s %-9s %-9s %-9s | %s\n", "case", "Lag d=2", "Lag d=3", "Lag d=4", "Poly d=2", "Bermudan");
    std::ofstream basis_csv(out_dir / "lsm_basis.csv");
    basis_csv << "S,sigma,T,basis,degree,oos_price,oos_se,bermudan\n";
    struct Case { double S, sigma, T; };
    for (const Case c : {Case{36, 0.2, 1}, Case{40, 0.4, 2}, Case{44, 0.2, 2}}) {
        const int dates = static_cast<int>(std::lround(cfg.steps_per_year * c.T));
        const double bermudan = binomial_price(OptionType::Put, ExerciseStyle::American, Spot{c.S}, K, r, q, Vol{c.sigma}, Time{c.T},
                                                dates * 200, 200);
        char label[64];
        std::snprintf(label, sizeof label, "S=%.0f sig=%.1f T=%.0f", c.S, c.sigma, c.T);
        std::printf("%-22s", label);
        struct Variant { BasisType basis; int degree; const char* name; };
        for (const Variant v : {Variant{BasisType::WeightedLaguerre, 2, "laguerre"}, Variant{BasisType::WeightedLaguerre, 3, "laguerre"},
                                Variant{BasisType::WeightedLaguerre, 4, "laguerre"}, Variant{BasisType::Polynomial, 2, "polynomial"}}) {
            LsmSettings s = cfg;
            s.basis = v.basis;
            s.basis_degree = v.degree;
            const auto lsm = lsm_price_american(OptionType::Put, Spot{c.S}, K, r, q, Vol{c.sigma}, Time{c.T}, s);
            std::printf(" %-9.4f", lsm.out_of_sample_price);
            basis_csv << c.S << ',' << c.sigma << ',' << c.T << ',' << v.name << ',' << v.degree << ',' << lsm.out_of_sample_price << ','
                      << lsm.out_of_sample_std_error << ',' << bermudan << '\n';
        }
        std::printf(" | %.4f\n", bermudan);
    }
    return 0;
}
