// Measures how much each variance-reduction technique actually shrinks the
// Monte Carlo price estimator's variance, at a fixed simulation budget.
//
// Rather than trusting the single-run "sample variance / N" formula, this
// runs the whole pricing num_runs times independently (distinct seeds) and
// looks at the spread across the resulting point estimates directly -- the
// same "measure it two independent ways and see if they agree" discipline
// used for cross-validating the Heston pricer later in this project.
#include <cstddef>
#include <cstdio>
#include <vector>

#include "volsurface/pricers/monte_carlo.hpp"

using namespace volsurface;
using namespace volsurface::pricers;

namespace {

double sample_variance(const std::vector<double>& x) {
    const double n = static_cast<double>(x.size());
    double mean = 0.0;
    for (double v : x) mean += v;
    mean /= n;

    double var = 0.0;
    for (double v : x) var += (v - mean) * (v - mean);
    return var / (n - 1.0);
}

// Runs num_runs independent Monte Carlo pricings, each with num_paths draws
// and its own seed, and returns the variance across the resulting price
// estimates -- an empirical estimate of Var(the estimator itself).
double estimator_variance(OptionType type, Spot S, Strike K, Rate r, Rate q, Vol sigma, Time T,
                           std::size_t num_paths, int num_runs, VarianceReduction vr) {
    std::vector<double> estimates;
    estimates.reserve(static_cast<std::size_t>(num_runs));
    for (int run = 0; run < num_runs; ++run) {
        const auto result = monte_carlo_price_european(
            type, S, K, r, q, sigma, T, num_paths, /*seed=*/1000u + static_cast<std::uint64_t>(run), vr);
        estimates.push_back(result.price);
    }
    return sample_variance(estimates);
}

void report(const char* label, Spot S, Strike K, Rate r, Rate q, Vol sigma, Time T,
            std::size_t num_paths, int num_runs) {
    std::printf("\n=== %s (S=%.0f, K=%.0f) ===\n", label, S.value(), K.value());

    const double var_plain =
        estimator_variance(OptionType::Call, S, K, r, q, sigma, T, num_paths, num_runs, {false, false});
    const double var_antithetic =
        estimator_variance(OptionType::Call, S, K, r, q, sigma, T, num_paths, num_runs, {true, false});
    const double var_control =
        estimator_variance(OptionType::Call, S, K, r, q, sigma, T, num_paths, num_runs, {false, true});
    const double var_both =
        estimator_variance(OptionType::Call, S, K, r, q, sigma, T, num_paths, num_runs, {true, true});

    std::printf("Plain MC variance:        %.6e\n", var_plain);
    std::printf("Antithetic variance:      %.6e  (reduction factor %.2fx)\n", var_antithetic,
                var_plain / var_antithetic);
    std::printf("Control variate variance: %.6e  (reduction factor %.2fx)\n", var_control,
                var_plain / var_control);
    std::printf("Combined variance:        %.6e  (reduction factor %.2fx)\n", var_both,
                var_plain / var_both);
}

} // namespace

int main() {
    constexpr Rate r{0.05};
    constexpr Rate q{0.0};
    constexpr Vol sigma{0.20};
    constexpr Time T{1.0};
    constexpr std::size_t num_paths = 200'000;
    constexpr int num_runs = 100;

    std::printf("Variance reduction benchmark: %zu paths/run, %d independent runs/technique.\n",
                num_paths, num_runs);

    // ATM: matches the §4.1 reference parameters -- payoff is well-
    // correlated with the terminal stock price, so the control variate
    // should help a lot here.
    report("ATM call", Spot{100.0}, Strike{100.0}, r, q, sigma, T, num_paths, num_runs);

    // Deep OTM: the payoff is almost always zero, so it barely correlates
    // with the terminal stock price -- the control variate should help far
    // less. This is the honest degradation the build spec (§4.5) asks for,
    // not something to paper over.
    report("Deep OTM call", Spot{100.0}, Strike{160.0}, r, q, sigma, T, num_paths, num_runs);

    return 0;
}
