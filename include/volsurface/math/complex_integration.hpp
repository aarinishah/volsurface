#pragma once

#include <cmath>
#include <numbers>
#include <vector>

namespace volsurface::math {

struct GaussLegendreRule {
    std::vector<double> nodes;   // points in [-1, 1]
    std::vector<double> weights;
};

// n-point Gauss-Legendre rule on [-1, 1]. The nodes are the roots of the
// Legendre polynomial P_n; an n-point rule integrates polynomials up to
// degree 2n-1 EXACTLY, which is why it converges so fast for smooth
// integrands like the Heston one. We find the roots by Newton's method
// starting from a good initial guess (the classic Numerical Recipes "gauleg").
inline GaussLegendreRule gauss_legendre(int n) {
    GaussLegendreRule rule;
    rule.nodes.assign(static_cast<std::size_t>(n), 0.0);
    rule.weights.assign(static_cast<std::size_t>(n), 0.0);

    for (int i = 0; i < (n + 1) / 2; ++i) {
        double z = std::cos(std::numbers::pi * (i + 0.75) / (n + 0.5)); // initial guess
        double pp = 0.0;
        for (int iter = 0; iter < 100; ++iter) {
            // Evaluate P_n(z) by the three-term recurrence; p1 ends as P_n, p2 as P_{n-1}.
            double p1 = 1.0, p2 = 0.0;
            for (int j = 0; j < n; ++j) {
                const double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j + 1.0) * z * p2 - j * p3) / (j + 1.0);
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0); // P_n'(z)
            const double z_prev = z;
            z = z_prev - p1 / pp;                   // Newton step
            if (std::abs(z - z_prev) < 1e-15) break;
        }
        rule.nodes[static_cast<std::size_t>(i)] = -z;
        rule.nodes[static_cast<std::size_t>(n - 1 - i)] = z;
        const double w = 2.0 / ((1.0 - z * z) * pp * pp);
        rule.weights[static_cast<std::size_t>(i)] = w;
        rule.weights[static_cast<std::size_t>(n - 1 - i)] = w;
    }
    return rule;
}

// Integrates a real-valued f over [a, b] by splitting into equal panels and
// applying an n-point Gauss-Legendre rule on each. Panels matter because the
// Fourier integrands oscillate; a single high-order rule over a wide interval
// would waste accuracy, whereas many small panels resolve the oscillation.
template <typename F>
double integrate_composite(F f, double a, double b, int panels, int nodes_per_panel = 16) {
    const GaussLegendreRule rule = gauss_legendre(nodes_per_panel);
    const double width = (b - a) / panels;
    double total = 0.0;
    for (int p = 0; p < panels; ++p) {
        const double mid = a + (p + 0.5) * width;
        const double half = 0.5 * width;
        for (std::size_t i = 0; i < rule.nodes.size(); ++i) {
            total += rule.weights[i] * half * f(mid + half * rule.nodes[i]);
        }
    }
    return total;
}

} // namespace volsurface::math
