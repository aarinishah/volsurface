#include "volsurface/pricers/binomial.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace volsurface::pricers {

double binomial_price(OptionType type, ExerciseStyle style, Spot S_, Strike K_, Rate r_, Rate q_, Vol sigma_, Time T_,
                      int steps, int exercise_every) {
    const double S = S_.value(), K = K_.value(), r = r_.value(), q = q_.value(), sigma = sigma_.value(), T = T_.value();
    const double dt = T / steps;
    const double up = std::exp(sigma * std::sqrt(dt));
    const double down = 1.0 / up;
    const double p = (std::exp((r - q) * dt) - down) / (up - down);
    const double disc = std::exp(-r * dt);

    auto payoff = [&](double s) { return type == OptionType::Call ? std::max(s - K, 0.0) : std::max(K - s, 0.0); };

    // Node j at time step i has stock price S * up^(2j - i). Build the terminal
    // layer (i = steps) first, then fold backwards one layer at a time. Moving
    // back one layer keeps j fixed and lowers i by one, which multiplies the
    // stock price by `up`, so we carry the price layer along instead of
    // recomputing powers at every node (that would be O(steps^2) calls to pow).
    std::vector<double> value(static_cast<std::size_t>(steps) + 1);
    std::vector<double> stock(static_cast<std::size_t>(steps) + 1);
    for (int j = 0; j <= steps; ++j) {
        stock[static_cast<std::size_t>(j)] = S * std::pow(up, 2 * j - steps);
        value[static_cast<std::size_t>(j)] = payoff(stock[static_cast<std::size_t>(j)]);
    }

    for (int i = steps - 1; i >= 0; --i) {
        for (int j = 0; j <= i; ++j) {
            const std::size_t idx = static_cast<std::size_t>(j);
            stock[idx] *= up; // now the price at node (i, j)
            double v = disc * (p * value[idx + 1] + (1.0 - p) * value[idx]);
            if (style == ExerciseStyle::American && (exercise_every == 1 || (i > 0 && i % exercise_every == 0))) {
                v = std::max(v, payoff(stock[idx]));
            }
            value[idx] = v;
        }
    }
    return value[0];
}

} // namespace volsurface::pricers
