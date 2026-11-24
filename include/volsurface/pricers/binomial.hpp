#pragma once

#include "volsurface/core/types.hpp"

namespace volsurface::pricers {

enum class ExerciseStyle { European, American };

// Cox-Ross-Rubinstein binomial tree. Each step the stock moves up by
// u = e^{sigma sqrt(dt)} or down by d = 1/u, with the risk-neutral up-probability
// p = (e^{(r-q) dt} - d) / (u - d) chosen so the stock's expected growth is
// e^{(r-q) dt}. Working backwards from maturity, a European option's value at
// each node is the discounted expectation of its two children; an AMERICAN
// option also compares that "continuation value" with exercising right now and
// keeps the larger. That comparison is exactly the optimal-stopping problem
// Longstaff-Schwartz solves by regression, so the tree is the natural
// independent benchmark: it is deterministic, has no sampling error, and
// converges to the true American price as steps grows.
//
// Convergence is O(1/steps) but with a small oscillation depending on where
// the strike falls between tree nodes, so use many steps (>= 10,000) for a
// benchmark and compare steps / steps+1 to see the residual error.
//
// exercise_every = k restricts American exercise to every k-th step (and never
// at time 0), turning the American option into a BERMUDAN one on that grid.
// Choosing k so the exercise dates match a Monte Carlo grid (e.g. 50 per year)
// gives a benchmark for LSM that has the same exercise opportunities, which
// separates LSM's regression error from the time-discretisation gap between
// Bermudan and continuously-exercisable American prices.
double binomial_price(OptionType type, ExerciseStyle style, Spot S, Strike K, Rate r, Rate q, Vol sigma, Time T,
                      int steps, int exercise_every = 1);

} // namespace volsurface::pricers
