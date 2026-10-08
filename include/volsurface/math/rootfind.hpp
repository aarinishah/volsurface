#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace volsurface::math {

// Brent's method: a derivative-free root finder that combines bisection
// (slow but guaranteed to converge) with secant / inverse-quadratic
// interpolation (fast once close to the root, but can misbehave far from
// it). It always falls back to bisection when interpolation would step
// outside the current bracket, so it inherits bisection's guarantee while
// usually converging much faster. This is the classic "zbrent" algorithm
// (Numerical Recipes ch. 9.3 / Brent 1973), rewritten here to take any
// callable `f` instead of a raw function pointer.
//
// Preconditions: f(a) and f(b) must have opposite signs -- i.e. the caller
// must already know a root lies somewhere in [a, b]. We use this below for
// implied-vol inversion, where the bracket is "0% to 500% annualized vol".
template <typename F>
double brent_root(F f, double a, double b, double tol = 1e-12, int max_iter = 100) {
    double fa = f(a);
    double fb = f(b);
    if (fa * fb > 0.0) {
        throw std::invalid_argument("brent_root: f(a) and f(b) must have opposite signs");
    }

    // Convention used throughout: b is always the current best estimate
    // (the one with the smaller |f|); c is the previous value of b, kept
    // around so we always have three points available for the quadratic fit.
    if (std::abs(fa) < std::abs(fb)) {
        std::swap(a, b);
        std::swap(fa, fb);
    }

    double c = a, fc = fa;
    double d = b - a; // most recent step
    double e = d;      // step before that

    for (int iter = 0; iter < max_iter; ++iter) {
        if (fb == 0.0 || std::abs(b - a) < tol) {
            return b;
        }

        if (std::abs(fa) < std::abs(fb)) {
            a = b;
            b = c;
            c = a;
            fa = fb;
            fb = fc;
            fc = fa;
        }

        const double tol1 = 2.0 * std::numeric_limits<double>::epsilon() * std::abs(b) + 0.5 * tol;
        const double xm = 0.5 * (c - b);

        if (std::abs(xm) <= tol1 || fb == 0.0) {
            return b;
        }

        if (std::abs(e) >= tol1 && std::abs(fa) > std::abs(fb)) {
            // Close enough to try interpolation: secant if this is only our
            // second point (a == c), inverse quadratic if we have three.
            double p, q;
            const double s = fb / fa;
            if (a == c) {
                p = 2.0 * xm * s;
                q = 1.0 - s;
            } else {
                const double q1 = fa / fc, r1 = fb / fc;
                p = s * (2.0 * xm * q1 * (q1 - r1) - (b - a) * (r1 - 1.0));
                q = (q1 - 1.0) * (r1 - 1.0) * (s - 1.0);
            }
            if (p > 0.0) {
                q = -q;
            }
            p = std::abs(p);

            const double min1 = 3.0 * xm * q - std::abs(tol1 * q);
            const double min2 = std::abs(e * q);
            if (2.0 * p < std::min(min1, min2)) {
                // Interpolated step lands safely inside the bracket -- use it.
                e = d;
                d = p / q;
            } else {
                // Interpolation would overshoot -- bisect instead.
                d = xm;
                e = d;
            }
        } else {
            // Bracket isn't shrinking fast enough to trust interpolation yet.
            d = xm;
            e = d;
        }

        a = b;
        fa = fb;
        b += (std::abs(d) > tol1) ? d : (xm > 0.0 ? tol1 : -tol1);
        fb = f(b);

        if ((fb > 0.0) == (fc > 0.0)) {
            // b moved to the same side as c -- re-anchor c at the old a so
            // [b, c] (or [c, b]) still brackets the root.
            c = a;
            fc = fa;
            e = d = b - a;
        }
    }

    return b; // Ran out of iterations; b is the best estimate we found.
}

} // namespace volsurface::math
