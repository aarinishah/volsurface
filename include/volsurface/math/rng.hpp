#pragma once

#include <cstdint>
#include <random>

namespace volsurface::math {

// Thin wrapper around the C++ standard library's Mersenne Twister engine.
// MT19937-64 isn't cryptographically secure, but it has a huge period
// (2^19937 - 1) and is the standard general-purpose choice for Monte Carlo
// work -- good statistical quality, fully reproducible from a seed (which
// matters: every test and benchmark below fixes a seed so results are
// deterministic and re-runnable).
class NormalRng {
public:
    explicit NormalRng(std::uint64_t seed) : engine_(seed) {}

    // One draw from a standard normal distribution, Z ~ N(0, 1).
    double next() { return dist_(engine_); }

private:
    std::mt19937_64 engine_;
    std::normal_distribution<double> dist_{0.0, 1.0};
};

} // namespace volsurface::math
