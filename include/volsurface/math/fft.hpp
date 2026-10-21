#pragma once

#include <cmath>
#include <complex>
#include <numbers>
#include <stdexcept>
#include <utility>
#include <vector>

namespace volsurface::math {

// In-place radix-2 Cooley-Tukey FFT computing
//     X[m] = sum_{j=0}^{N-1} x[j] * exp(-2 pi i j m / N).
// A naive evaluation of that sum for all m costs O(N^2); the FFT exploits
// the symmetry of the roots of unity (split into even/odd j, recurse) to get
// O(N log N). Carr-Madan uses it to price a whole grid of strikes at once.
// N must be a power of two.
inline void fft(std::vector<std::complex<double>>& x) {
    const std::size_t n = x.size();
    if (n == 0 || (n & (n - 1)) != 0) {
        throw std::invalid_argument("fft: size must be a power of two");
    }

    // Bit-reversal permutation: reorders the input so the in-place
    // butterfly stages below combine the right pairs.
    for (std::size_t i = 1, j = 0; i < n; ++i) {
        std::size_t bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) std::swap(x[i], x[j]);
    }

    // Butterfly stages: combine length-`len/2` transforms into length-`len` ones.
    for (std::size_t len = 2; len <= n; len <<= 1) {
        const double angle = -2.0 * std::numbers::pi / static_cast<double>(len);
        const std::complex<double> w_len(std::cos(angle), std::sin(angle));
        for (std::size_t i = 0; i < n; i += len) {
            std::complex<double> w(1.0, 0.0);
            for (std::size_t k = 0; k < len / 2; ++k) {
                const std::complex<double> even = x[i + k];
                const std::complex<double> odd = x[i + k + len / 2] * w;
                x[i + k] = even + odd;
                x[i + k + len / 2] = even - odd;
                w *= w_len;
            }
        }
    }
}

} // namespace volsurface::math
