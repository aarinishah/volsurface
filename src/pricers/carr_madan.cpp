#include "volsurface/pricers/carr_madan.hpp"

#include <cmath>
#include <complex>
#include <numbers>
#include <stdexcept>

#include "volsurface/math/fft.hpp"

namespace volsurface::pricers {

namespace {

const std::complex<double> kI(0.0, 1.0);

// 4-point Lagrange (cubic) interpolation of y at x, using the nodes
// x0 + (idx-1)h ... x0 + (idx+2)h. Linear interpolation would be too coarse:
// the call price is strongly curved in log-strike, and the interpolation
// error of a linear rule (~ h^2 * C'' / 8) is larger than the 1e-6 accuracy
// we validate against. Cubic reduces it to O(h^4).
double cubic_interpolate(const std::vector<double>& y, double x0, double h, double x) {
    const double pos = (x - x0) / h;
    long idx = static_cast<long>(std::floor(pos));
    if (idx < 1) idx = 1;
    if (idx > static_cast<long>(y.size()) - 3) idx = static_cast<long>(y.size()) - 3;
    const double t = pos - static_cast<double>(idx);

    const double ym1 = y[static_cast<std::size_t>(idx - 1)];
    const double y0 = y[static_cast<std::size_t>(idx)];
    const double y1 = y[static_cast<std::size_t>(idx + 1)];
    const double y2 = y[static_cast<std::size_t>(idx + 2)];

    return ym1 * (-t * (t - 1.0) * (t - 2.0) / 6.0) +
           y0 * ((t + 1.0) * (t - 1.0) * (t - 2.0) / 2.0) +
           y1 * (-(t + 1.0) * t * (t - 2.0) / 2.0) +
           y2 * ((t + 1.0) * t * (t - 1.0) / 6.0);
}

} // namespace

std::vector<double> carr_madan_call_prices(const models::CharacteristicFn& phi, Rate r_, Time T_,
                                           const std::vector<double>& strikes, CarrMadanSettings s) {
    const double r = r_.value(), T = T_.value();
    const double alpha = s.alpha;
    const std::size_t N = static_cast<std::size_t>(s.n);

    // Duality between the two grids: the frequency spacing eta and the
    // log-strike spacing lambda are tied by eta * lambda = 2 pi / N. Making
    // the frequency grid finer (small eta) widens the strike range, and vice
    // versa. b is half the log-strike range; the grid is k_u = -b + lambda * u.
    const double lambda = 2.0 * std::numbers::pi / (static_cast<double>(N) * s.eta);
    const double b = 0.5 * static_cast<double>(N) * lambda;

    std::vector<std::complex<double>> x(N);
    for (std::size_t j = 0; j < N; ++j) {
        const double nu = static_cast<double>(j) * s.eta;

        const std::complex<double> psi = std::exp(-r * T) * phi(nu - (alpha + 1.0) * kI) /
                                          (alpha * alpha + alpha - nu * nu + kI * (2.0 * alpha + 1.0) * nu);

        // Simpson weights 1, 4, 2, 4, 2, ..., scaled by eta/3. (The first point
        // gets 1 rather than 2 because j = 0 is an endpoint, not an interior point.)
        const double simpson = (3.0 + ((j + 1) % 2 == 0 ? 1.0 : -1.0) - (j == 0 ? 1.0 : 0.0)) / 3.0;

        // e^{i b nu_j} shifts the output log-strike grid to start at -b.
        x[j] = std::exp(kI * b * nu) * psi * simpson * s.eta;
    }

    math::fft(x);

    std::vector<double> grid_prices(N);
    for (std::size_t u = 0; u < N; ++u) {
        const double k = -b + lambda * static_cast<double>(u);
        grid_prices[u] = std::exp(-alpha * k) / std::numbers::pi * std::real(x[u]);
    }

    std::vector<double> prices;
    prices.reserve(strikes.size());
    for (const double K : strikes) {
        const double k = std::log(K);
        if (k < -b + 2.0 * lambda || k > b - 3.0 * lambda) {
            throw std::out_of_range("carr_madan_call_prices: strike outside the FFT log-strike grid; decrease eta");
        }
        prices.push_back(cubic_interpolate(grid_prices, -b, lambda, k));
    }
    return prices;
}

double carr_madan_call_price(const models::CharacteristicFn& phi, Strike K, Rate r, Time T, CarrMadanSettings s) {
    return carr_madan_call_prices(phi, r, T, {K.value()}, s).front();
}

} // namespace volsurface::pricers
