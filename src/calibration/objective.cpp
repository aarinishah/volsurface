#include "volsurface/calibration/objective.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>

#include "volsurface/pricers/analytic.hpp"

namespace volsurface::calibration {

pricers::CarrMadanSettings calibration_fft_settings() {
    pricers::CarrMadanSettings s;
    s.alpha = 1.0; // milder damping than the default 1.5: needs fewer finite moments of S_T
    s.n = 2048; // worst-case error vs Gil-Pelaez ~0.03 vol pts (1024 gave ~0.07); see tests/test_calibration.cpp
    s.eta = 0.25;
    return s;
}

namespace {

double median(std::vector<double> v) {
    std::sort(v.begin(), v.end());
    const std::size_t n = v.size();
    return n % 2 == 1 ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

} // namespace

CalibrationData build_calibration_data(const market::OptionChain& chain, DataSettings settings) {
    CalibrationData data;
    data.spot = chain.spot();
    data.r = chain.risk_free_rate();
    const double S = chain.spot().value();
    const double r = chain.risk_free_rate().value();

    // Group quotes by expiry; within an expiry index mids by strike and side.
    struct Sides { double call = -1.0, put = -1.0; };
    std::map<Date, std::map<double, Sides>> by_expiry;
    for (const auto& q : chain.quotes()) {
        Sides& s = by_expiry[q.expiry][q.strike.value()];
        (q.type == OptionType::Call ? s.call : s.put) = q.mid();
    }

    for (const auto& [expiry, strikes] : by_expiry) {
        const double T = year_fraction_act365(chain.as_of(), expiry);
        if (T <= 0.0) continue;

        // Step 1: forward from put-call parity, C - P = (F - K) e^{-rT}
        // => F = (C - P) e^{rT} + K, taken as the median over near-ATM strikes.
        std::vector<double> forward_estimates;
        for (const auto& [K, s] : strikes) {
            if (s.call > 0.0 && s.put > 0.0 && std::abs(K / S - 1.0) <= settings.parity_band) {
                forward_estimates.push_back((s.call - s.put) * std::exp(r * T) + K);
            }
        }
        if (forward_estimates.size() < settings.min_strikes_for_forward) continue;

        ExpiryData e;
        e.T = T;
        e.forward = median(forward_estimates);
        e.carry_q = r - std::log(e.forward / S) / T;

        // Steps 2-3: keep OTM options, convert each to implied vol and vega.
        for (const auto& [K, s] : strikes) {
            const double moneyness = K / e.forward;
            if (moneyness < settings.min_moneyness || moneyness > settings.max_moneyness) continue;

            const OptionType type = K >= e.forward ? OptionType::Call : OptionType::Put;
            const double mid = type == OptionType::Call ? s.call : s.put;
            if (mid < settings.min_mid) continue;

            try {
                const double iv = pricers::implied_vol(type, chain.spot(), Strike{K}, chain.risk_free_rate(),
                                                        Rate{e.carry_q}, Time{T}, mid);
                const double vega = pricers::black_scholes_greeks(type, chain.spot(), Strike{K}, chain.risk_free_rate(),
                                                                   Rate{e.carry_q}, Vol{iv}, Time{T}).vega;
                if (vega > 1e-3) e.options.push_back({K, type, mid, iv, vega});
            } catch (const std::domain_error&) {
                // Quote violates no-arbitrage bounds at this forward: unusable, skip it.
            }
        }
        if (!e.options.empty()) data.expiries.push_back(std::move(e));
    }
    return data;
}

std::vector<double> heston_model_prices(const models::HestonParams& params, const CalibrationData& data,
                                        pricers::CarrMadanSettings fft) {
    const double S = data.spot.value();
    const double r = data.r.value();

    std::vector<double> prices;
    prices.reserve(data.num_options());

    for (const auto& e : data.expiries) {
        // Normalise: spot 1, strikes K/S. Prices are scaled back by S below.
        std::vector<double> rel_strikes;
        rel_strikes.reserve(e.options.size());
        for (const auto& o : e.options) rel_strikes.push_back(o.strike / S);

        const auto phi = models::heston_characteristic_fn(params, Spot{1.0}, data.r, Rate{e.carry_q}, Time{e.T});
        const std::vector<double> calls = pricers::carr_madan_call_prices(phi, data.r, Time{e.T}, rel_strikes, fft);

        const double disc_spot = std::exp(-e.carry_q * e.T);
        const double disc_r = std::exp(-r * e.T);
        for (std::size_t i = 0; i < e.options.size(); ++i) {
            double price = calls[i];
            if (e.options[i].type == OptionType::Put) {
                price = calls[i] - disc_spot + rel_strikes[i] * disc_r; // put-call parity at S = 1
            }
            prices.push_back(S * price);
        }
    }
    return prices;
}

std::vector<double> heston_residuals(const models::HestonParams& params, const CalibrationData& data,
                                     pricers::CarrMadanSettings fft) {
    const std::vector<double> model = heston_model_prices(params, data, fft);
    std::vector<double> res;
    res.reserve(model.size());
    std::size_t i = 0;
    for (const auto& e : data.expiries) {
        for (const auto& o : e.options) {
            res.push_back((model[i++] - o.mid) / o.vega);
        }
    }
    return res;
}

double heston_objective(const models::HestonParams& params, const CalibrationData& data,
                        pricers::CarrMadanSettings fft) {
    constexpr double kPenalty = 1e3;
    try {
        const std::vector<double> res = heston_residuals(params, data, fft);
        double sum = 0.0;
        for (const double x : res) {
            if (!std::isfinite(x)) return kPenalty;
            sum += x * x;
        }
        return std::min(sum / static_cast<double>(res.size()), kPenalty);
    } catch (const std::out_of_range&) {
        return kPenalty;
    }
}

} // namespace volsurface::calibration
