# volsurface

A C++20 options pricing and calibration engine: Black-Scholes analytic pricing today, building toward Heston calibration to real option chains and Longstaff-Schwartz American exercise. See [Roadmap](#roadmap) for what's implemented versus planned.

## Results (Black-Scholes, current milestone)

Reference case: `S = K = 100, r = 5%, q = 0%, sigma = 20%, T = 1y` (`d1 = 0.35`, `d2 = 0.15`).

| Quantity | Computed | Reference | Tolerance |
|---|---|---|---|
| Call price | 10.450584 | 10.450584 | 1e-6 |
| Put price | 5.573526 | 5.573526 | 1e-6 |
| Delta (call) | 0.636831 | 0.636831 | 1e-6 |
| Gamma | 0.018762 | 0.018762 | 1e-6 |
| Vega (per 1.00 vol) | 37.524035 | 37.524035 | 1e-6 |
| Rho (call, per 1.00) | 53.232482 | 53.232482 | 1e-5 |

Also verified: put-call parity to 1e-10, deep ITM/OTM limits, Delta bounded in `[0, 1]`, Gamma/Vega strictly positive across a strike ladder, and central-difference `dC/dsigma` agreeing with analytic Vega to 1e-4. Full suite: 30 assertions across 5 test cases, all passing.

This validation table is deliberately literal — every number above is a unit test in [tests/test_analytic.cpp](tests/test_analytic.cpp), not a claim in prose.

## Results (Monte Carlo + variance reduction)

The Monte Carlo engine prices the same GBM dynamics as the analytic pricer above and is validated by convergence to it, not by a second copy of the closed-form numbers. Across 500,000 paths and every combination of antithetic variates / control variate, the MC price lands within a few standard errors of the analytic price (see [tests/test_monte_carlo.cpp](tests/test_monte_carlo.cpp)).

Measured variance reduction (200,000 paths/run, 100 independent runs/technique — [benchmarks/variance_reduction.cpp](benchmarks/variance_reduction.cpp)):

| Case | Antithetic | Control variate | Combined |
|---|---|---|---|
| ATM call (S=K=100) | 1.83x | 6.52x | 29.59x |
| Deep OTM call (S=100, K=160) | 1.07x | 1.10x | 1.51x |

The control variate (the discounted terminal stock price, whose true mean is known analytically) helps a lot ATM and almost not at all deep OTM — that's expected, not a bug: a control variate only helps to the extent it's correlated with the payoff, and a deep-OTM call payoff is zero on the overwhelming majority of paths, so it barely correlates with the stock price at all. Quantifying that degradation, rather than only reporting the flattering ATM number, is the point of running both cases.

## Results (Heston characteristic function + Fourier pricing)

![Heston branch cut](docs/figures/heston_branch_cut.png)

The original Heston (1993) characteristic function contains `exp(+dT)` inside a complex logarithm. At long maturities the argument of that log winds around the origin, the principal branch jumps by `2πi`, and the integrand becomes discontinuous (red above) — the in-the-money probability comes out as 0.876 instead of 0.597 at T=5 for the parameters shown. The "Little Heston Trap" form (Albrecher et al., 2007) uses `exp(-dT)` and stays smooth. The failure is parameter-dependent: for mild parameters (Kahl-Jäckel, Feller satisfied) the two forms differ by only ~1e-4 even at T=10, so the bug can hide until a calibration wanders into the bad region.

Validation so far (see [tests/test_heston.cpp](tests/test_heston.cpp)):

| Check | Result |
|---|---|
| Gil-Pelaez integral vs Black-Scholes (from its characteristic function) | agrees to 1e-8 |
| Carr-Madan FFT vs Black-Scholes | agrees to 1e-6 |
| Heston → Black-Scholes as ξ → 0 (v0 = θ = σ²) | error 5.6e-5 at ξ=1e-4, shrinking linearly with ξ |
| Gil-Pelaez vs Carr-Madan on Heston (25 strike/maturity pairs) | worst gap 7e-7 |

Honest limitation: the two Fourier pricers share one characteristic function, so their agreement checks the integration/FFT code, not the Heston formula itself at ξ > 0. That check is the Monte Carlo cross-validation, which is not built yet.

## Results (real option chain)

`python/fetch_chain.py` pulls a real, live SPY chain via `yfinance` (spot, a ^IRX-based risk-free rate, and quotes across five expiries from ~1 month to ~1 year out) and caches it under `data/chains/`. The C++ `OptionChain::filter_liquid` then separates real market noise from tradeable quotes:

| | Count |
|---|---|
| Raw quotes (5 expiries, calls + puts) | 2,098 |
| After liquidity filter (OI ≥ 10, valid bid/ask, spread ≤ 50% of mid) | 1,596 (76.1%) |

The ~24% dropped is exactly the "wide spreads, stale quotes, zero open interest" the spec calls out — e.g. 197 of the 2,098 raw quotes have zero open interest and 120 have no bid at all. This is real, unfiltered Yahoo Finance data, not a synthetic chain.

## Build

Requires CMake ≥ 3.20 and a C++20 compiler. Catch2 is fetched automatically at configure time — no manual dependency install needed for this milestone. Pulling a fresh chain additionally requires `pip install yfinance pandas` (already satisfied if you have a typical data-science Python environment).

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure
```

Run the variance-reduction benchmark directly to reproduce the table above:

```bash
./build/variance_reduction_benchmark
```

Pull a fresh option chain (defaults to SPY):

```bash
python3 python/fetch_chain.py
```

## Roadmap

Tracking the build schedule (Aug 20 - Dec 9, 2026). Checked items are implemented and tested; unchecked items are planned.

- [x] Core types (strong typedefs for Spot/Strike/Vol/Rate/Time), ACT/365F day-count
- [x] Black-Scholes analytic pricing + full Greeks, validated against closed-form references
- [x] Implied vol inversion (Brent's method), with a no-arbitrage bracket check
- [x] Monte Carlo engine with antithetic + control variate variance reduction, measured (not just claimed)
- [x] Real option chain ingestion (Yahoo Finance via `yfinance`), liquidity filtering
- [x] Heston characteristic function (both formulations, branch-cut demonstration), Gil-Pelaez + Carr-Madan FFT pricers
- [ ] Heston Monte Carlo (QE or full-truncation Euler) and cross-validation against the Fourier prices
- [ ] Heston calibration to a real chain (two-stage global-then-local optimizer)
- [ ] Longstaff-Schwartz American pricing, reproduction of Longstaff & Schwartz (2001) Table 1
- [ ] Convergence studies, finite-difference stability boundary
- [ ] Technical note (`docs/technical_note.pdf`)

## Data source

Real option chains are pulled from Yahoo Finance via `yfinance` (Python), cached under `data/chains/`. No synthetic-only inputs are used for calibration or validation against market data.

## References

1. Longstaff, F. & Schwartz, E. (2001). *Valuing American Options by Simulation: A Simple Least-Squares Approach*. Review of Financial Studies 14(1).
2. Albrecher, H., Mayer, P., Schoutens, W., & Tistaert, J. (2007). *The Little Heston Trap*. Wilmott Magazine.
3. Andersen, L. (2008). *Simple and Efficient Simulation of the Heston Stochastic Volatility Model*. Journal of Computational Finance.
4. Carr, P. & Madan, D. (1999). *Option Valuation Using the Fast Fourier Transform*. Journal of Computational Finance 2(4).
5. Gatheral, J. (2006). *The Volatility Surface: A Practitioner's Guide*. Wiley.
6. Glasserman, P. (2003). *Monte Carlo Methods in Financial Engineering*. Springer.
