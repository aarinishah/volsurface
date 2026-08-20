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

## Build

Requires CMake ≥ 3.20 and a C++20 compiler. Catch2 is fetched automatically at configure time — no manual dependency install needed for this milestone.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure
```

## Roadmap

Tracking the build schedule (Aug 20 - Dec 9, 2026). Checked items are implemented and tested; unchecked items are planned.

- [x] Core types (strong typedefs for Spot/Strike/Vol/Rate/Time), ACT/365F day-count
- [x] Black-Scholes analytic pricing + full Greeks, validated against closed-form references
- [ ] Implied vol inversion (Brent), Monte Carlo engine with antithetic + control variate variance reduction
- [ ] Real option chain ingestion (Yahoo Finance via `yfinance`), liquidity filtering
- [ ] Heston: characteristic function (Little Trap formulation), Carr-Madan FFT pricer, Heston Monte Carlo, cross-validation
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
