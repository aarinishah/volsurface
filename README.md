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

The two Fourier pricers share one characteristic function, so their agreement checks the integration/FFT code, not the Heston formula itself at ξ > 0. The independent check is a Monte Carlo that simulates the SDE directly (full-truncation Euler) and never touches the characteristic function:

| Check | Result |
|---|---|
| Heston MC vs Carr-Madan (Feller satisfied; K = 90/100/110, T = 1) | within 4 standard errors, with antithetic + control variate |
| Put-call parity under Heston MC (independent seeds for call and put) | within 4 combined standard errors |
| Euler discretisation bias, Feller-violating parameters (κ=1, θ=v0=0.04, ξ=0.8, ρ=-0.7), T=1, K=100 | +1.35 (5 steps), +0.31 (20), +0.12 (40), +0.061 (80), +0.023 (160): roughly halves per doubling, i.e. weak order ≈ 1 |

When the Feller condition fails (2κθ = 0.08 < ξ² = 0.64 above) the variance process touches zero and the Euler bias is much larger than when it holds; full truncation keeps the scheme well-defined but does not remove the bias, so step count matters most for exactly the parameter regimes real equity calibrations land in.

## Results (Heston calibration to the SPY chain)

![Heston fit](docs/figures/heston_fit.png)

Calibrated to 599 liquid out-of-the-money options (calls above the forward, puts below) across five expiries, 1 to 12 months. Forwards come from put-call parity per expiry, not an assumed dividend yield: parity-implied yields ranged from -1.1% to +0.5% across expiries, which flags that the spot price in the cached snapshot is stale relative to the option quotes, and the per-expiry forward absorbs that. Residuals are price errors divided by Black-Scholes vega, i.e. implied-vol errors to first order, so every option counts in vol points. Two-stage optimiser: DIRECT-L global search, then L-BFGS with finite-difference gradients (13.6 s).

| | RMSE (implied vol) |
|---|---|
| Black-Scholes, one flat vol (14.65%) | 3.53 vol points |
| **Heston** (v0 = 0.0196, kappa = 6.73, theta = 0.0382, xi = 1.43, rho = -0.63) | **0.50 vol points** |

The Feller condition is violated (2*kappa*theta = 0.51 < xi^2 = 2.04), as is typical for equity fits, which is why the Euler discretisation study above matters.

**Where Heston fails** (residual heatmap above):
- Short-dated smile: at 1 month the model's smile is too deep and sits too far left, 1 to 1.7 vol points too low near the money and in the far put wing.
- Long-dated skew: at 1 year the model is about 1 vol point too low across the put strikes; a single-factor Heston cannot match both the short-dated curvature and the long-dated skew with one parameter set.
- Data quality: two quotes near K/F = 0.87 at the 6-month expiry sit well above the smile. They are stale or erroneous quotes that passed the liquidity filter, and they are fit, not removed.

![Identifiability](docs/figures/heston_identifiability.png)

**Is the objective non-convex? On the full surface, no; on a single expiry, yes.** Twenty local fits from random starting points across the whole parameter box (v0 up to 1.0, xi up to 2.5, rho of either sign) all converged to the same point to five digits, and no 2-D slice around the optimum contains a second minimum. I expected multiple minima and did not find them in the full-surface fit. They do appear when only one maturity is fit: for the 1-year expiry alone, local fits end at RMSE 0.096, 0.106 and 0.123 depending on the start.

**Identifiability.** Fitting one expiry at a time, rho is pinned to -0.61 to -0.72 in every case, while v0, theta and xi for the longer expiries wander across most of the allowed box with near-identical fit quality, and kappa runs to its upper bound (10) for the short expiries. The full surface determines them only by combining maturities, and even then the slices show elongated valleys: kappa and xi trade off along a positively tilted ridge (within +0.1 vol point, kappa spans roughly 5.3 to 8.5 and xi 1.2 to 1.8), and v0 and theta along a negatively tilted one. Individual parameters should not be over-interpreted; the fitted smile is better determined than the parameters behind it.

**Limitations.** SPY options are American, priced here as European (calls above the forward and puts below it limit, but do not remove, the early-exercise premium). One snapshot only, so parameter stability across dates is not studied. The FFT used inside calibration is within about 0.03 vol points of a converged Gil-Pelaez integral; fit RMSE is an order of magnitude larger.

## Results (Longstaff-Schwartz American options)

American puts on the Longstaff & Schwartz (2001) Table 1 parameter grid: K = 40, r = 6%, no dividends, S in 36..44, sigma in {0.2, 0.4}, T in {1, 2}. LSM uses 100,000 antithetic paths, 50 exercise dates per year, and three weighted-Laguerre basis functions (degree 2), with Eigen QR least squares on the in-the-money paths only. Benchmarks are deterministic binomial trees: a 20,000-step American tree, and a Bermudan tree restricted to LSM's own exercise dates.

| S | sigma | T | European | American (tree) | Bermudan (tree) | LSM in-sample (se) | LSM out-of-sample (se) |
|---|---|---|---|---|---|---|---|
| 36 | 0.2 | 1 | 3.8443 | 4.4867 | 4.4779 | 4.4582 (0.0064) | 4.4730 (0.0064) |
| 38 | 0.2 | 1 | 2.8519 | 3.2572 | 3.2502 | 3.2394 (0.0050) | 3.2439 (0.0050) |
| 40 | 0.2 | 1 | 2.0664 | 2.3196 | 2.3141 | 2.3056 (0.0055) | 2.3054 (0.0054) |
| 42 | 0.2 | 1 | 1.4645 | 1.6212 | 1.6170 | 1.6048 (0.0058) | 1.6040 (0.0057) |
| 44 | 0.2 | 1 | 1.0169 | 1.1130 | 1.1099 | 1.1000 (0.0055) | 1.0994 (0.0055) |
| 36 | 0.2 | 2 | 3.7630 | 4.8483 | 4.8403 | 4.8165 (0.0072) | 4.8212 (0.0073) |
| 38 | 0.2 | 2 | 2.9906 | 3.7514 | 3.7448 | 3.7213 (0.0064) | 3.7295 (0.0064) |
| 40 | 0.2 | 2 | 2.3559 | 2.8899 | 2.8846 | 2.8657 (0.0067) | 2.8616 (0.0067) |
| 42 | 0.2 | 2 | 1.8414 | 2.2167 | 2.2124 | 2.2003 (0.0071) | 2.1885 (0.0071) |
| 44 | 0.2 | 2 | 1.4292 | 1.6933 | 1.6899 | 1.6758 (0.0071) | 1.6700 (0.0071) |
| 36 | 0.4 | 1 | 6.7114 | 7.1090 | 7.1013 | 7.0950 (0.0086) | 7.0807 (0.0086) |
| 38 | 0.4 | 1 | 5.8343 | 6.1546 | 6.1477 | 6.1420 (0.0081) | 6.1276 (0.0080) |
| 40 | 0.4 | 1 | 5.0596 | 5.3183 | 5.3119 | 5.2984 (0.0088) | 5.2989 (0.0088) |
| 42 | 0.4 | 1 | 4.3787 | 4.5882 | 4.5825 | 4.5689 (0.0099) | 4.5720 (0.0098) |
| 44 | 0.4 | 1 | 3.7828 | 3.9528 | 3.9477 | 3.9280 (0.0106) | 3.9336 (0.0105) |
| 36 | 0.4 | 2 | 7.7000 | 8.5142 | 8.5068 | 8.4825 (0.0108) | 8.4864 (0.0108) |
| 38 | 0.4 | 2 | 6.9788 | 7.6750 | 7.6681 | 7.6377 (0.0100) | 7.6453 (0.0101) |
| 40 | 0.4 | 2 | 6.3260 | 6.9234 | 6.9170 | 6.8879 (0.0102) | 6.8809 (0.0102) |
| 42 | 0.4 | 2 | 5.7356 | 6.2502 | 6.2443 | 6.2281 (0.0110) | 6.2143 (0.0111) |
| 44 | 0.4 | 2 | 5.2020 | 5.6467 | 5.6412 | 5.6297 (0.0119) | 5.6162 (0.0119) |

**Status of the paper reproduction: not yet done.** The paper's own columns are not in this table. They have to be transcribed from the published Table 1, which I could not retrieve, and I have not filled them in from memory. Until then, this table validates LSM against independent trees on the same parameter grid, not against the paper.

What the study shows ([benchmarks/lsm_table1.cpp](benchmarks/lsm_table1.cpp), [tests/test_lsm.cpp](tests/test_lsm.cpp)):
- **Lower bound.** The out-of-sample LSM value (the fitted exercise rule re-applied to independent fresh paths, which makes it a genuine lower bound) is below the American price in 20 of 20 cases.
- **Systematic gap, not noise.** LSM sits 0.005 to 0.036 below the Bermudan benchmark in all 20 cases (3 of them beyond 3 standard errors). This is policy suboptimality: three basis functions give a slightly wrong exercise rule. The Bermudan-vs-American gap is only 0.003 to 0.009, so time discretisation is not the main source. Higher basis degree shrinks the gap, shown below.
- **In-sample bias is below resolution.** The in-sample minus out-of-sample difference is +0.0017 on average with a standard error of 0.0019 across the 20 cases; 11 of 20 are positive and none exceeds 1.7 combined standard errors. The upward bias from fitting and valuing on the same paths cannot be resolved at 100,000 paths.
- Structural checks hold: an American call with no dividends equals the European call, an American put is at least the European put, and the early-exercise premium grows with r and T (tests).

Basis sensitivity (out-of-sample price; same paths, only the basis changes):

| Case | Laguerre d=2 | Laguerre d=3 | Laguerre d=4 | Polynomial d=2 | Bermudan benchmark |
|---|---|---|---|---|---|
| S=36, sigma=0.2, T=1 | 4.4730 | 4.4769 | 4.4788 | 4.4728 | 4.4779 |
| S=40, sigma=0.4, T=2 | 6.8809 | 6.9068 | 6.9017 | 6.8828 | 6.9170 |
| S=44, sigma=0.2, T=2 | 1.6700 | 1.6779 | 1.6789 | 1.6721 | 1.6899 |

The answer moves with the basis, by up to 0.03 in the hardest case (S=40, sigma=0.4, T=2), which is more than twice the standard error there. Degree 3 or 4 closes most of the gap; degree 2 with the weighted-Laguerre basis is not a safe default for long-dated, high-volatility puts. Prices are regressed on S/K (not raw S) for numerical conditioning, a small departure from the paper's setup.

## Results (convergence rates)

![Convergence](docs/figures/convergence.png)

Measured log-log slopes ([benchmarks/convergence.cpp](benchmarks/convergence.cpp), [python/plot_convergence.py](python/plot_convergence.py)):

| Method | Measured slope | Expected |
|---|---|---|
| Monte Carlo RMS error vs paths | -0.519 | -0.5 |
| Heston full-truncation Euler bias vs steps (Feller violated) | -1.068 | -1.0 |

The Euler slope is slightly steeper than -1 because at coarse step sizes higher-order bias terms contribute; the fit is over 2 to 128 steps. **Not measured:** the finite-difference rows of the spec (explicit-Euler stability bound, Crank-Nicolson second-order convergence). Those schemes are not implemented here.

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

Reproduce the calibration study and figures (writes `data/results/`, then plots to `docs/figures/`):

```bash
./build/calibrate_heston
python3 python/plot_calibration.py
```

Run the Longstaff-Schwartz study and the convergence study:

```bash
./build/lsm_table1
python3 python/plot_convergence.py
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
- [x] Heston Monte Carlo (full-truncation Euler) and cross-validation against the Fourier prices (QE scheme not implemented)
- [x] Heston calibration to a real chain (DIRECT-L then L-BFGS), residual heatmap, multi-start and identifiability study
- [x] Longstaff-Schwartz American pricing (Eigen regression, Laguerre/polynomial bases, in- and out-of-sample values), validated against binomial and Bermudan trees
- [ ] Reproduction of Longstaff & Schwartz (2001) Table 1 against the paper's own numbers (needs the paper's table transcribed)
- [x] Convergence studies for Monte Carlo and Heston Euler bias (measured slopes)
- [ ] Finite-difference schemes and their stability boundary (stretch, not implemented)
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
