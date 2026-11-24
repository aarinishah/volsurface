"""Plot measured convergence rates (log-log) with fitted slopes.

Runs build/convergence and saves docs/figures/convergence.png.
  - Monte Carlo RMSE vs paths: expected slope -0.5
  - Heston Euler bias vs steps: expected slope -1.0 (fit uses only points where |bias| > 4 standard errors,
    because below that the measurement is sampling noise, not bias)

Usage:  python3 python/plot_convergence.py     (after building the project)
"""

import subprocess
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
BINARY = ROOT / "build" / "convergence"
OUT = ROOT / "docs" / "figures" / "convergence.png"


def fit_slope(x, y):
    slope, intercept = np.polyfit(np.log(x), np.log(y), 1)
    return slope, intercept


def main():
    raw = subprocess.run([str(BINARY)], capture_output=True, text=True, check=True).stdout
    mc, euler = [], []
    for line in raw.splitlines():
        parts = line.split(",")
        if parts[0] == "mc":
            mc.append((float(parts[1]), float(parts[2])))
        elif parts[0] == "euler":
            euler.append((float(parts[1]), float(parts[2]), float(parts[3])))
    mc, euler = np.array(mc), np.array(euler)

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))

    # ---- Monte Carlo ----
    n, rmse = mc[:, 0], mc[:, 1]
    slope, intercept = fit_slope(n, rmse)
    ax = axes[0]
    ax.loglog(n, rmse, "o", color="#1f6fb2", label="measured RMSE (100 runs each)")
    ax.loglog(n, np.exp(intercept) * n ** slope, "-", color="#1f6fb2", alpha=0.6, label=f"fit: slope {slope:.3f}")
    ax.loglog(n, rmse[0] * (n / n[0]) ** -0.5, "k--", lw=0.8, label="theory: slope -0.5")
    ax.set_xlabel("paths N")
    ax.set_ylabel("RMS price error")
    ax.set_title("Monte Carlo sampling error")
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=8)
    print(f"Monte Carlo slope: {slope:.3f} (expected -0.5)")

    # ---- Euler bias ----
    steps, bias, se = euler[:, 0], np.abs(euler[:, 1]), euler[:, 2]
    usable = bias > 4 * se
    slope_e, intercept_e = fit_slope(steps[usable], bias[usable])
    ax = axes[1]
    ax.loglog(steps[usable], bias[usable], "o", color="#c0392b", label="|bias| (> 4 standard errors)")
    ax.loglog(steps[~usable], np.maximum(bias[~usable], 1e-5), "o", mfc="none", color="#c0392b", label="noise-dominated (not fitted)")
    xs = steps[usable]
    ax.loglog(xs, np.exp(intercept_e) * xs ** slope_e, "-", color="#c0392b", alpha=0.6, label=f"fit: slope {slope_e:.3f}")
    ax.loglog(xs, bias[usable][0] * (xs / xs[0]) ** -1.0, "k--", lw=0.8, label="theory: slope -1")
    ax.set_xlabel("Euler time steps")
    ax.set_ylabel("|price bias|")
    ax.set_title("Heston full-truncation Euler bias (Feller violated)")
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=8)
    print(f"Euler bias slope: {slope_e:.3f} (expected -1.0), fitted on {int(usable.sum())} of {len(steps)} points")

    fig.tight_layout()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT, dpi=150)
    print("saved", OUT)


if __name__ == "__main__":
    main()
