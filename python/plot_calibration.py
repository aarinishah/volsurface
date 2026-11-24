"""Plot the Heston calibration results written by build/calibrate_heston.

Produces two figures in docs/figures/:
  heston_fit.png          market vs Heston implied vol per expiry, plus the residual heatmap
  heston_identifiability.png   objective slices around the optimum + single-expiry parameter spread

Usage:  ./build/calibrate_heston && python3 python/plot_calibration.py
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "data" / "results"
FIGS = ROOT / "docs" / "figures"


def plot_fit():
    fit = pd.read_csv(RESULTS / "heston_fit.csv")
    expiries = sorted(fit["T"].unique())

    fig = plt.figure(figsize=(15, 8.5))
    grid = fig.add_gridspec(2, len(expiries), height_ratios=[1.1, 1.0], hspace=0.38, wspace=0.28)

    for k, T in enumerate(expiries):
        ax = fig.add_subplot(grid[0, k])
        sub = fit[fit["T"] == T].sort_values("strike")
        moneyness = sub["strike"] / sub["forward"]
        ax.scatter(moneyness, 100 * sub["market_iv"], s=9, color="#555555", label="market (OTM mids)")
        ax.plot(moneyness, 100 * sub["model_iv"], color="#1f6fb2", lw=1.6, label="Heston")
        ax.set_title(f"T = {T:.2f}y  (RMSE {np.sqrt((sub['residual_vol_pts'] ** 2).mean()):.2f} vol pts)", fontsize=9)
        ax.set_xlabel("K / forward")
        ax.grid(alpha=0.25)
        if k == 0:
            ax.set_ylabel("implied vol (%)")
            ax.legend(fontsize=8)

    # Residual heatmap: expiry (rows) x moneyness bucket (columns), mean signed residual.
    ax = fig.add_subplot(grid[1, :])
    fit["m"] = fit["strike"] / fit["forward"]
    bins = np.linspace(0.85, 1.15, 31)
    fit["bin"] = pd.cut(fit["m"], bins)
    table = fit.pivot_table(index="T", columns="bin", values="residual_vol_pts", aggfunc="mean", observed=False)
    limit = max(0.5, np.nanmax(np.abs(table.values)))
    image = ax.imshow(table.values, aspect="auto", cmap="RdBu_r", vmin=-limit, vmax=limit, origin="lower",
                      extent=[0.85, 1.15, -0.5, len(expiries) - 0.5])
    ax.set_yticks(range(len(expiries)))
    ax.set_yticklabels([f"{T:.2f}y" for T in table.index])
    ax.set_xlabel("K / forward")
    ax.set_title("Residual: Heston IV - market IV (vol points). Red = model too high, blue = model too low. White = no quotes.", fontsize=9)
    fig.colorbar(image, ax=ax, label="vol pts")

    fig.suptitle("Heston calibration to the SPY option chain", fontsize=12)
    FIGS.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGS / "heston_fit.png", dpi=150, bbox_inches="tight")
    print("saved", FIGS / "heston_fit.png")


def plot_identifiability():
    slices = pd.read_csv(RESULTS / "slices.csv")
    single = pd.read_csv(RESULTS / "single_expiry.csv")

    fig, axes = plt.subplots(1, 4, figsize=(18, 4.3))
    for ax, (pair, sub) in zip(axes[:3], slices.groupby("pair", sort=False)):
        xn, yn = sub["x_name"].iloc[0], sub["y_name"].iloc[0]
        xs, ys = np.sort(sub["x"].unique()), np.sort(sub["y"].unique())
        z = sub.pivot_table(index="y", columns="x", values="rmse_vol_pts").loc[ys, xs].values
        zmin = z.min()
        levels = zmin + np.array([0.05, 0.1, 0.2, 0.4, 0.8, 1.6])
        cs = ax.contourf(xs, ys, z, levels=[zmin, *levels, z.max() + 1e-9], cmap="viridis_r")
        ax.contour(xs, ys, z, levels=[zmin + 0.1], colors="white", linewidths=1.4)
        ax.plot(sub.loc[sub["rmse_vol_pts"].idxmin(), "x"], sub.loc[sub["rmse_vol_pts"].idxmin(), "y"], "r*", ms=11)
        ax.set_xlabel(xn)
        ax.set_ylabel(yn)
        ax.set_title(f"RMSE slice: {xn} vs {yn}\n(white line: +0.1 vol pt of optimum)", fontsize=9)
        fig.colorbar(cs, ax=ax, label="RMSE (vol pts)")

    ax = axes[3]
    params = ["v0", "kappa", "theta", "xi", "rho"]
    expiries = sorted(single["T"].unique())
    full = pd.read_csv(RESULTS / "multistart.csv")
    best = full.sort_values("rmse_vol_pts").iloc[0]
    floor = 1e-2  # log axis cannot show 0; values below this are drawn at the floor
    for e_idx, T in enumerate(expiries):
        colour = plt.cm.viridis(e_idx / max(len(expiries) - 1, 1))
        sub_T = single[single["T"] == T]
        near = sub_T[sub_T["rmse_vol_pts"] <= sub_T["rmse_vol_pts"].min() + 0.05]
        for k, name in enumerate(params):
            lo = max(abs(near[name].min()) / abs(best[name]), floor)
            hi = max(abs(near[name].max()) / abs(best[name]), floor)
            x = k + 0.14 * (e_idx - (len(expiries) - 1) / 2)
            ax.plot([x, x], [lo, hi], color=colour, lw=3, solid_capstyle="round")
            ax.plot(x, 0.5 * (lo + hi), "o", color=colour, ms=4, label=f"T = {T:.2f}y" if k == 0 else None)
    ax.axhline(1.0, color="k", lw=0.8, ls="--")
    ax.set_yscale("log")
    ax.set_xticks(range(len(params)))
    ax.set_xticklabels(params)
    ax.set_ylabel("range among near-best fits / full-surface optimum (log)")
    ax.set_title("Identifiability from ONE expiry at a time\n(dashed = full-surface optimum; long bar = poorly determined)", fontsize=9)
    ax.legend(fontsize=7, loc="upper left")
    ax.grid(alpha=0.25, which="both")

    fig.tight_layout()
    fig.savefig(FIGS / "heston_identifiability.png", dpi=150, bbox_inches="tight")
    print("saved", FIGS / "heston_identifiability.png")


if __name__ == "__main__":
    plot_fit()
    plot_identifiability()
