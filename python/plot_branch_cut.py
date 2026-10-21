"""Plot the Heston branch-cut figure: original formulation vs Little Trap.

Runs build/heston_branch_cut (which prints the integrand of the in-the-money
probability integral under both characteristic-function formulations) and
saves docs/figures/heston_branch_cut.png.

Usage:  python3 python/plot_branch_cut.py     (after building the project)
"""

import subprocess
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
BINARY = ROOT / "build" / "heston_branch_cut"
OUT = ROOT / "docs" / "figures" / "heston_branch_cut.png"


def main():
    raw = subprocess.run([str(BINARY)], capture_output=True, text=True, check=True).stdout

    integrand = defaultdict(lambda: ([], [], []))  # T -> (u, original, trap)
    probability = {}
    for line in raw.splitlines():
        if line.startswith("#"):
            continue
        parts = line.split(",")
        if parts[0] == "integrand":
            T, u, orig, trap = float(parts[1]), float(parts[2]), float(parts[3]), float(parts[4])
            integrand[T][0].append(u)
            integrand[T][1].append(orig)
            integrand[T][2].append(trap)
        elif parts[0] == "probability":
            probability[float(parts[1])] = (float(parts[2]), float(parts[3]))

    maturities = sorted(integrand)
    fig, axes = plt.subplots(1, len(maturities), figsize=(4.2 * len(maturities), 3.8), sharey=False)
    for ax, T in zip(axes, maturities):
        u, orig, trap = integrand[T]
        ax.plot(u, orig, color="#c0392b", lw=1.1, label="Original (Heston 1993)")
        ax.plot(u, trap, color="#1f6fb2", lw=1.4, label="Little Trap")
        p_orig, p_trap = probability[T]
        ax.set_title(f"T = {T:g}y\nP(S_T > K): original {p_orig:.3f} vs trap {p_trap:.3f}", fontsize=9)
        ax.set_xlabel("u")
        ax.grid(alpha=0.25)
    axes[0].set_ylabel(r"Re[ $e^{-iu\ln K}\,\phi(u)\,/\,(iu)$ ]")
    axes[0].legend(fontsize=8, loc="upper right")
    fig.suptitle("Heston integrand: principal-branch log discontinuities appear at long maturities "
                 r"($\kappa$=1.5, $\theta$=$v_0$=0.04, $\xi$=1.0, $\rho$=-0.9)", fontsize=10)
    fig.tight_layout()

    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT, dpi=160)
    print(f"saved {OUT}")


if __name__ == "__main__":
    main()
