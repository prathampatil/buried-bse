"""Position precision of a buried line from a BSE line scan (overlay-style metrology).

For each scenario, depth and beam energy: the Cramer-Rao bound on the line's x
position with 1000 electrons per 10 nm pixel over a 500 nm scan, and for a few
cases a check by fitting simulated noisy scans.

Writes results/precision.csv and results/figures/precision.png.
"""
import csv
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from bse_sim.geometry import buried_line
from bse_sim.precision import crb, simulate_fits, symmetric_profile

OUT = pathlib.Path(__file__).resolve().parents[1] / "results"
SCENARIOS = {"W_in_Si": ("W", "Si", "W line in Si"), "Cu_in_SiO2": ("Cu", "SiO2", "Cu line in SiO₂")}
DEPTHS = [25, 100, 300]
ENERGIES = [5, 10, 15, 20, 30]
N_PX = 1000
CHECK = {(25, 10), (100, 20), (300, 20)}  # (depth, keV) cases verified by fitting


def main():
    rows = []
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
    for ax, (key, (line, matrix, title)) in zip(axes, SCENARIOS.items()):
        for d in DEPTHS:
            sig = []
            for E in ENERGIES:
                xs, eta = symmetric_profile(buried_line(d, 50, 50, line, matrix), E)
                s = crb(xs, eta, N_PX)
                row = dict(scenario=key, depth_nm=d, E_keV=E, crb_nm=s, fit_std_nm="", fit_bias_nm="")
                if (d, E) in CHECK:
                    std, bias = simulate_fits(xs, eta, N_PX, trials=300, rng=1)
                    row.update(fit_std_nm=std, fit_bias_nm=bias)
                    ax.plot(E, std, "kx", ms=8)
                rows.append(row)
                sig.append(s)
                print(f"{key} depth {d} nm {E} keV: CRB {s:.2f} nm"
                      + (f", fitted std {row['fit_std_nm']:.2f} nm" if row["fit_std_nm"] != "" else ""), flush=True)
            ax.plot(ENERGIES, sig, "o-", label=f"top {d} nm deep")
        ax.set(xlabel="Beam energy (keV)", title=f"50×50 nm {title}", yscale="log")
        ax.grid(alpha=0.3, which="both")
    axes[0].set_ylabel("Line position precision σ (nm)")
    axes[0].plot([], [], "kx", label="fit to simulated scans")
    axes[0].legend(fontsize=8)
    fig.text(0.5, 0.005, f"{N_PX} electrons per 10 nm pixel, 51-pixel scan. σ scales as 1/√dose.",
             ha="center", fontsize=9, color="0.3")
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(OUT / "figures" / "precision.png", dpi=130)
    with open(OUT / "precision.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
