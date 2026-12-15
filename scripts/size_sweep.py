"""How feature size changes detectability: square W lines of 10-100 nm in Si.

Writes results/size_sweep.csv and results/figures/size_sweep.png.
"""
import csv
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from bse_sim.detect import evaluate
from bse_sim.geometry import bulk, buried_line

OUT = pathlib.Path(__file__).resolve().parents[1] / "results"
SIZES = [10, 20, 50, 100]   # nm, width = height
DEPTHS = [25, 100, 300]
ENERGIES = [5, 7.5, 10, 15, 20, 30]
N = 10000


def main():
    rows = []
    fig, axes = plt.subplots(1, len(DEPTHS), figsize=(13, 3.8), sharey=True)
    for ax, d in zip(axes, DEPTHS):
        for s in SIZES:
            nmins = []
            for E in ENERGIES:
                r = evaluate(bulk("Si"), buried_line(d, s, s, "W", "Si"), E, n=N)
                rows.append(dict(size_nm=s, depth_nm=d, E_keV=E, contrast=r.contrast,
                                 significance=r.significance, n_min=r.n_min,
                                 n_min_filtered=r.n_min_filtered))
                nmins.append(r.n_min)
            nm = np.array(nmins)
            ax.plot(ENERGIES, np.where(np.isfinite(nm), nm, np.nan), "o-", label=f"{s} nm")
            best = int(np.nanargmin(np.where(np.isfinite(nm), nm, np.nan))) if np.isfinite(nm).any() else None
            print(f"depth {d} nm, size {s} nm: " + (f"best {ENERGIES[best]} keV, N_min {nm[best]:.3g}"
                                                    if best is not None else "not detectable"), flush=True)
        ax.set(title=f"W line in Si, top {d} nm deep", xlabel="Beam energy (keV)", yscale="log")
        ax.grid(alpha=0.3, which="both")
    axes[0].set_ylabel("Electrons per pixel for CNR = 5")
    axes[0].legend(title="Line width = height", fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "figures" / "size_sweep.png", dpi=130)
    with open(OUT / "size_sweep.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
