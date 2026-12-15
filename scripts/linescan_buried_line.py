"""Line scans across a buried W line in Si, for several depths and beam energies.

Writes results/linescans.csv and results/figures/linescans.png.
"""
import csv
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from bse_sim import line_scan
from bse_sim.geometry import buried_line

OUT = pathlib.Path(__file__).resolve().parents[1] / "results"
DEPTHS = [25, 100, 250, 500]     # nm, top of the line below the surface
ENERGIES = [5, 10, 20, 30]       # keV
XS = np.arange(-300, 301, 20.0)  # nm
N = 4000                         # electrons per beam position


def main():
    rows = []
    fig, axes = plt.subplots(1, len(DEPTHS), figsize=(4 * len(DEPTHS), 3.6), sharey=True)
    for ax, d in zip(axes, DEPTHS):
        sample = buried_line(depth=d, width=50, height=50, line="W", matrix="Si")
        for E in ENERGIES:
            eta, err, _ = line_scan(sample, E, XS, n=N)
            for x, e, s in zip(XS, eta, err):
                rows.append(dict(depth_nm=d, E_keV=E, x_nm=x, eta=e, eta_err=s))
            ax.errorbar(XS, eta, err, fmt="-", lw=1, label=f"{E} keV")
            print(f"depth {d} nm, {E} keV: eta centre {eta[len(XS)//2]:.3f}, edge {eta[0]:.3f}")
        ax.axvspan(-25, 25, color="0.85", zorder=0)
        ax.set(title=f"50 nm W line, top {d} nm deep", xlabel="Beam position x (nm)")
    axes[0].set_ylabel("BSE yield η")
    axes[0].legend(fontsize=8)
    fig.tight_layout()
    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT / "figures" / "linescans.png", dpi=130)
    with open(OUT / "linescans.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
