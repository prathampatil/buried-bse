"""Secondary vs backscattered electrons for a buried W line in Si.

Left: electrons per pixel needed to see the line (CNR = 5, ideal detectors) at the best
beam energy for each signal, against depth. Right: normalised line scans at 25 nm depth.
Writes results/se_vs_bse.csv and results/figures/se_vs_bse.png.
"""
import csv
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from bse_sim import simulate
from bse_sim.detect import evaluate
from bse_sim.geometry import bulk, buried_line

OUT = pathlib.Path(__file__).resolve().parents[1] / "results"
DEPTHS = [10, 25, 50, 100, 200, 300, 500]
ENERGIES = [3, 5, 7.5, 10, 15, 20, 30]
N = 10000


def main():
    rows = []
    for d in DEPTHS:
        for E in ENERGIES:
            r = evaluate(bulk("Si"), buried_line(d), E, n=N, windows=[])
            rows.append(dict(depth_nm=d, E_keV=E, bse_contrast=r.contrast, n_min_bse=r.n_min,
                             se_bg=r.se_bg, se_contrast=r.se_contrast, n_min_se=r.n_min_se))
        sel = [x for x in rows if x["depth_nm"] == d]
        b = min(sel, key=lambda x: x["n_min_bse"])
        s = min(sel, key=lambda x: x["n_min_se"])
        print(f"depth {d}: BSE best {b['E_keV']} keV {b['n_min_bse']:.3g} e/px | "
              f"SE best {s['E_keV']} keV {s['n_min_se']:.3g} e/px", flush=True)
    with open(OUT / "se_vs_bse.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4))
    for key, label, mk in [("n_min_bse", "BSE", "o-"), ("n_min_se", "SE", "s-")]:
        best = [min(x[key] for x in rows if x["depth_nm"] == d) for d in DEPTHS]
        best = [v if np.isfinite(v) else np.nan for v in best]
        a.plot(DEPTHS, best, mk, label=f"{label} (best energy)")
    a.set(xscale="log", yscale="log", xlabel="Depth of line top (nm)",
          ylabel="Electrons per pixel for CNR = 5", title="50×50 nm W line in Si")
    a.grid(alpha=0.3, which="both")
    a.legend()

    xs = np.arange(-200, 201, 10.0)
    sample, bgs = buried_line(25), bulk("Si")
    res = [simulate(sample, 10, n=5000, x=x, seed=5) for x in xs]
    r0 = simulate(bgs, 10, n=5000, seed=5)
    eta = np.array([r.eta() for r in res]) / r0.eta()
    dlt = np.array([r.delta() for r in res]) / r0.delta()
    b.plot(xs, eta, "-", label="BSE")
    b.plot(xs, dlt, "-", label="SE")
    b.axvspan(-25, 25, color="0.88", zorder=0)
    b.set(xlabel="Beam position (nm)", ylabel="Signal / background",
          title="Line scans, line 25 nm deep, 10 keV")
    b.legend()
    fig.tight_layout()
    fig.savefig(OUT / "figures" / "se_vs_bse.png", dpi=130)


if __name__ == "__main__":
    main()
