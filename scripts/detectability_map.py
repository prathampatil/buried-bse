"""Detectability maps: minimum electrons per pixel to see a buried line, vs beam
energy and depth, with and without an energy filter on the BSE detector.

Usage: PYTHONPATH=. python scripts/detectability_map.py [--quick] [--plot-only]
Writes results/detectability_<scenario>.csv and results/figures/detectability.png.
"""
import csv
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm

from bse_sim.detect import evaluate
from bse_sim.geometry import bulk, buried_line

OUT = pathlib.Path(__file__).resolve().parents[1] / "results"
QUICK = "--quick" in sys.argv
ENERGIES = [3, 5, 10, 20, 30] if QUICK else [2, 3, 5, 7.5, 10, 15, 20, 25, 30]
DEPTHS = [25, 100, 300, 600] if QUICK else [10, 25, 50, 75, 100, 150, 200, 300, 400, 600, 800, 1000]
N = 5000 if QUICK else 20000

SCENARIOS = {
    "W_in_Si": dict(title="50×50 nm W line in Si", line="W", matrix="Si"),
    "Cu_in_SiO2": dict(title="50×50 nm Cu line in SiO₂", line="Cu", matrix="SiO2"),
}


def run(key, spec):
    rows = []
    for d in DEPTHS:
        for E in ENERGIES:
            r = evaluate(bulk(spec["matrix"]), buried_line(d, 50, 50, spec["line"], spec["matrix"]), E, n=N)
            rows.append(dict(scenario=key, depth_nm=d, E_keV=E, eta_bg=r.eta_bg,
                             delta_eta=r.delta_eta, delta_err=r.delta_err, contrast=r.contrast,
                             significance=r.significance, n_min=r.n_min,
                             n_min_filtered=r.n_min_filtered,
                             filter_lo_keV=r.best_window[0], filter_hi_keV=r.best_window[1],
                             dwell_s_1nA=r.dwell_time(1.0),
                             dwell_s_1nA_filtered=r.dwell_time(1.0, filtered=True)))
        best = min((x for x in rows if x["depth_nm"] == d), key=lambda x: x["n_min"])
        print(f"{key} depth {d:5.0f} nm: best {best['E_keV']} keV, N_min {best['n_min']:.3g}, "
              f"filtered {best['n_min_filtered']:.3g}", flush=True)
    with open(OUT / f"detectability_{key}.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    return rows


def grid(rows, field):
    g = np.full((len(DEPTHS), len(ENERGIES)), np.nan)
    for r in rows:
        v = r[field]
        g[DEPTHS.index(r["depth_nm"]), ENERGIES.index(r["E_keV"])] = v if np.isfinite(v) else np.nan
    return g


def plot(all_rows):
    fig, axes = plt.subplots(len(all_rows), 2, figsize=(11, 4.2 * len(all_rows)), squeeze=False)
    norm = LogNorm(10, 1e6)
    for row_axes, (key, rows) in zip(axes, all_rows.items()):
        for ax, field, label in zip(row_axes, ["n_min", "n_min_filtered"],
                                    ["all BSE", "best energy filter"]):
            g = grid(rows, field)
            im = ax.pcolormesh(np.arange(len(ENERGIES) + 1), np.arange(len(DEPTHS) + 1),
                               np.ma.masked_invalid(g), norm=norm, cmap="viridis_r", shading="flat")
            # undetectable cells (not resolved or > 1e6 e-/px) hatched
            for i in range(len(DEPTHS)):
                for j in range(len(ENERGIES)):
                    if not np.isfinite(g[i, j]) or g[i, j] > 1e6:
                        ax.add_patch(plt.Rectangle((j, i), 1, 1, fill=False, hatch="///", ec="0.6", lw=0))
            best_j = [np.nanargmin(r) if np.isfinite(r).any() else np.nan for r in g]
            ys = [i + 0.5 for i, b in enumerate(best_j) if np.isfinite(b)]
            xs = [b + 0.5 for b in best_j if np.isfinite(b)]
            ax.plot(xs, ys, "w.-", lw=1.5, ms=8, label="best energy")
            ax.set_xticks(np.arange(len(ENERGIES)) + 0.5, [f"{e:g}" for e in ENERGIES])
            ax.set_yticks(np.arange(len(DEPTHS)) + 0.5, [f"{d:g}" for d in DEPTHS])
            ax.invert_yaxis()
            ax.set(xlabel="Beam energy (keV)", ylabel="Depth of line top (nm)",
                   title=f"{SCENARIOS[key]['title']} — {label}")
            ax.legend(loc="lower left", fontsize=8)
            cb = fig.colorbar(im, ax=ax)
            cb.set_label("Electrons per pixel for CNR = 5")
    fig.text(0.5, 0.005, "Ideal detector, Poisson noise, Rose criterion CNR = 5. "
             "1000 electrons per pixel = 160 ns dwell at 1 nA. Hatched: not detectable.",
             ha="center", fontsize=9, color="0.3")
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    fig.savefig(OUT / "figures" / "detectability.png", dpi=130)


def load(key):
    with open(OUT / f"detectability_{key}.csv") as f:
        rows = list(csv.DictReader(f))
    for r in rows:
        for k in r:
            if k != "scenario":
                r[k] = float(r[k])
    return rows


if __name__ == "__main__":
    (OUT / "figures").mkdir(parents=True, exist_ok=True)
    if "--plot-only" in sys.argv:
        plot({k: load(k) for k in SCENARIOS})
    else:
        plot({k: run(k, s) for k, s in SCENARIOS.items()})
