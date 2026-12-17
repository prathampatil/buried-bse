"""Calibrate and check the secondary-electron (SE) model.

Reference: Lin & Joy, Surf. Interface Anal. 37, 895 (2005), doi:10.1002/sia.2107, Table 1
(delta at 2 and 20 keV, delta_m, E_m, epsilon, lambda per element) and its universal curve
delta/delta_m = 1.28 (E/E_m)^-0.67 [1 - exp(-1.614 (E/E_m)^1.67)].

Keeps Lin & Joy's escape depth lambda and refits epsilon so the simulated yield matches
their 20 keV value (the energy range that matters here is 5-30 keV). Prints the values
for materials.SE_PARAMS and draws results/figures/se_validation.png.
"""
import csv
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from bse_sim import materials, simulate
from bse_sim.geometry import bulk

OUT = pathlib.Path(__file__).resolve().parents[1] / "results"
# element: (delta at 2 keV, delta at 20 keV, delta_m, E_m keV)
LIN_JOY = {
    "C": (0.37, 0.08, 1.06, 0.40), "Al": (0.84, 0.19, 2.00, 0.40), "Si": (0.44, 0.08, 0.89, 0.45),
    "Ti": (0.51, 0.16, 1.21, 0.25), "Cu": (0.83, 0.24, 1.53, 0.40), "Mo": (0.74, 0.25, 1.14, 0.50),
    "W": (0.71, 0.31, 1.06, 0.25), "Au": (0.94, 0.37, 1.28, 0.50),
}
ENERGIES = [2, 5, 10, 20, 30]


def universal(E, dm, Em):
    r = E / Em
    return dm * 1.28 * r**-0.67 * (1 - np.exp(-1.614 * r**1.67))


def main(calibrate=True):
    rows = []
    for el, (d2, d20, dm, Em) in LIN_JOY.items():
        if calibrate:
            eps, lam = materials.SE_PARAMS[el]
            sim20 = simulate(bulk(el), 20, n=20000).delta()
            materials.SE_PARAMS[el] = (eps * sim20 / d20, lam)
        for E in ENERGIES:
            r = simulate(bulk(el), E, n=20000, max_step=1.0 if E <= 5 else 5.0)
            rows.append(dict(element=el, E_keV=E, delta=r.delta(), universal=universal(E, dm, Em),
                             table=d2 if E == 2 else d20 if E == 20 else None))
        print(f"{el:3s} eps={materials.SE_PARAMS[el][0]:.1f} eV lam={materials.SE_PARAMS[el][1]} nm  "
              + "  ".join(f"{r['E_keV']}keV {r['delta']:.3f}/{r['universal']:.3f}" for r in rows[-len(ENERGIES):]))
    print("SE_PARAMS =", {k: (round(v[0], 1), v[1]) for k, v in materials.SE_PARAMS.items()})
    with open(OUT / "se_validation.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    fig, ax = plt.subplots(figsize=(6, 4))
    for el in ["Si", "Cu", "W", "Au"]:
        sel = [r for r in rows if r["element"] == el]
        Es = np.geomspace(1, 30, 100)
        line, = ax.plot(Es, universal(Es, *LIN_JOY[el][2:]), "-", lw=1)
        ax.plot([r["E_keV"] for r in sel], [r["delta"] for r in sel], "o", color=line.get_color(), label=f"{el} MC")
        ax.plot([2, 20], LIN_JOY[el][:2], "x", color=line.get_color(), ms=8)
    ax.set(xscale="log", yscale="log", xlabel="Beam energy (keV)", ylabel="SE yield δ",
           title="SE yield: MC (dots), Lin & Joy fit (lines) and table (crosses)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "figures" / "se_validation.png", dpi=130)


if __name__ == "__main__":
    import sys
    main(calibrate="--check" not in sys.argv)
