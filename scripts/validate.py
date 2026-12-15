"""Check the simulator against known physics.

1. Backscatter coefficient vs atomic number, against Reuter's (1972) empirical fit
   eta(Z) = -0.0254 + 0.016 Z - 1.86e-4 Z^2 + 8.3e-7 Z^3 (valid roughly 10-30 keV).
2. Deepest penetration vs the Kanaya-Okayama electron range.

Writes results/validation.csv and results/figures/validation.png.
"""
import csv
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from bse_sim import kanaya_okayama_range, simulate
from bse_sim.geometry import bulk
from bse_sim.materials import ELEMENTS

OUT = pathlib.Path(__file__).resolve().parents[1] / "results"
ELEMS = ["C", "Al", "Si", "Ti", "Cu", "Mo", "W", "Au"]
ENERGIES = [5, 10, 20, 30]
N = 20000


def reuter(Z):
    return -0.0254 + 0.016 * Z - 1.86e-4 * Z**2 + 8.3e-7 * Z**3


def main():
    rows = []
    for el in ELEMS:
        for E in ENERGIES:
            r = simulate(bulk(el), E, n=N)
            rows.append(dict(element=el, Z=ELEMENTS[el][0], E_keV=E, eta=r.eta(),
                             eta_err=r.eta_err(), reuter=reuter(ELEMENTS[el][0]),
                             max_depth_nm=float(r.zmax.max()),
                             ko_range_nm=kanaya_okayama_range(el, E)))
            print(f"{el:3s} {E:2d} keV  eta={rows[-1]['eta']:.3f}  Reuter={rows[-1]['reuter']:.3f}  "
                  f"max depth={rows[-1]['max_depth_nm']:.0f} nm  KO={rows[-1]['ko_range_nm']:.0f} nm")
    OUT.mkdir(exist_ok=True)
    with open(OUT / "validation.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 4))
    Zs = np.linspace(5, 80, 200)
    a.plot(Zs, reuter(Zs), "k-", lw=1, label="Reuter fit (experiment)")
    for E, mk in zip(ENERGIES, "osD^"):
        sel = [r for r in rows if r["E_keV"] == E]
        a.errorbar([r["Z"] for r in sel], [r["eta"] for r in sel],
                   [r["eta_err"] for r in sel], fmt=mk, ms=4, label=f"MC {E} keV")
    a.set(xlabel="Atomic number Z", ylabel="Backscatter coefficient η",
          title="BSE yield vs Z")
    a.legend(fontsize=8)
    for el in ["Si", "Cu", "W"]:
        sel = [r for r in rows if r["element"] == el]
        b.plot([r["E_keV"] for r in sel], [r["max_depth_nm"] for r in sel], "o-", label=f"{el} MC max depth")
        b.plot([r["E_keV"] for r in sel], [r["ko_range_nm"] for r in sel], "--", color=b.lines[-1].get_color(),
               label=f"{el} Kanaya-Okayama")
    b.set(xlabel="Beam energy (keV)", ylabel="Depth (nm)", yscale="log", title="Penetration")
    b.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "figures" / "validation.png", dpi=130)


if __name__ == "__main__":
    main()
