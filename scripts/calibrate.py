"""Fit the per-element screening multiplier so bulk BSE yields at 20 keV match
Reuter's (1972) experimental fit. Prints a dict to paste into
bse_sim/materials.py:ALPHA_SCALE.
"""
import math

from bse_sim import simulate
from bse_sim.geometry import bulk
from bse_sim.materials import ELEMENTS

ELEMS = ["Al", "Si", "Ti", "Cu", "Ge", "Mo", "Ta", "W", "Pt", "Au"]
E0, N = 20.0, 30000


def reuter(Z):
    return -0.0254 + 0.016 * Z - 1.86e-4 * Z**2 + 8.3e-7 * Z**3


def fit(el):
    target = reuter(ELEMENTS[el][0])
    lo, hi = math.log(0.3), math.log(8.0)  # yield falls as the multiplier grows
    for _ in range(9):
        mid = 0.5 * (lo + hi)
        eta = simulate(bulk(el), E0, n=N, alpha_scale={el: math.exp(mid)}).eta()
        if eta > target:
            lo = mid
        else:
            hi = mid
    f = math.exp(0.5 * (lo + hi))
    return f, target, simulate(bulk(el), E0, n=N, alpha_scale={el: f}, seed=99).eta()


if __name__ == "__main__":
    out = {}
    for el in ELEMS:
        f, target, eta = fit(el)
        out[el] = round(f, 3)
        print(f"{el:3s} scale={f:.3f}  target={target:.3f}  calibrated eta={eta:.3f}")
    print("ALPHA_SCALE =", out)
