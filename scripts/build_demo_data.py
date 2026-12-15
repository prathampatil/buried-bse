"""Precompute everything the static demo page (docs/index.html) needs.

Writes docs/data/profiles.json (line profiles for every scenario x energy x depth),
docs/data/trajectories.json, docs/data/significance.json and docs/data/tables.json (detectability, size, precision).
Takes ~10 minutes. Usage: PYTHONPATH=. python scripts/build_demo_data.py [profiles|trajectories|tables|significance]
"""
import csv
import json
import pathlib
import sys

import numpy as np

from bse_sim import simulate
from bse_sim.geometry import bulk, buried_line
from bse_sim.mc import trajectories

ROOT = pathlib.Path(__file__).resolve().parents[1]
DATA = ROOT / "docs" / "data"
SCENARIOS = {
    "W_Si_50": dict(line="W", matrix="Si", width=50, label="50 nm W line in Si"),
    "W_Si_20": dict(line="W", matrix="Si", width=20, label="20 nm W line in Si"),
    "Cu_SiO2_50": dict(line="Cu", matrix="SiO2", width=50, label="50 nm Cu line in SiO₂"),
}
ENERGIES = [3, 5, 7.5, 10, 15, 20, 25, 30]
DEPTHS = [10, 25, 50, 75, 100, 150, 200, 300, 400, 600]
XR = list(np.arange(0.0, 251.0, 10.0))
N = 2000
SEED = 11


def profiles():
    out = dict(energies=ENERGIES, depths=DEPTHS, x=XR, n=N, scenarios={})
    for key, s in SCENARIOS.items():
        bg = {E: simulate(bulk(s["matrix"]), E, n=N, seed=SEED).eta() for E in ENERGIES}
        data = {}
        for d in DEPTHS:
            sample = buried_line(d, s["width"], s["width"], s["line"], s["matrix"])
            for E in ENERGIES:
                eta = [simulate(sample, E, n=N, x=x, seed=SEED).eta() for x in XR]
                data[f"{E}|{d}"] = [round(v, 5) for v in eta]
            print(key, d, flush=True)
        out["scenarios"][key] = dict(s, background={str(E): round(v, 5) for E, v in bg.items()}, eta=data)
    (DATA / "profiles.json").write_text(json.dumps(out))


def significance():
    """Paired Monte Carlo significance of the on-line contrast, same seed as profiles()."""
    from bse_sim.detect import evaluate
    out = {}
    for key, s in SCENARIOS.items():
        for d in DEPTHS:
            sample = buried_line(d, s["width"], s["width"], s["line"], s["matrix"])
            for E in ENERGIES:
                r = evaluate(bulk(s["matrix"]), sample, E, n=N, seed=SEED, windows=[])
                out[f"{key}|{E}|{d}"] = round(float(min(r.significance, 999.0)), 2)
    (DATA / "significance.json").write_text(json.dumps(out))


def trajs():
    out = {}
    for key, s in SCENARIOS.items():
        for d in [25, 100, 300]:
            sample = buried_line(d, s["width"], s["width"], s["line"], s["matrix"])
            for E in [5, 10, 20, 30]:
                paths, exit_E = trajectories(sample, E, n=40, max_points=400)
                thin = [p[:: max(1, len(p) // 100)] if len(p) > 100 else p for p in paths]
                thin = [np.vstack([q, p[-1:]]) for q, p in zip(thin, paths)]  # keep the end point
                out[f"{key}|{E}|{d}"] = dict(
                    paths=[[[int(round(x)), int(round(z))] for x, z in p] for p in thin],
                    bse=[bool(e >= 0.05) for e in exit_E])
    (DATA / "trajectories.json").write_text(json.dumps(out, separators=(",", ":")))


def read_csv(name):
    with open(ROOT / "results" / name) as f:
        rows = list(csv.DictReader(f))
    clean = []
    for r in rows:
        c = {}
        for k, v in r.items():
            try:
                fv = float(v)
                c[k] = fv if np.isfinite(fv) else None
            except ValueError:
                c[k] = v if v != "" else None
        clean.append(c)
    return clean


def tables():
    out = dict(detect_W_in_Si=read_csv("detectability_W_in_Si.csv"),
               detect_Cu_in_SiO2=read_csv("detectability_Cu_in_SiO2.csv"),
               size=read_csv("size_sweep.csv"), precision=read_csv("precision.csv"),
               validation=read_csv("validation.csv"))
    (DATA / "tables.json").write_text(json.dumps(out))


if __name__ == "__main__":
    DATA.mkdir(parents=True, exist_ok=True)
    what = sys.argv[1:] or ["tables", "trajectories", "profiles", "significance"]
    if "tables" in what:
        tables()
    if "trajectories" in what:
        trajs()
    if "profiles" in what:
        profiles()
    if "significance" in what:
        significance()
