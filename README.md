# Seeing buried structures with backscattered electrons

A small Monte Carlo simulator for backscattered electron (BSE) imaging of features buried
inside chips. It answers one question: at what beam energy and dose can you detect a feature
at a given depth? Built for MIC Hackathon 3 (December 2026).

## Interactive demo

`docs/index.html` is a static page (no server needed): pick a buried structure, beam energy,
depth and dose, and see a simulated BSE image with shot noise, the line scan, electron
trajectories, the settings advisor and the detectability maps. Host it with GitHub Pages
from the `docs/` folder. To view it locally:

```bash
cd docs && python -m http.server 8000   # then open http://localhost:8000
```

Regenerate its data from the repo root with `PYTHONPATH=. python scripts/build_demo_data.py` (~25 min).

## What it does

- Single-scattering Monte Carlo of electron trajectories (screened Rutherford elastic
  scattering, Joy-Luo stopping power), compiled with numba.
- Samples made of flat layers plus buried boxes: lines, gratings, vias, in Si, SiO2, Si3N4,
  with W, Cu, Ta, Au and more.
- Line scans of BSE yield across a buried feature, with statistical error bars.
- Energy-filtered yield (`Result.eta(e_min=...)`) for depth-selective BSE.
- Detectability (`bse_sim.detect.evaluate`): contrast, contrast-to-noise and the minimum
  electrons per pixel to see a feature (Rose criterion), with and without an energy filter.
  Background and feature runs share random streams per electron, so tiny contrasts from deep
  features are measured with low Monte Carlo noise.

## Quick start

```bash
pip install -r requirements.txt
python -m pytest tests            # physics checks, ~5 s
PYTHONPATH=. python scripts/validate.py              # yield vs Z, range vs energy
PYTHONPATH=. python scripts/linescan_buried_line.py  # W line in Si, 4 depths x 4 energies
PYTHONPATH=. python scripts/detectability_map.py     # energy x depth maps, ~6 min (--quick: ~1 min)
PYTHONPATH=. python scripts/edge_precision.py         # line position precision, ~2 min
PYTHONPATH=. python scripts/size_sweep.py             # 10-100 nm lines, ~1 min
PYTHONPATH=. python scripts/se_vs_bse.py              # SE vs BSE detectability, ~1 min
PYTHONPATH=. python scripts/calibrate_se.py          # refit SE parameters, ~2 min
PYTHONPATH=. python scripts/calibrate.py             # refit heavy-element screening factors
```

```python
from bse_sim import simulate, line_scan
from bse_sim.geometry import buried_line
import numpy as np

sample = buried_line(depth=100, width=50, height=50, line="W", matrix="Si")
eta, err, _ = line_scan(sample, E0=20, xs=np.arange(-200, 201, 20), n=5000)
```

## Validation

![validation](results/figures/validation.png)

- **BSE yield vs Z**: plain screened Rutherford scattering reads 10-12% high for W and Au,
  a known limit of that model (Mott cross sections are the full fix). The screening
  parameter is scaled per element (`materials.ALPHA_SCALE`, fitted at 20 keV by
  `scripts/calibrate.py`) so bulk yields match Reuter's experimental fit within ~2% at
  10-30 keV, and within ~10% at 5 keV.
- **Penetration**: the deepest electron reaches 80-95% of the Kanaya-Okayama range,
  as expected (KO is an upper envelope).

## First result: a 50 nm W line in Si

![line scans](results/figures/linescans.png)

- At 25-100 nm depth the line is obvious at every energy; 10 keV gives the most contrast.
- At 250 nm only 20-30 keV still see it, with a much weaker, broader peak.
- At 500 nm the contrast is below the noise of 4000 electrons per pixel.
- Low energies lose deep features (electrons never get there); high energies lose contrast
  (the signal comes from a larger volume). The best energy grows with depth.

## Detectability maps

![detectability](results/figures/detectability.png)

Minimum electrons per pixel to see a 50x50 nm line at CNR = 5, for every beam energy and depth.
The white line marks the best energy at each depth.

| Depth | W in Si: best keV, e-/px | Cu in SiO2: best keV, e-/px |
|---|---|---|
| 25 nm | 10 keV, 33 | 7.5 keV, 75 |
| 100 nm | 15 keV, 98 | 10 keV, 300 |
| 300 nm | 20 keV, 1,100 | 15 keV, 7,100 |
| 600 nm | 20 keV, 11,000 | 20 keV, 100,000 |
| 1000 nm | 30 keV, 92,000 | 30 keV, ~1,000,000 |

- The best energy rises with depth: just enough to reach the feature, no more.
- Cu in SiO2 needs 3-10x the dose of W in Si: Cu/SiO2 has less Z contrast.
- An energy filter on the BSE detector saves 1.2-2x dose. Shallow features prefer
  low-loss (high-energy) BSE; at 10 keV a feature 300 nm down prefers the low-energy ones.
- At 1 nA, 1000 electrons per pixel is 160 ns. These numbers assume an ideal detector,
  so a real one needs proportionally more.
- The filter is picked as the best of 19 windows, which biases it slightly optimistic.

## Feature size

![size](results/figures/size_sweep.png)

Square W lines in Si, 10-100 nm. Dose needed scales steeply with size once the
feature is deep: at 300 nm depth a 10 nm line needs ~400,000 electrons per pixel, a
100 nm line only ~170. Smaller features also favour lower energies, because a smaller
interaction volume keeps the contrast up.

| Depth | 10 nm | 20 nm | 50 nm | 100 nm |
|---|---|---|---|---|
| 25 nm | 5 keV, 180 | 7.5 keV, 68 | 10 keV, 32 | 15 keV, 26 |
| 100 nm | 15 keV, 6,500 | 10 keV, 760 | 10 keV, 98 | 15 keV, 36 |
| 300 nm | 15 keV, 400,000 | 20 keV, 26,000 | 20 keV, 1,100 | 20 keV, 170 |

## Secondary electrons vs backscattered electrons

![SE vs BSE](results/figures/se_vs_bse.png)

Each step of every trajectory now also makes secondary electrons (SE): one per epsilon eV
deposited, escaping with probability 0.5 exp(-z/lambda) from depth z (the semi-empirical
model of Lin & Joy, Surf. Interface Anal. 37, 895 (2005), doi:10.1002/sia.2107). This counts
both SE made by the beam on the way in (SE1) and SE made by backscattered electrons on the
way out (SE2). `Result.delta()` is the SE yield; `evaluate()` also returns SE contrast and dose.

- **Calibration** (`scripts/calibrate_se.py`, `results/figures/se_validation.png`): lambda is
  taken from Lin & Joy's table and epsilon refitted so yields match their 20 keV values.
  For Si, the energy dependence then follows their universal curve within ~15% from 5 to
  30 keV. For heavy metals the two published references disagree by 3-4x at 20 keV, and the
  model reads ~2x high at 2 keV, so W/Cu/Au SE yields are uncertain. That matters little
  here: SE escape from the top 1-3 nm, which is silicon for every buried line.
  SiO2 and Si3N4 SE parameters are typical values, not calibrated.
- **Result**: SE see a buried line only second-hand, through the extra BSE leaving above it,
  so SE contrast is 3-4x weaker. With ideal detectors, imaging a buried W line with SE
  needs 10-20x the dose that BSE needs, at every depth. The SE line scan is about as sharp
  as the BSE one.
- Not modelled: SE from the chamber or pole piece (SE3), detector collection geometry,
  and charging, which changes SE yields strongly on insulators.

## Settings advisor

The simulator as a digital twin that picks imaging settings before you image:

```bash
PYTHONPATH=. python scripts/recommend.py --depth 200 --width 30 --line W --matrix Si --current 0.5 --efficiency 0.3
# Use 20 keV, accept BSE between 14.0 and 20.0 keV, dwell 996 ns/px (no filter: 1.75e+03 ns/px). Contrast +30.4%.
```

It tries each beam energy, picks the one with the shortest dwell for CNR = 5, and
suggests a BSE energy window. `--efficiency` accounts for a real detector counting only
part of the BSE.

## Position precision (overlay-style metrology)

![precision](results/figures/precision.png)

How precisely a line scan locates a buried line, from the Cramer-Rao bound on its
position with 1000 electrons per 10 nm pixel (`bse_sim/precision.py`). Crosses are
fits to 300 simulated noisy scans; they agree with the bound within ~20%, the residual
coming from the 10 nm template sampling.

- A W line 25 nm down is placed to ~0.6 nm, 100 nm down to ~1.1 nm, 300 nm down to ~5 nm.
- The best energy for precision is close to the best energy for detection; going higher
  blurs the edges and loses precision.
- Cu in SiO2 is 1.5-3x worse than W in Si at the same dose.
- Precision scales as 1/sqrt(dose): 4x the dose halves sigma.

## Plan

1. Scenario and simulator (day 1) - done
2. Detectability maps: contrast-to-noise vs energy, depth, size and dose; minimum dose for
   Rose-criterion detection; edge-position precision; settings advisor (day 2) - done
3. Interactive demo (docs/) - done; writeup (day 3)

## Limits

Amorphous targets only (no channeling), normal incidence by default, ideal detector
collecting every BSE, simple semi-empirical secondary electrons (no SE cascade), no charging.
