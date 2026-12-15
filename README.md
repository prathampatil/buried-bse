# Seeing buried structures with backscattered electrons

A small Monte Carlo simulator for backscattered electron (BSE) imaging of features buried
inside chips. It answers one question: at what beam energy and dose can you detect a feature
at a given depth? Built for MIC Hackathon 3 (December 2026).

## What it does now (day 1)

- Single-scattering Monte Carlo of electron trajectories (screened Rutherford elastic
  scattering, Joy-Luo stopping power), compiled with numba.
- Samples made of flat layers plus buried boxes: lines, gratings, vias, in Si, SiO2, Si3N4,
  with W, Cu, Ta, Au and more.
- Line scans of BSE yield across a buried feature, with statistical error bars.
- Energy-filtered yield (`Result.eta(e_min=...)`) for depth-selective BSE.

## Quick start

```bash
pip install -r requirements.txt
python -m pytest tests            # physics checks, ~5 s
PYTHONPATH=. python scripts/validate.py              # yield vs Z, range vs energy
PYTHONPATH=. python scripts/linescan_buried_line.py  # W line in Si, 4 depths x 4 energies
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

- **BSE yield vs Z**: within ~5% of Reuter's experimental fit for C to Cu. For heavy
  elements (W, Au) it is about 10-12% high. This is a known limit of the screened
  Rutherford cross section; Mott cross sections fix it (planned).
- **Penetration**: the deepest electron reaches 70-95% of the Kanaya-Okayama range,
  as expected (KO is an upper envelope).

## First result: a 50 nm W line in Si

![line scans](results/figures/linescans.png)

- At 25-100 nm depth the line is obvious at every energy; 10 keV gives the most contrast.
- At 250 nm only 20-30 keV still see it, with a much weaker, broader peak.
- At 500 nm the contrast is below the noise of 4000 electrons per pixel.
- Low energies lose deep features (electrons never get there); high energies lose contrast
  (the signal comes from a larger volume). The best energy grows with depth.

## Plan

1. Scenario and simulator (day 1) - done
2. Detectability maps: contrast-to-noise vs energy, depth, size and dose; minimum dose for
   Rose-criterion detection; edge-position precision (day 2)
3. Interactive demo and writeup (day 3)

## Limits

Amorphous targets only (no channeling), normal incidence by default, ideal detector
collecting every BSE, no secondary electrons, no charging.
