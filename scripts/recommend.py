"""Command-line settings advisor.

Example:
  PYTHONPATH=. python scripts/recommend.py --depth 200 --width 30 --line W --matrix Si --current 0.5 --efficiency 0.3
"""
import argparse

from bse_sim.recommend import recommend

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("--depth", type=float, required=True, help="nm from the surface to the top of the line")
p.add_argument("--width", type=float, default=50.0, help="line width, nm")
p.add_argument("--height", type=float, default=None, help="line height, nm (default: = width)")
p.add_argument("--line", default="W")
p.add_argument("--matrix", default="Si")
p.add_argument("--current", type=float, default=1.0, help="beam current, nA")
p.add_argument("--efficiency", type=float, default=1.0, help="fraction of BSE the detector counts")
p.add_argument("-n", type=int, default=10000, help="electrons per simulation")
a = p.parse_args()

rec = recommend(a.depth, a.width, a.height, a.line, a.matrix, a.current, a.efficiency, n=a.n)
print(f"{'keV':>5} {'contrast':>9} {'dwell ns':>10} {'filtered ns':>12}  filter keV")
for t in rec.table:
    lo, hi = t["filter_keV"]
    print(f"{t['E_keV']:>5g} {100 * t['contrast']:>8.1f}% {t['dwell_ns']:>10.3g} {t['dwell_ns_filtered']:>12.3g}  {lo:.1f}-{hi:.1f}")
print()
print(rec.summary())
