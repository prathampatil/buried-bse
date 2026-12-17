import numpy as np
import pytest

from bse_sim import kanaya_okayama_range, simulate
from bse_sim.geometry import Layer, Sample, bulk, buried_line


def reuter(Z):
    return -0.0254 + 0.016 * Z - 1.86e-4 * Z**2 + 8.3e-7 * Z**3


@pytest.mark.parametrize("el,Z,tol", [("C", 6, 0.02), ("Si", 14, 0.025), ("Cu", 29, 0.04)])
def test_bse_yield_matches_experiment(el, Z, tol):
    assert abs(simulate(bulk(el), 20, n=8000).eta() - reuter(Z)) < tol


def test_yield_increases_with_Z():
    etas = [simulate(bulk(m), 15, n=6000).eta() for m in ["C", "Si", "Cu", "W"]]
    assert etas == sorted(etas)


def test_penetration_below_kanaya_okayama():
    r = simulate(bulk("Si"), 10, n=4000)
    assert 0.6 < r.zmax.max() / kanaya_okayama_range("Si", 10) < 1.05


def test_big_box_equals_bulk():
    a = simulate(bulk("W"), 10, n=4000, seed=3).eta()
    b = simulate(buried_line(0, width=1e4, height=1e4, line="W"), 10, n=4000, seed=3).eta()
    assert a == b


def test_out_of_range_line_is_invisible():
    # 5 keV electrons cannot reach a line 1 um down in Si
    a = simulate(bulk("Si"), 5, n=4000, seed=5).eta()
    b = simulate(buried_line(1000), 5, n=4000, seed=5).eta()
    assert a == b


def test_shallow_line_is_bright():
    bg = simulate(bulk("Si"), 10, n=4000).eta()
    on = simulate(buried_line(25), 10, n=4000).eta()
    assert on > bg + 0.1


def test_layered_material_lookup():
    s = Sample([Layer("SiO2", 100), Layer("Si", np.inf)])
    assert s.material_at(0, 0, 50) == "SiO2"
    assert s.material_at(0, 0, 150) == "Si"
    assert s.material_at(0, 0, -1) is None


def test_calibrated_heavy_yield():
    assert abs(simulate(bulk("W"), 20, n=8000).eta() - reuter(74)) < 0.02


def test_paired_contrast_out_of_range_is_zero():
    from bse_sim.detect import evaluate
    r = evaluate(bulk("Si"), buried_line(1000), 5, n=3000)
    assert r.delta_eta == 0 and r.n_min == float("inf")


def test_deeper_needs_more_dose():
    from bse_sim.detect import evaluate
    a = evaluate(bulk("Si"), buried_line(50), 20, n=4000)
    b = evaluate(bulk("Si"), buried_line(300), 20, n=4000)
    assert a.n_min < b.n_min


def test_crb_scales_with_dose():
    from bse_sim.precision import crb
    xs = np.arange(-100, 101, 10.0)
    eta = 0.2 + 0.2 * np.exp(-xs**2 / 800)
    assert abs(crb(xs, eta, 100) / crb(xs, eta, 10000) - 10) < 1e-9


def test_recommender_picks_reachable_energy():
    from bse_sim.recommend import recommend
    rec = recommend(200, 50, energies=(3, 20), n=3000)
    assert rec.detectable and rec.E_keV == 20
    assert rec.dwell_ns > 0 and rec.without_filter_ns >= rec.dwell_ns


def test_se_yield_si_matches_lin_joy():
    # Lin & Joy (2005) Table 1: Si delta = 0.08 at 20 keV
    assert abs(simulate(bulk("Si"), 20, n=6000).delta() - 0.08) < 0.01


def test_se_rises_at_low_energy():
    assert simulate(bulk("Si"), 5, n=3000).delta() > simulate(bulk("Si"), 20, n=3000).delta()


def test_buried_line_se_needs_more_dose_than_bse():
    from bse_sim.detect import evaluate
    r = evaluate(bulk("Si"), buried_line(50), 10, n=4000, windows=[])
    assert 0 < r.se_contrast < r.contrast and r.n_min_se > r.n_min
