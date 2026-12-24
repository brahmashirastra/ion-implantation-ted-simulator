"""The views of the live page (src/implant_diffusion/views.py): their numbers are those of the package, of the notebook
figures (`interactive`) and of the README."""
from __future__ import annotations

import numpy as np
import pytest

from implant_diffusion import interactive as ix
from implant_diffusion import views

pytest.importorskip("matplotlib")


def number(text):
    return float(text.split()[0].replace("−", "-").replace("+", ""))


def dataset(view, i):
    return {r["key"]: r["cells"] for r in view["datasets"][i]["body"]}


@pytest.mark.parametrize("case", [
    ("boron", 40.0, 1e15, 1000.0, 600.0, 1e15, "caughey_thomas1967"), ("boron", 10.0, 5e13, 800.0, 120.0, 1e15, "caughey_thomas1967"),
    ("phosphorus", 60.0, 1e14, 950.0, 1800.0, 1e16, "masetti1983"), ("arsenic", 100.0, 1e14, 1050.0, 300.0, 1e15, "caughey_thomas1967")])
def test_implant_and_anneal_agrees_with_the_notebook_figure(case):
    fig, view = ix.implant_and_anneal(*case).result, views.implant_and_anneal(*case)
    rows = {r[0]: r[1] for r in view["tables"][0]["rows"]}
    assert view["plots"][0]["mark"]["x"] == pytest.approx(fig["xj_um"] * 1e3, rel=2e-3)
    assert number(rows["Sheet resistance"]) == pytest.approx(fig["rs_ohm_sq"], rel=6e-3)


def test_ted_switch_uses_intrinsic_diffusion_only():
    on, off = views.implant_and_anneal(temp_c=900, time_s=60), views.implant_and_anneal(temp_c=900, time_s=60, ted=False)
    assert off["plots"][0]["mark"]["x"] < on["plots"][0]["mark"]["x"]
    assert not any(t["title"] == "Transient enhanced diffusion" for t in off["tables"])


def test_no_junction_is_said_and_not_drawn():
    v = views.implant_and_anneal(dose_cm2=1e12, background_cm3=1e18)
    assert v["result"]["value"] == "none" and v["plots"][0]["mark"] is None and "below the background" in v["result"]["unit"]


@pytest.mark.parametrize("model,name", [("icf", "ICF"), ("gibbons", "Gibbons")])
def test_nist_rows_match_the_validation_figure(model, name):
    rp, drp = ix.nist_profile().ratios[name]
    cells = dataset(views.validation("nist-Rp", model), 1)
    assert number(cells["nist-Rp"][2]) == pytest.approx(100 * (rp - 1), abs=0.051)
    assert number(cells["nist-dRp"][2]) == pytest.approx(100 * (drp - 1), abs=0.051)


def test_suprem_junctions_match_the_readme():
    """README, Figure 19: 1.279 um (OED) against 1.040 um (two.dim); inert 457 against 456 nm."""
    cells = dataset(views.validation(), 2)
    assert cells["suprem-oxygen"][1:] == ["1279", "1040", "+23.0"]
    assert cells["suprem-inert"][1:3] == ["457", "456"]


def test_oxide_part_of_the_suprem_curve_is_not_drawn():
    """SUPREM-IV.GS keeps boron in the oxide it grew: silicon starts at 21.3 nm, and only silicon is compared."""
    s = next(q for q in views.validation("suprem-oxygen")["plots"][0]["series"] if q["role"] == "suprem")
    first = next(x for x, y in zip(s["x"], s["y"]) if y is not None)
    assert 21.0 < first < 30.0 and max(y for y in s["y"] if y is not None) < 3e18


def test_two_anneals_reproduce_figure_8_35():
    v = views.two_anneals()
    fig = [ix._crossing(ln.get_xdata(), ln.get_ydata(), 1e17) for ln in ix.ted_anneal().axes[0].lines[1:3]]
    assert number(v["result"]["value"]) == pytest.approx(fig[0] - fig[1], abs=1.0) and number(v["result"]["value"]) > 0


def test_drive_in_well_example():
    assert views.drive_in()["result"]["value"] == "867"            # 867 ohm/sq against the printed 900 (README)


def test_mask_contour_is_symmetric_about_a_window_and_closed():
    s = next(q for q in views.mask_edge(opening_nm=200)["plots"][0]["series"] if q["role"] == "model" and q["kind"] == "line")
    x, y = np.array(s["x"], float), np.array(s["y"], float)
    assert x.min() == pytest.approx(-x.max(), abs=1e-6) and x[0] == x[-1] and y[0] == y[-1]
    assert abs(x.max() - 100.0) < 5.0                              # half the peak sits near the mask edges


def test_refusals_are_returned_with_the_package_reason():
    assert "antimony" in views.implant_and_anneal(species="antimony", mobility_set="masetti1983")["refusal"]
    assert "Pearson" in views.moments_to_shape(gamma=2.0, beta=3.5)["refusal"]
    with pytest.raises(TypeError):
        views.mask_edge(nonsense=1)


def test_the_end_of_the_depth_grid_does_not_move_the_junction():
    """Own calculation: the same anneal on a much deeper grid. The first case moved by 2.8 % before the grid was extended."""
    for sp, energy, seconds in (("boron", 20.0, 10.0), ("phosphorus", 80.0, 600.0)):
        nb = 1e17
        near, deep = (views._anneal(sp, energy, 1e15, 1000.0, seconds, True, need) for need in (nb, nb * 1e-9))
        a, b = (views.junction_depth_on_grid(r[0], r[2], nb) for r in (near, deep))
        assert deep[0][-1] > near[0][-1] and a == pytest.approx(b, rel=2e-3)
