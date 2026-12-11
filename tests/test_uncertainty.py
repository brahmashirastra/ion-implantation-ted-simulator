"""Rigor layer R1, item 5: uncertainty from the sources, propagated to results."""
import numpy as np
import pytest

from implant_diffusion import diffusivity, provenance, uncertainty
from implant_diffusion.adapters import kt_ev


def test_nominal_matches_the_model():
    for sp in ("boron", "arsenic", "phosphorus"):
        r = uncertainty.intrinsic_diffusivity(sp, 1000.0)
        assert r.value == pytest.approx(diffusivity.intrinsic_diffusivity(sp, 1000.0), rel=1e-14)
    r = uncertainty.intrinsic_diffusivity("boron", 950.0, set="fair1981")
    assert r.value == pytest.approx(diffusivity.intrinsic_diffusivity("boron", 950.0, "fair1981"), rel=1e-14)


def test_unstated_uncertainties_are_listed_not_hidden():
    r = uncertainty.intrinsic_diffusivity("boron", 1000.0)
    # ICF Table 7.3 prints no uncertainty (page image checked in R1): the result says so instead of claiming precision
    assert r.sigma == 0.0
    assert set(r.unknown) == {"D0_pre", "D0_Ea", "Dp_pre", "Dp_Ea"}
    assert r.unknown["D0_pre"] == "not_stated"
    assert "no published uncertainty for 4 of 4 inputs" in r.summary()
    # fair1981 boron: Fair Table 7.2 (fair1981_ch7 PDF p.28) prints no uncertainty (page image read 2026-12-11)
    assert set(uncertainty.intrinsic_diffusivity("boron", 1000.0, "fair1981").unknown.values()) == {"not_stated"}


def test_linear_propagation_matches_monte_carlo(monkeypatch):
    # inject a stated 5 % on D0_pre and 0.02 eV on Dp_Ea to test the arithmetic (not a claim about the source)
    def fake(site, value):
        if site.endswith("/D0/0"):
            return 0.05, "stated"
        if site.endswith("/Dp/1"):
            return 0.02 / value, "stated"
        return 0.0, "not_stated"
    monkeypatch.setattr(provenance, "relative_sigma", fake)
    r = uncertainty.intrinsic_diffusivity("boron", 1000.0, sigma_temp_c=2.0)
    rng = np.random.default_rng(7)
    n = 200000
    t = diffusivity.ICF_TABLE_7_3["boron"]
    d0 = t["D0"][0] * (1 + 0.05 * rng.standard_normal(n))
    eap = t["Dp"][1] + 0.02 * rng.standard_normal(n)
    temp = 1000.0 + 2.0 * rng.standard_normal(n)
    kt = np.array([kt_ev(x) for x in temp])
    d = d0 * np.exp(-t["D0"][1] / kt) + t["Dp"][0] * np.exp(-eap / kt)
    assert r.sigma == pytest.approx(np.std(d), rel=0.03)
    assert set(r.contributions) == {"D0_pre", "Dp_Ea", "temp_c"}
