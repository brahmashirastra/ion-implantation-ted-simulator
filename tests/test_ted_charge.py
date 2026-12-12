"""Opt-in charged-interstitial correction to the box TED duration (D-51, proposed; off by default).

Expectations cite the levels printed in Giles 1991, J. Electrochem. Soc. 138, 1160 (doi 10.1149/1.2085734), PDF p.6
(E_C - E_I- = 0.09 eV, E_I+ - E_V = 0.34 eV), or derivations from the charge-state sum and the box mass balance
written in the ted_charge docstring. No expectation is the code's own output.
"""
import math

import numpy as np
import pytest

from implant_diffusion import ted_charge as tc
from implant_diffusion.adapters import kt_ev
from implant_diffusion.diffusivity import ni_intrinsic
from implant_diffusion.ted_anneal import anneal_with_ted

X = np.linspace(0.0, 1.0, 401)
C0 = 1e19 * np.exp(-0.5 * ((X - 0.2) / 0.07) ** 2)
RP = 0.2e-4


def test_levels_are_giles_printed_values():
    assert tc.GILES1991_ACCEPTOR_LEVEL_EV == 0.09
    assert tc.GILES1991_DONOR_LEVEL_EV == 0.34


@pytest.mark.parametrize("sp", ["boron", "phosphorus"])
def test_default_is_unchanged(sp):
    a, ia = anneal_with_ted(X, C0, sp, 800.0, 2100.0, RP, 1e14)
    b, ib = anneal_with_ted(X, C0, sp, 800.0, 2100.0, RP, 1e14, charged_interstitials=None)
    assert np.array_equal(a, b) and ia == ib and "ci_charge_ratio" not in ia


def test_ratio_is_one_at_intrinsic():
    """Derivation: at n = n_i every term of the sum equals its intrinsic value, so the ratio is exactly 1."""
    for t in (700.0, 900.0, 1100.0):
        assert abs(float(tc.ci_ratio_local(t, 1.0)) - 1.0) < 1e-15
    low = 1e12 * np.exp(-0.5 * ((X - 0.2) / 0.07) ** 2)   # far below n_i: intrinsic region
    for sp in ("boron", "phosphorus"):
        assert abs(tc.ci_ratio(900.0, X, low, sp) - 1.0) < 1e-5   # first order in C / n_i ~ 1e-7


def test_hand_evaluation_at_one_point():
    """Derivation: evaluate the sum by hand with the printed levels at 800 C and n = 10 n_i."""
    t = 800.0
    tk = t + 273.15
    eg = 1.17 - 4.73e-4 * tk * tk / (tk + 636.0)
    kt = kt_ev(t)
    bm = math.exp(-(eg / 2 - 0.09) / kt)
    bp = math.exp((0.34 - eg / 2) / kt)
    want = (1 + 10 * bm + bp / 10) / (1 + bm + bp)
    assert abs(float(tc.ci_ratio_local(t, 10.0)) - want) / want < 1e-12


def test_sign_acceptor_up_donor_down_at_800c():
    """Derivation: the donor level (0.34 eV above E_V) lies closer to midgap than the acceptor level (0.09 eV below
    E_C), so at 800 C I+ outweighs I- (b+ > b-); a p-type region raises total C_I*, an n-type one lowers it."""
    g_b = tc.ci_ratio(800.0, X, C0, "boron")
    g_p = tc.ci_ratio(800.0, X, C0, "phosphorus")
    assert g_b > 1.0 > g_p > 0.0


def test_tau_divides_by_the_ratio():
    """Derivation: the store drains at D_I C_I*(n) (S - 1) / L, so tau(n) = tau(n_i) / ratio."""
    for sp in ("boron", "phosphorus"):
        for ts in (None, "cowern1999"):
            _, base = anneal_with_ted(X, C0, sp, 800.0, 2100.0, RP, 1e14, ted_set=ts)
            _, q = anneal_with_ted(X, C0, sp, 800.0, 2100.0, RP, 1e14, ted_set=ts, charged_interstitials=True)
            assert abs(q["tau_s"] * q["ci_charge_ratio"] - base["tau_s"]) / base["tau_s"] < 1e-12
            assert q["S"] == base["S"]


def test_active_cap_reduces_the_correction():
    """Derivation: capping the dopant that counts toward carriers moves n toward n_i, so the ratio moves toward 1."""
    g = tc.ci_ratio(800.0, X, C0, "boron")
    g_cap = tc.ci_ratio(800.0, X, C0, "boron", active_cap_cm3=3e18)
    assert 1.0 < g_cap < g


def test_physical_limits():
    """Ratio stays finite and positive from 500 C to just below the Si melting point (1414 C)."""
    for t in np.linspace(500.0, 1400.0, 19):
        assert ni_intrinsic(t) > 0
        for sp in ("boron", "phosphorus"):
            g = tc.ci_ratio(t, X, C0, sp)
            assert 0.0 < g < math.inf


@pytest.mark.parametrize("opt,err", [
    ({"weighting": "mean"}, tc.ChargedInterstitialError),
    ({"bogus": 1}, tc.ChargedInterstitialError),
    ({"donor_level_ev": 1.5}, tc.ChargedInterstitialError),
    ({"active_cap_cm3": -1.0}, tc.ChargedInterstitialError),
    ("yes", tc.ChargedInterstitialError),
])
def test_bad_options_refused(opt, err):
    with pytest.raises(err):
        anneal_with_ted(X, C0, "boron", 800.0, 2100.0, RP, 1e14, charged_interstitials=opt)


def test_refused_with_ramp_and_clusters():
    with pytest.raises(ValueError, match="D-51"):
        anneal_with_ted(X, C0, "boron", 800.0, 2100.0, RP, 1e14, charged_interstitials=True, ramp={})
    with pytest.raises(ValueError, match="D-51"):
        anneal_with_ted(X, C0, "boron", 800.0, 2100.0, RP, 1e14, charged_interstitials=True, clusters=True)


def test_unknown_species_refused():
    with pytest.raises(tc.ChargedInterstitialError):
        tc.ci_ratio(800.0, X, C0, "germanium")
