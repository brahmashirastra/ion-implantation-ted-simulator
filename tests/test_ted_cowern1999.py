"""Opt-in cowern1999 TED set for the box anneal (D-50, proposed; off by default).

Expectations cite Cowern et al. 1999, PRL 82, 4460 (doi 10.1103/PhysRevLett.82.4460), journal p.4462 (PDF p.3:
Q = 4.52 +/- 0.05 eV for D_I C_I*, E_fc = 0.8 eV with E_diss = 3.7 eV), or the box's mass balance derived in the
docstrings. The fitted prefactors S0 and A are design choices (D-50) and are not asserted against a printed value.
"""
import math

import numpy as np
import pytest

from implant_diffusion import ted
from implant_diffusion.adapters import kt_ev
from implant_diffusion.ted_anneal import anneal_with_ted

X = np.linspace(0.0, 1.0, 401)
C0 = 1e19 * np.exp(-0.5 * ((X - 0.2) / 0.07) ** 2)
RP = 0.2e-4


def test_default_is_unchanged_icf():
    a, ia = anneal_with_ted(X, C0, "boron", 800.0, 2100.0, RP, 1e14)
    b, ib = anneal_with_ted(X, C0, "boron", 800.0, 2100.0, RP, 1e14, ted_set="icf")
    assert np.array_equal(a, b) and ia == ib and ia["ted_set"] == "icf" == ted.DEFAULT_TED_SET


def test_energies_are_the_printed_cowern_values():
    """T1 against Cowern 1999 p.4462: Q = 4.52 eV, E_fc = 0.8 eV."""
    assert ted.COWERN1999_DIC_ENERGY_EV == 4.52
    assert ted.COWERN1999_S_ENERGY_EV == 0.8
    t1, t2 = 650.0, 750.0
    slope = -math.log(ted.cowern1999_transport_product(t2) / ted.cowern1999_transport_product(t1)) / (
        1.0 / kt_ev(t2) - 1.0 / kt_ev(t1))
    assert abs(slope - 4.52) < 1e-9


def test_budget_is_the_mass_balance():
    """Derivation: the store Q L leaves at D_I C_I* (S - 1) / L, so (S - 1) tau = Q L / D_I C_I* exactly."""
    for tc in (600.0, 800.0, 1000.0):
        s = ted.cowern1999_supersaturation(tc)
        tau = ted.cowern1999_tau_s(tc, RP, 1e14)
        want = 1e14 * RP / ted.cowern1999_transport_product(tc)
        assert abs((s - 1.0) * tau - want) / want < 1e-12


def test_duration_activation_is_e_diss():
    """Derivation: for S >> 1, tau ~ exp((Q - E_fc)/kT), and Cowern prints E_diss = Q - E_fc = 3.7 eV (p.4462)."""
    t1, t2 = 600.0, 650.0
    slope = math.log(ted.cowern1999_tau_s(t1, RP, 1e14) / ted.cowern1999_tau_s(t2, RP, 1e14)) / (
        1.0 / kt_ev(t1) - 1.0 / kt_ev(t2))
    assert abs(slope - 3.7) < 0.05


def test_physical_limits_below_si_melting():
    """S stays above 1 and tau stays finite and positive from 500 C to just below the Si melting point."""
    for tc in np.linspace(500.0, 1400.0, 19):
        assert ted.cowern1999_supersaturation(tc) > 1.0
        assert 0.0 < ted.cowern1999_tau_s(tc, RP, 1e14) < math.inf
    assert ted.cowern1999_tau_s(800.0, RP, 0.0) == 0.0


def test_set_runs_and_reports_itself():
    c, info = anneal_with_ted(X, C0, "boron", 800.0, 2100.0, RP, 1e14, ted_set="cowern1999")
    assert info["ted_set"] == "cowern1999" and "D-50" in info["supersaturation_source"]
    assert info["S"] == ted.cowern1999_supersaturation(800.0)
    assert info["tau_s"] == ted.cowern1999_tau_s(800.0, RP, 1e14)
    assert abs(np.trapezoid(c, X) - np.trapezoid(C0, X)) / np.trapezoid(C0, X) < 1e-6


def test_refusals():
    with pytest.raises(ted.TedSetError):
        anneal_with_ted(X, C0, "boron", 800.0, 60.0, RP, 1e14, ted_set="cowern")
    with pytest.raises(ted.TedSetError):
        anneal_with_ted(X, C0, "boron", 800.0, 60.0, RP, 1e14, ted_set=ted.TED_SETS["icf"])
    with pytest.raises(ValueError, match="box model only"):
        anneal_with_ted(X, C0, "boron", 800.0, 60.0, RP, 1e14, ted_set="cowern1999", clusters=True)
    with pytest.raises(ValueError, match="box model only"):
        anneal_with_ted(X, C0, "boron", 800.0, 60.0, RP, 1e14, ted_set="cowern1999",
                        ramp={"rate_c_per_min": 100.0})
