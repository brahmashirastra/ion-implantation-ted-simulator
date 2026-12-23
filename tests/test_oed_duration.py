"""An external supersaturation (oxidation-enhanced diffusion) acts for the duration it is given, as its own phase
beside the implant's eq 8.43 transient (referee audit 2026-12-12, finding 1: before the fix it lasted only tau).

Expectation by derivation, not from the code's output: for boron, f_I = 1 (ICF Table 7.4), so eq 7.52 with the
frozen vacancy model gives D_eff = D* S. With the excesses of the transient (S_ted for tau) and the external
source (S_ext for t_ext) added, the total budget is Dt = D* [T + (S_ted - 1) tau + (S_ext - 1) t_ext]. A Gaussian
far from both boundaries keeps its shape, and the second moment grows by exactly 2 Dt (also exactly for the
explicit three-point scheme, whose discrete Laplacian adds 2 D dt to the variance each step).
"""
import numpy as np
import pytest

from implant_diffusion.diffusivity import intrinsic_diffusivity
from implant_diffusion.ted import supersaturation, tau_enhanced_s
from implant_diffusion.ted_anneal import anneal_with_ted

X = np.linspace(0.0, 3.0, 3001)
RP_UM, DRP_UM, DOSE = 1.5, 0.05, 1e13


def _gauss():
    return DOSE / (np.sqrt(2 * np.pi) * DRP_UM * 1e-4) * np.exp(-0.5 * ((X - RP_UM) / DRP_UM) ** 2)


def _variance_cm2(c):
    q = np.trapezoid(c, X)
    m = np.trapezoid(c * X, X) / q
    return np.trapezoid(c * (X - m) ** 2, X) / q * 1e-8


@pytest.mark.parametrize("s_ext,t_ext", [(3.0, 1800.0), (9.27, 3600.0), (2.0, 0.0)])
def test_budget_matches_the_derivation(s_ext, t_ext):
    temp, total = 1000.0, 3600.0
    c, info = anneal_with_ted(X, _gauss(), "boron", temp, total, RP_UM * 1e-4, DOSE,
                              supersaturation_override=s_ext, supersaturation_duration_s=t_ext)
    d = intrinsic_diffusivity("boron", temp)
    tau = tau_enhanced_s(temp, RP_UM * 1e-4, DOSE)
    dt_expected = d * (total + (supersaturation(temp) - 1.0) * tau + (s_ext - 1.0) * t_ext)
    grown = _variance_cm2(c) - _variance_cm2(_gauss())
    assert grown == pytest.approx(2 * dt_expected, rel=1e-6)
    assert np.trapezoid(c, X) == pytest.approx(np.trapezoid(_gauss(), X), rel=1e-10)
    assert info["t_external_s"] == t_ext


def test_zero_duration_is_the_plain_transient():
    a, _ = anneal_with_ted(X, _gauss(), "boron", 900.0, 600.0, RP_UM * 1e-4, DOSE)
    b, _ = anneal_with_ted(X, _gauss(), "boron", 900.0, 600.0, RP_UM * 1e-4, DOSE,
                           supersaturation_override=5.0, supersaturation_duration_s=0.0)
    assert np.max(np.abs(a - b)) <= 1e-9 * np.max(a)


@pytest.mark.parametrize("kw", [{"supersaturation_override": 9.27},
                                {"supersaturation_duration_s": 60.0},
                                {"supersaturation_override": 9.27, "supersaturation_duration_s": 7200.0},
                                {"supersaturation_override": 9.27, "supersaturation_duration_s": -1.0},
                                {"supersaturation_override": 0.0, "supersaturation_duration_s": 60.0}])
def test_incomplete_or_impossible_external_phase_is_refused(kw):
    with pytest.raises(ValueError):
        anneal_with_ted(X, _gauss(), "boron", 1000.0, 3600.0, RP_UM * 1e-4, DOSE, **kw)
