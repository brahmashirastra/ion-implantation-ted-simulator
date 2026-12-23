"""Invalid inputs are refused, and a dose at the amorphization threshold warns (D-38). One case per bound."""
import warnings

import numpy as np
import pytest

from implant_diffusion import damage, diffusivity, predep, profiles, solver, ted
from implant_diffusion.range_tables import build_implant_profile
from implant_diffusion.ted_anneal import AmorphizingDoseWarning, anneal_with_ted

X = np.linspace(0.0, 0.4, 201)

BAD = [
    lambda: diffusivity.intrinsic_diffusivity("boron", 1500.0),
    lambda: diffusivity.intrinsic_diffusivity("boron", -300.0),
    lambda: diffusivity.intrinsic_diffusivity("boron", float("nan")),
    lambda: diffusivity.ni_intrinsic(2000.0),
    lambda: diffusivity.effective_diffusivity("boron", 1000.0, -3.0),
    lambda: ted.tau_enhanced_s(800.0, 1e-5, -1e13),
    lambda: ted.tau_enhanced_s(800.0, 0.0, 1e13),
    lambda: ted.tau_enhanced_s(800.0, 1e-5, 1e13, depth_cm=0.0),
    lambda: ted.ted_dt_cm2("boron", 800.0, 1e-5, -1e13),
    lambda: profiles.gaussian_profile(X, -1e14, 0.1, 0.03),
    lambda: profiles.gaussian_profile(X, 1e14, 0.1, -0.03),
    lambda: solver.diffuse(X, np.ones_like(X), 1e-14, -10.0),
    lambda: predep.predep_dose_cm2(1e23, 1e-12),
    lambda: predep.predep_dose_cm2(1e20, -1e-12),
    lambda: damage.kinchin_pease(-100.0),
    lambda: damage.amorphization_dose_cm2(0.0),
    lambda: anneal_with_ted(X, np.ones_like(X), "boron", 800.0, -1.0, 1e-5, 5e13),
    lambda: anneal_with_ted(X, np.ones_like(X), "boron", 800.0, 1.0, 1e-5, -5e13),
]


@pytest.mark.parametrize("call", BAD, ids=range(len(BAD)))
def test_invalid_input_is_refused(call):
    with pytest.raises(ValueError):
        call()


def test_melting_point_itself_is_accepted():
    assert diffusivity.intrinsic_diffusivity("boron", 1417.0) > 0.0


def _anneal(dose, **kw):
    c0, info = build_implant_profile(X, "boron", 10.0, dose)
    return anneal_with_ted(X, c0, "boron", 800.0, 1.0, info["Rp_um"] * 1e-4, dose, **kw)[1]


def test_amorphizing_dose_warns_and_reports_threshold():
    """Boron at room temperature: Hofker 1975 p.11 (PDF p.19), a continuous amorphous layer needs > 1e17 cm^-2;
    eq 8.34's 1.6e15 is Hofker's 77 K value, so 3e15 must not warn (referee audit 2026-12-12, finding 5)."""
    with pytest.warns(AmorphizingDoseWarning):
        info = _anneal(1e17)
    assert info["amorphization_dose_cm2"] == 1e17
    with warnings.catch_warnings():
        warnings.simplefilter("error", AmorphizingDoseWarning)
        _anneal(3e15)
    assert 1e15 < damage.amorphization_dose_cm2(damage.NSN_B_100KEV_GIBBONS) < 2e15  # ICF text: "> 1e15"


def test_phosphorus_still_uses_eq_8_34():
    c0, info = build_implant_profile(X, "phosphorus", 30.0, 3e14)
    with pytest.warns(AmorphizingDoseWarning):
        out = anneal_with_ted(X, c0, "phosphorus", 800.0, 1.0, info["Rp_um"] * 1e-4, 3e14)[1]
    assert out["amorphization_dose_cm2"] == pytest.approx(
        damage.amorphization_dose_cm2(damage.NSN_P_100KEV_GIBBONS))


@pytest.mark.parametrize("dose,kw", [
    (5e13, {}),
    (3e15, {"depth_cm": 5e-6}),
    (3e15, {"supersaturation_override": 9.0, "supersaturation_duration_s": 1.0}),
])
def test_no_warning_below_threshold_or_outside_the_closed_form(dose, kw):
    with warnings.catch_warnings():
        warnings.simplefilter("error", AmorphizingDoseWarning)
        _anneal(dose, **kw)
