"""Comparison with measurements the shipped range tables were not read from: Hofker 1975.

Pass bands were chosen on 2026-12-08, AFTER the deviations had been seen, so a pass is weaker evidence than a
blind test would be. Rows that miss are strict xfails: if a change makes one pass, the test says so.
Whether the older diffusivity sets drew on Kurtz's data is not fully traced (fair1981 did).
"""
from pathlib import Path

import numpy as np
import pytest
import yaml

from implant_diffusion import diffusivity as df
from implant_diffusion import range_tables as rt
from implant_diffusion import ted
from implant_diffusion.segregation import diffuse_with_moving_interface

DATA = yaml.safe_load((Path(__file__).parent / "data" / "hofker1975.yaml").read_text(encoding="utf-8"))
T4, T6 = DATA["table_4II"], DATA["table_6I"]

# IM-V1: the accuracy the Gibbons tabulation states for itself (read second-hand, not from its page).
BAND_RP, BAND_SIGMA, BAND_SKEW = 0.10, 0.20, 0.20
SKEW_MISSES = {50, 150, 200}


def _skew_case(e):
    mark = pytest.mark.xfail(strict=True, reason="LIMITATIONS: boron skewness too small") if e in SKEW_MISSES else ()
    return pytest.param(e, marks=mark)


@pytest.mark.parametrize("energy", sorted(T4["amorphous"]))
def test_gibbons_range_and_straggle(energy):
    rp_a, sigma_a, _ = T4["amorphous"][energy]
    rp, sigma, _, _ = rt.gibbons_moments("boron", energy)          # micrometres
    assert rp == pytest.approx(rp_a / T4["density_factor"] * 1e-4, rel=BAND_RP)
    assert sigma == pytest.approx(sigma_a / T4["density_factor"] * 1e-4, rel=BAND_SIGMA)


@pytest.mark.parametrize("energy", [_skew_case(e) for e in sorted(T4["amorphous"])])
def test_gibbons_skewness(energy):
    assert rt.gibbons_moments("boron", energy)[2] == pytest.approx(T4["amorphous"][energy][2], rel=BAND_SKEW)


# IM-V2: +1 transient enhanced diffusion, effective D over a 35 min anneal, within a factor of 2.5.
FACTOR, ANNEAL_S, ENERGY_KEV = 2.5, 35 * 60.0, 70.0


def _ted_case(dose, temp):
    miss = (dose, temp) == (1e15, 900)
    reason = "LIMITATIONS: no boron-interstitial clustering above solubility"
    return pytest.param(dose, temp, marks=pytest.mark.xfail(strict=True, reason=reason) if miss else ())


@pytest.mark.parametrize("dose,temp", [_ted_case(d, t) for d in (1e14, 1e15) for t in (900, 1000, 1100)])
def test_ted_effective_diffusivity(dose, temp):
    """At 1100 C the transient is negligible, so that row does not test TED."""
    rp_cm = rt.range_statistics("boron", ENERGY_KEV)[0] * 1e-4
    t_enh = min(ted.tau_enhanced_s(temp, rp_cm, dose), ANNEAL_S)
    d_eff = (ted.ted_dt_cm2("boron", temp, rp_cm, dose)
             + df.intrinsic_diffusivity("boron", temp) * (ANNEAL_S - t_enh)) / ANNEAL_S
    measured = T6["ted_1e14" if dose == 1e14 else "ted_1e15"][temp]
    assert measured / FACTOR <= d_eff <= measured * FACTOR


# IM-V4: intrinsic diffusivity within +/-14 % (about 10 % measurement and 10 % from +/-4 C furnace, in quadrature).
BAND_D = 0.14   # abs=0 everywhere: pytest's default absolute tolerance (1e-12) would pass any value near 1e-14
ROWS = [(col, t) for col in ("annealed", "kurtz") for t in sorted(T6[col])]


@pytest.mark.parametrize("column,temp", ROWS)
def test_fahey_diffusivity(column, temp):
    assert df.intrinsic_diffusivity("boron", temp, set="fahey1989_suprem") == pytest.approx(T6[column][temp],
                                                                                           rel=BAND_D, abs=0)


@pytest.mark.xfail(strict=True, reason="DISPUTES: the default icf set is 16-34 % below these measurements")
@pytest.mark.parametrize("column,temp", ROWS)
def test_default_diffusivity(column, temp):
    assert df.intrinsic_diffusivity("boron", temp, set="icf") == pytest.approx(T6[column][temp], rel=BAND_D, abs=0)


@pytest.mark.parametrize("kw", [{"time_s": -1.0}, {"t_ox0_um": -0.01}, {"c_ox0_cm3": -1.0}, {"h_cm_s": -1e-6}])
def test_moving_interface_refuses_negative_inputs(kw):
    """Physical limits, not a Hofker comparison."""
    args = {"x_um": np.linspace(0.0, 1.0, 101), "c0_cm3": np.full(101, 1e17), "d_cm2s": 1e-14, "time_s": 10.0,
            "species": "boron", "h_cm_s": 1e-6, "growth_rate_um_min": 0.001, **kw}
    with pytest.raises(ValueError, match="negative"):
        diffuse_with_moving_interface(**args)
