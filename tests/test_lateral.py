"""Milestone I5 (specs/I5_lateral.md): lateral parameter sources and the opening model.

Mask-edge rows (half peak, lateral decades) are in tests/test_masking.py.
"""
import math

import numpy as np
import pytest

from implant_diffusion import lateral
from implant_diffusion.lateral import (
    PLACEHOLDER_WARNING,
    furukawa_sigma_x_um,
    gibbons_dR_perp_um,
    hobler_sigma_x_um,
    lateral_factor,
    lateral_parameter,
    masked_implant_2d,
)


def _t2(computed, quoted, decimals):
    """Class T2: half a unit in the last quoted digit."""
    return abs(computed - quoted) <= 0.5 * 10.0 ** (-decimals) * (1 + 1e-12)


def test_opening_dose_conserved():
    """Benchmark: the lateral integral of the eq 2 factor over x equals the opening width 2a, up to the
    mask-edge half cell (Vol I ch03 acceptance test 2)."""
    for a, sigma in ((0.25, 0.0212), (0.05, 0.0212), (0.01, 0.04)):
        half = a + 12 * sigma
        n = 2 * int(round(half / 1e-4)) + 1
        x = np.linspace(-half, half, n)
        h = x[1] - x[0]
        f, info = lateral_factor(x, sigma_x=sigma, source="furukawa1972", a_um=a)
        assert info["geometry"] == "opening"
        integral = np.trapezoid(f, x)
        assert abs(integral - 2 * a) <= h / 2
        # symmetric about the centre (eq 2)
        assert np.allclose(f, f[::-1], rtol=0, atol=1e-14)


def test_sigma_x_vs_dRperp_not_interchangeable():
    """Benchmark: the wrong keyword for a source raises; both or neither raise (acceptance test 4)."""
    x = np.linspace(-0.1, 0.1, 5)
    with pytest.raises(ValueError, match="not interchangeable"):
        lateral_factor(x, sigma_x=0.0215, source="gibbons1975")
    with pytest.raises(ValueError, match="not interchangeable"):
        lateral_factor(x, dR_perp=0.0304, source="furukawa1972")
    with pytest.raises(ValueError, match="not interchangeable"):
        lateral_factor(x, dR_perp=0.0304, source="hobler1987")
    with pytest.raises(ValueError, match="exactly one"):
        lateral_factor(x, sigma_x=0.02, dR_perp=0.03, source="placeholder")
    with pytest.raises(ValueError, match="exactly one"):
        lateral_factor(x, source="placeholder")
    with pytest.raises(ValueError, match="unknown lateral source"):
        lateral_factor(x, sigma_x=0.02, source="srim")
    with pytest.raises(ValueError, match="tilt"):
        lateral_factor(x, sigma_x=0.02, source="placeholder", tilt_deg=7.0)
    # the two keywords give the same factor only through sigma_x = dR_perp / sqrt(2)
    f_d, i_d = lateral_factor(x, dR_perp=0.0304, source="gibbons1975")
    f_s, i_s = lateral_factor(x, sigma_x=0.0304 / math.sqrt(2.0), source="placeholder")
    assert np.allclose(f_d, f_s, rtol=1e-15, atol=0)
    assert i_d["lateral_parameter"] == "dR_perp" and i_s["lateral_parameter"] == "sigma_x"


def test_placeholder_flag_in_output():
    """Benchmark: a placeholder value carries `status: placeholder` into the output (acceptance test 5)."""
    _, info = lateral_factor(np.zeros(3), sigma_x=0.031, source="placeholder")
    assert info["status"] == "placeholder"
    assert any(w.startswith("status: placeholder") for w in info["warnings"])
    assert PLACEHOLDER_WARNING in info["warnings"]
    _, info2 = masked_implant_2d(np.zeros(3), np.ones(2), dR_perp=0.031, source="placeholder")
    assert info2["status"] == "placeholder" and PLACEHOLDER_WARNING in info2["warnings"]
    _, sourced = lateral_factor(np.zeros(3), **lateral_parameter("gibbons1975", "phosphorus", 50.0),
                                source="gibbons1975")
    assert sourced["status"] == "verified in print" and sourced["warnings"] == []
    assert lateral.DEFAULT_LATERAL_SOURCE == "gibbons1975"


def test_furukawa_table_values_p_40_60_100keV():
    """Benchmark: furukawa1972 sigma_x at P 40/60/100 keV is 17.5 / 24.9 / 39.3 nm: stored Angstrom equal the
    printed Table I(a) digits (T1) and the unit conversion is exact."""
    printed = {40.0: 175.0, 60.0: 249.0, 100.0: 393.0}
    for e, angstrom in printed.items():
        assert lateral.FURUKAWA_DX_ANGSTROM["phosphorus"][e] == angstrom
    assert furukawa_sigma_x_um("phosphorus", 40) == 0.0175
    assert furukawa_sigma_x_um("phosphorus", 60) == 0.0249
    assert furukawa_sigma_x_um("phosphorus", 100) == 0.0393
    assert lateral.FURUKAWA_DX_ANGSTROM["arsenic"] == {100.0: 146.0}
    # Furukawa p.138 Table I(a), page image: B* (Eisen S_e) 857 A, the row its footnote says fits experiment;
    # the LSS-stopping B row, 1267 A, is kept labelled (referee audit 2026-12-12, finding 7).
    assert lateral.FURUKAWA_DX_ANGSTROM["boron"] == {100.0: 857.0}
    assert lateral.FURUKAWA_DX_BORON_LSS_ANGSTROM == {100.0: 1267.0}


def test_furukawa_interp_p50keV_21p2nm():
    """Benchmark (T-I5-1 resolved): linear interpolation between table energies gives P 50 keV sigma_x 21.2 nm
    and x sqrt2 30.0 nm (own calc tcad-plan figures/src/lateral_spread.py; class T2); no extrapolation below
    40 keV."""
    s = furukawa_sigma_x_um("phosphorus", 50) * 1e3
    assert _t2(s, 21.2, 1)
    assert _t2(s * math.sqrt(2.0), 30.0, 1)
    for e in (30, 39.9, 100.1):
        with pytest.raises(ValueError, match="refusing to extrapolate"):
            furukawa_sigma_x_um("phosphorus", e)
    with pytest.raises(ValueError, match="refusing to extrapolate"):
        furukawa_sigma_x_um("arsenic", 80)


def test_gibbons_default_source_values_and_range():
    """The default source (D-5): Gibbons column is dR_perp, used as dR_perp; table values equal the registry
    digits (T1); log-log interpolation inside 20-150 keV, refusal outside (D-19)."""
    assert lateral.GIBBONS_DRPERP_UM["phosphorus"][50.0] == 0.0304
    assert gibbons_dR_perp_um("phosphorus", 50) == 0.0304
    assert lateral_parameter("gibbons1975", "phosphorus", 50) == {"dR_perp": 0.0304}
    g = gibbons_dR_perp_um("phosphorus", 75)
    assert 0.0304 < g < 0.0560
    for e in (10, 151):
        with pytest.raises(ValueError, match="refusing to extrapolate"):
            gibbons_dR_perp_um("boron", e)


def test_hobler_negative_sigma_refused():
    """Benchmark: Hobler B 100 keV at z' = 2 gives a negative sigma_x and is refused (T8); outside
    10-300 keV refused."""
    with pytest.raises(ValueError, match="refused"):
        hobler_sigma_x_um("boron", 100, 2.0)
    with pytest.raises(ValueError, match="refused"):
        lateral_parameter("hobler1987", "boron", 100, z_over_rp=2.0)
    with pytest.raises(ValueError, match="10-300 keV"):
        hobler_sigma_x_um("phosphorus", 5, 1.0)
    _, info = lateral_factor(np.zeros(2), **lateral_parameter("hobler1987", "phosphorus", 50, z_over_rp=1.0),
                             source="hobler1987")
    assert info["status"] == "second-hand" and lateral.HOBLER_WARNING in info["warnings"]


@pytest.mark.skip(reason="T-I5-2, C-41: Hobler coefficients second-hand (one reader); appB z'=1 values stay a "
                         "printed cross-check, not asserted (spec Acceptance)")
def test_hobler_sigma_x_z1_appB_values():
    expected_nm = {("boron", 100): 90, ("phosphorus", 50): 23.5, ("phosphorus", 100): 40.1, ("arsenic", 100): 17.5}
    for (sp, e), nm in expected_nm.items():
        assert abs(hobler_sigma_x_um(sp, e, 1.0) * 1e3 - nm) <= 0.05
