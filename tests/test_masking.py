"""Pytest port of the masking.py numbered self-test (milestone I1).

One test per numbered check of the legacy `__main__` block, now `implant_diffusion.masking._selftest`;
the assertions and tolerances run unchanged inside that function (see tests/selftest_harness.py).
"""
import pytest
from selftest_harness import selftest_run

MODULE = "masking"


@pytest.fixture(scope="module")
def run():
    return selftest_run(MODULE)


def test_masking_check_1(run):
    run.assert_check_passed("1")


def test_masking_check_2(run):
    run.assert_check_passed("2")


def test_masking_check_3(run):
    run.assert_check_passed("3")


def test_masking_check_4(run):
    run.assert_check_passed("4")


def test_masking_check_5(run):
    run.assert_check_passed("5")


def test_masking_check_6(run):
    run.assert_check_passed("6")


def test_masking_check_7(run):
    run.assert_check_passed("7")


def test_masking_check_8(run):
    run.assert_check_passed("8")


def test_masking_check_9(run):
    run.assert_check_passed("9")


# Milestone I5 (specs/I5_lateral.md): mask-edge rows of the benchmark table.
import math  # noqa: E402

import numpy as np  # noqa: E402
from scipy.special import erfcinv  # noqa: E402

from implant_diffusion.lateral import lateral_distance_um, masked_implant_2d  # noqa: E402
from implant_diffusion.profiles import gaussian_profile  # noqa: E402
from implant_diffusion.range_tables import GIBBONS_LSS  # noqa: E402

# Vol I ch03 Fig F9 conditions: P 50 keV, dose 1e15 cm^-2 (illustrative), Gaussian depth profile from the
# repo's Gibbons transcription, lateral sigma 31 nm as a flagged placeholder (own calc F9_masked_implant.py).
F9_SPECIES, F9_ENERGY_KEV, F9_DOSE_CM2, F9_SIGMA_UM = "phosphorus", 50, 1.0e15, 0.031
F9_DISTANCES_NM = {0.1: 39.7, 0.01: 72.1, 0.001: 95.8}


def _t2(computed, quoted, decimals):
    """Class T2: half a unit in the last quoted digit."""
    return abs(computed - quoted) <= 0.5 * 10.0 ** (-decimals) * (1 + 1e-12)


def test_mask_edge_is_half_peak():
    """Benchmark: C(0, y) / C1D(y) = 0.5 to 1e-12 for any sigma_x (Vol I ch03 acceptance test 1; eq 1)."""
    rp, drp, _ = GIBBONS_LSS[F9_SPECIES][F9_ENERGY_KEV]
    y = np.linspace(0.0, 0.14, 351)
    c1d = gaussian_profile(y, F9_DOSE_CM2, rp, drp)
    for sigma in (0.001, 0.0155, F9_SIGMA_UM, 0.0465, 0.5):
        c2d, info = masked_implant_2d(np.array([-0.05, 0.0, 0.05]), c1d, sigma_x=sigma, source="placeholder")
        assert np.all(np.abs(c2d[:, 1] / c1d - 0.5) <= 1e-12)
    # and at y = Rp against the analytic peak (F9 caption: C(0)/Cpeak = 0.5 exactly)
    cp = F9_DOSE_CM2 / (math.sqrt(2.0 * math.pi) * drp * 1e-4)
    c_rp = gaussian_profile(np.array([rp]), F9_DOSE_CM2, rp, drp)
    c2d, _ = masked_implant_2d(np.array([0.0]), c_rp, sigma_x=F9_SIGMA_UM, source="placeholder")
    assert abs(c2d[0, 0] / cp - 0.5) <= 1e-12


def test_lateral_decades_scale_linearly_with_dRperp():
    """Benchmark: 0.1 / 0.01 / 0.001 distances under the mask for the 31 nm placeholder are 39.7, 72.1,
    95.8 nm (own calc F9_masked_implant.py; class T2, T-I5-3 resolved), and scale linearly with the lateral
    value (identity, class T6)."""
    for level, quoted_nm in F9_DISTANCES_NM.items():
        d_nm = lateral_distance_um(level, sigma_x_um=F9_SIGMA_UM) * 1e3
        assert _t2(d_nm, quoted_nm, 1), (level, d_nm)
        # independent inverse (scipy) and the edge factor evaluated back at that distance
        assert abs(d_nm - math.sqrt(2.0) * F9_SIGMA_UM * 1e3 * erfcinv(2 * level)) <= 1e-9 * d_nm
        c2d, _ = masked_implant_2d(np.array([-d_nm * 1e-3]), np.array([1.0]), sigma_x=F9_SIGMA_UM,
                                   source="placeholder")
        assert abs(c2d[0, 0] - level) <= 1e-10 * level
        for scale in (0.5, 1.5):
            d_s = lateral_distance_um(level, sigma_x_um=F9_SIGMA_UM * scale) * 1e3
            assert abs(d_s - scale * d_nm) <= 1e-10 * d_nm


# Referee audit, Dec 12, findings 2 and 3. Expectations by construction, not from the code's output:
# eq 8.19 is the whole oxide loss, so the dose in the silicon equals it (one loss, not two), and the
# silicon-equivalent thickness is t_ox Rp_Si / Rp_SiO2 with both ranges from the same Gibbons tables.
import numpy as np  # noqa: E402

from implant_diffusion.masking import screen_oxide_profile, transmitted_dose_cm2  # noqa: E402
from implant_diffusion.range_tables import GIBBONS_LSS, GIBBONS_SIO2, sio2_range_statistics  # noqa: E402


@pytest.mark.parametrize("sp,e", [("arsenic", 50.0), ("phosphorus", 30.0), ("antimony", 100.0), ("boron", 30.0)])
def test_screen_oxide_takes_the_oxide_loss_once(sp, e):
    x = np.linspace(0.0, 2.0, 20001)
    c, info = screen_oxide_profile(x, sp, e, 1e15, 0.020)
    rp_ox, drp_ox = sio2_range_statistics(sp, e)
    q_819 = transmitted_dose_cm2(1e15, 0.020, rp_ox, drp_ox)
    assert np.trapezoid(c, x) * 1e-4 == pytest.approx(q_819, rel=1e-5)  # trapezoid error at the truncated surface


@pytest.mark.parametrize("sp", ["antimony", "arsenic", "boron", "phosphorus"])
def test_equivalent_thickness_uses_one_stopping_model(sp):
    e = 100.0
    _, info = screen_oxide_profile(np.linspace(0, 1, 1001), sp, e, 1e15, 0.020)
    rp_si = GIBBONS_LSS[sp][100][0]   # Gibbons Si sheet, 100 keV row
    rp_ox = GIBBONS_SIO2[sp][100][0]  # Gibbons SiO2 sheet, 100 keV row
    assert info["t_equivalent_um"] == pytest.approx(0.020 * rp_si / rp_ox, rel=1e-9)
