"""
masking.py

Implant masking. Integrated Circuit Fabrication (ICF) section 8.4:
how thick a mask must be, and how much dose gets through one that is
too thin.

  Eq 8.15  Peak-concentration criterion. The Gaussian in the
                    mask, evaluated at the mask thickness, must not
                    exceed the substrate concentration CB:
                    C(xm) = Cp exp(-(xm - Rp)^2 / (2 dRp^2)) <= CB.
                    Rp and dRp are the moments in the mask material.
  Eq 8.16  Solved for thickness,
                    xm = Rp + dRp sqrt(2 ln(Cp / CB)) = Rp + m dRp.
  Eqs 8.17-18       Alternative criterion on dose rather than peak:          the Gaussian tail past xm, reduced by the erfc
                    identity.
  Eq 8.19  Dose that gets through,
                    Qp = (Q / 2) erfc((xm - Rp) / (sqrt(2) dRp)).

The gate-masking worked example. Part (a): arsenic at 50 keV and
2e15 cm^-2 into a polysilicon gate over a channel doped 1e16 cm^-3.
Table 8.1 gives Rp = 36.2 nm and dRp = 15.2 nm, and the minimum
thickness comes out 0.107 um. Part (b): keep that thickness, raise the
energy to 80 keV (Rp = 56.1 nm, dRp = 22 nm), and the dose through is
(Q/2) erfc(1.636) = 2.1e13 cm^-2.

Cp is the eq 8.9 Gaussian peak, Q / (sqrt(2 pi) dRp), the same
normalization profiles.py uses.

Moments belong to the mask material and are supplied by the caller.
The example applies silicon Table 8.1 values to polysilicon, and the
self-test does the same, because no mask-material table is printed in
these chapters.

Units: depth and thickness um at the interfaces, dose cm^-2,
concentration cm^-3.
"""

from __future__ import annotations

import math

import numpy as np


def peak_cm3(dose_cm2, drp_um):
    """Eq 8.9 Gaussian peak, Cp = Q / (sqrt(2 pi) dRp)."""
    return float(dose_cm2) / (math.sqrt(2.0 * math.pi)
                              * float(drp_um) * 1e-4)


def m_multiple(dose_cm2, drp_um, cb_cm3):
    """
    The m in eq 8.16: how many straggles past the range the mask has to
    reach, m = sqrt(2 ln(Cp / CB)).

    Only defined when the implant peak exceeds CB. If it does not, no
    mask is needed by this criterion and there is nothing to solve.
    """
    cp = peak_cm3(dose_cm2, drp_um)
    if cp <= float(cb_cm3):
        raise ValueError(
            "the implant peak does not reach CB; eq 8.16 has no "
            "solution and no mask is needed by this criterion")
    return math.sqrt(2.0 * math.log(cp / float(cb_cm3)))


def mask_thickness_um(dose_cm2, rp_um, drp_um, cb_cm3):
    """
    Minimum mask thickness, eqs 8.15 and 8.16. Keeps the implant
    concentration at the bottom of the mask at or below CB.

    xm = Rp + m dRp, with moments taken in the mask material.
    """
    return float(rp_um) + m_multiple(dose_cm2, drp_um, cb_cm3) \
        * float(drp_um)


def transmitted_dose_cm2(dose_cm2, xm_um, rp_um, drp_um):
    """
    Dose through a mask of thickness xm, eq 8.19:

        Qp = (Q / 2) erfc((xm - Rp) / (sqrt(2) dRp))

    Goes to Q for no mask and to zero for a thick one.
    """
    u = (float(xm_um) - float(rp_um)) \
        / (math.sqrt(2.0) * float(drp_um))
    return 0.5 * float(dose_cm2) * math.erfc(u)


def silicon_equivalent_thickness_um(t_ox_um, species, energy_kev):
    """
    Thickness of silicon that stops an ion as much as a given screen oxide
    does, um.

    A screen oxide is thin and implanted through on purpose, to spread the
    beam and keep the peak out of the surface. The ion spends part of its
    range in the oxide and arrives in the silicon with the rest.

    The construction. Travelling t_ox through oxide uses the fraction
    t_ox / Rp_ox of the available range, so the equivalent silicon
    thickness is

        t_eq = t_ox Rp_Si / Rp_ox

    Both ranges come from Gibbons, the silicon one from the silicon sheets
    and the oxide one from the dioxide sheets, at the same energy, so the
    ratio is taken within one stopping model. (Before 2026-12-12 the code
    divided the ICF Table 8.1 silicon range by the Gibbons oxide range,
    which made t_eq 12-69 % too large, most for antimony; referee audit
    finding 3.) The caller subtracts t_eq from whichever silicon range
    it uses.

    This is a stated construction rather than a printed model. No source here
    gives a two-layer implant treatment; what is sourced is the pair of
    range tables it rests on. It assumes the ion loses range in proportion
    to distance travelled, which is the same linear reading of range that
    makes eq 8.16 work, and it ignores the extra straggle a layer boundary
    adds.
    """
    rp_si = gibbons_moments(species, energy_kev)[0]
    rp_ox, _ = sio2_range_statistics(species, energy_kev)
    return float(t_ox_um) * rp_si / rp_ox


def screen_oxide_profile(x_um, species, energy_kev, dose_cm2, t_ox_um):
    """
    Profile in the silicon under a screen oxide, with depth measured from
    the oxide-silicon interface.

    The peak sits shallower than a bare implant by the equivalent thickness,
    since that much range was spent getting through the oxide, and the dose
    reaching the silicon is the part of the oxide profile that gets past
    t_ox, by eq 8.19. That dose is the oxide's whole loss, so the shifted
    Gaussian is normalised to it on x >= 0; the part of the shifted shape
    that would sit at x < 0 is the oxide again and is not taken a second
    time. (Before 2026-12-12 it was, cutting As 50 keV through 20 nm by a
    further 29 %; referee audit finding 2.)

    Returns (concentration array, info). info carries the equivalent
    thickness, the shifted range, and the transmitted dose, so the cost of
    the screen can be read off directly.
    """
    rp_si, drp_si = range_statistics(species, energy_kev)
    rp_ox, drp_ox = sio2_range_statistics(species, energy_kev)
    t_eq = silicon_equivalent_thickness_um(t_ox_um, species, energy_kev)
    rp_shift = rp_si - t_eq
    q_through = transmitted_dose_cm2(dose_cm2, t_ox_um, rp_ox, drp_ox)
    info = {"Rp_si_um": rp_si, "dRp_si_um": drp_si,
            "Rp_oxide_um": rp_ox, "dRp_oxide_um": drp_ox,
            "t_equivalent_um": t_eq,
            "Rp_shifted_um": rp_shift,
            "dose_transmitted_cm2": q_through,
            "dose_stopped_in_oxide_cm2": float(dose_cm2) - q_through,
            "fraction_through": q_through / float(dose_cm2)}
    if rp_shift <= 0.0:
        raise ValueError(
            f"A {t_ox_um:g} um oxide is {t_eq:g} um of silicon equivalent, "
            f"which exceeds the {rp_si:g} um range of {species} at "
            f"{energy_kev:g} keV. The oxide is a mask at this energy, not a "
            f"screen; use mask_thickness_um and transmitted_dose_cm2.")
    # Fraction of the shifted Gaussian on x >= 0, analytic so the result
    # does not depend on the grid passed.
    inside = 0.5 * math.erfc(-rp_shift / (math.sqrt(2.0) * float(drp_si)))
    info["shape_fraction_in_si"] = inside
    return gaussian_profile(x_um, q_through / inside, rp_shift, drp_si), info


# Self-tests. Targets are the two printed answers of the gate-masking
# example, the eq 8.15 round trip, and the eq 8.17 tail integral that
# eq 8.19 stands for.
from .profiles import gaussian_profile
from .range_tables import gibbons_moments, range_statistics, sio2_range_statistics


def _selftest(check=lambda label: None):
    """Legacy numbered self-test; check(label) is called as each numbered check starts."""

    Q = 2e15          # cm^-2, the example dose
    CB = 1e16         # cm^-3, the example channel doping

    check("1")
    # Test 1: part (a). Table 8.1 should supply the
    # example its printed moments, and the thickness must land the
    # printed 0.107 um.
    rp50, drp50 = range_statistics("arsenic", 50.0)
    assert abs(rp50 * 1e3 - 36.2) < 1e-9
    assert abs(drp50 * 1e3 - 15.2) < 1e-9
    m = m_multiple(Q, drp50, CB)
    xm = mask_thickness_um(Q, rp50, drp50, CB)
    print(f"(1) part (a): Cp = {peak_cm3(Q, drp50):.3g}, m = {m:.2f}, "
          f"xm = {xm:.4f} um (book: 0.107)")
    assert abs(xm - 0.107) / 0.107 < 0.005

    check("2")
    # Test 2: eq 8.15 round trip. The eq 8.9 Gaussian evaluated at the
    # computed thickness should come back to exactly CB.
    c_at_xm = float(gaussian_profile(np.array([xm]), Q, rp50, drp50)[0])
    print(f"(2) round trip: C(xm) = {c_at_xm:.4g} vs CB = {CB:.4g}")
    assert abs(c_at_xm - CB) / CB < 1e-9

    check("3")
    # Test 3: part (b). Energy up to 80 keV, mask held at the printed
    # 0.107 um. The example chains its own printed values and lands
    # (Q/2) erfc(1.636) = 2.1e13.
    rp80, drp80 = range_statistics("arsenic", 80.0)
    assert abs(rp80 * 1e3 - 56.1) < 1e-9
    assert abs(drp80 * 1e3 - 22.0) < 1e-9
    u = (0.107 - rp80) / (math.sqrt(2.0) * drp80)
    qp = transmitted_dose_cm2(Q, 0.107, rp80, drp80)
    print(f"(3) part (b): argument {u:.3f} (book: 1.636), "
          f"Qp = {qp:.3g} cm^-2 (book: 2.1e13)")
    assert abs(u - 1.636) < 0.005
    assert abs(qp - 2.1e13) / 2.1e13 < 0.025

    check("4")
    # Test 4: eq 8.19 against the eq 8.17 tail integral it replaces,
    # integrated numerically on the eq 8.9 Gaussian. Plus the exact
    # midpoint and both limits.
    x = np.linspace(0.0, 0.4, 40001)
    c = gaussian_profile(x, Q, rp80, drp80)
    tail = np.trapezoid(np.where(x >= 0.107, c, 0.0), x) * 1e-4
    print(f"(4) eq 8.19 {qp:.4g} vs numerical eq 8.17 tail "
          f"{tail:.4g} ({abs(qp - tail) / tail:.2%})")
    assert abs(qp - tail) / tail < 0.002
    assert abs(transmitted_dose_cm2(Q, rp80, rp80, drp80) - 0.5 * Q) \
        < 1e-6 * Q
    assert transmitted_dose_cm2(Q, 10.0, rp80, drp80) < 1e-10 * Q

    check("5")
    # Test 5: thicker mask, less dose through, no exceptions.
    xs = np.linspace(0.0, 0.3, 61)
    qs = [transmitted_dose_cm2(Q, xv, rp80, drp80) for xv in xs]
    assert all(a > b for a, b in zip(qs, qs[1:]))
    print("(5) transmitted dose falls monotonically with thickness")

    check("6")
    # Test 6: the silicon dioxide tables against the silicon ones. Three
    # of the four species stop faster in oxide, which is what a screen
    # oxide is for. Boron is the exception and goes marginally further,
    # because it is light enough to be dominated by electronic stopping,
    # where oxygen is the weaker stopper per unit volume.
    print("(6) range in oxide against range in silicon at 100 keV:")
    ratios = {}
    for sp in ("boron", "phosphorus", "arsenic", "antimony"):
        rp_si, _ = range_statistics(sp, 100.0)
        rp_ox, _ = sio2_range_statistics(sp, 100.0)
        ratios[sp] = rp_ox / rp_si
        print(f"    {sp:<11} {rp_ox * 1e3:6.1f} nm in SiO2 against "
              f"{rp_si * 1e3:6.1f} nm in Si, ratio {ratios[sp]:.3f}")
    assert all(ratios[s] < 1.0 for s in ("phosphorus", "arsenic", "antimony"))
    assert 1.0 < ratios["boron"] < 1.15
    print("    the three heavier species are stopped harder by the oxide; "
          "boron, dominated by electronic stopping, is not")

    check("7")
    # Test 7: a screen oxide moves the peak up and takes some of the dose.
    # Both effects have to be there, and the transmitted dose has to match
    # what eq 8.19 gives for the oxide alone.
    t_ox = 0.02          # um, a 200 A screen
    xs = np.linspace(0.0, 0.5, 5001)
    c_bare, _ = None, None
    rp_bare, drp_bare = range_statistics("phosphorus", 100.0)
    c_scr, i_scr = screen_oxide_profile(xs, "phosphorus", 100.0, 1e14, t_ox)
    print(f"(7) 100 keV phosphorus through a {t_ox * 1e4:.0f} A screen "
          f"oxide: {i_scr['t_equivalent_um'] * 1e4:.0f} A of silicon "
          f"equivalent, peak moves {rp_bare * 1e3:.1f} to "
          f"{i_scr['Rp_shifted_um'] * 1e3:.1f} nm, "
          f"{i_scr['fraction_through']:.1%} of the dose gets through")
    assert i_scr["Rp_shifted_um"] < rp_bare
    assert 0.0 < i_scr["fraction_through"] <= 1.0
    q_num = np.trapezoid(c_scr, xs) * 1e-4
    assert abs(q_num - i_scr["dose_transmitted_cm2"]) \
        / i_scr["dose_transmitted_cm2"] < 0.02

    check("8")
    # Test 8: a vanishing screen must give back the bare implant. The range
    # returns exactly, and the dose returns to within the surface
    # truncation eq 8.19 already carries: integrating a Gaussian from zero
    # rather than from minus infinity loses whatever sits above the
    # surface, which for this implant is about a tenth of a percent. That
    # is the same convention PROVENANCE.md gives for gaussian_profile,
    # showing up here rather than being a fault of the screen model.
    c_thin, i_thin = screen_oxide_profile(xs, "phosphorus", 100.0, 1e14,
                                          1e-9)
    rp_ox0, drp_ox0 = sio2_range_statistics("phosphorus", 100.0)
    above_surface = 1.0 - i_thin["fraction_through"]
    expected = 0.5 * math.erfc(rp_ox0 / (math.sqrt(2.0) * drp_ox0))
    assert abs(i_thin["Rp_shifted_um"] - rp_bare) / rp_bare < 1e-6
    assert abs(above_surface - expected) < 1e-9
    # Since 2026-12-12 the profile in the silicon carries the eq 8.19 dose
    # (normalised on x >= 0, one oxide loss), so the shape is the bare one
    # scaled to that dose.
    bare = gaussian_profile(xs, 1.0, rp_bare, drp_bare)
    bare *= i_thin["dose_transmitted_cm2"] / (np.trapezoid(bare, xs) * 1e-4)
    worst = float(np.max(np.abs(c_thin - bare)))
    q_si = np.trapezoid(c_thin, xs) * 1e-4
    assert abs(q_si / i_thin["dose_transmitted_cm2"] - 1.0) < 1e-6
    print(f"(8) a zero-thickness screen returns the bare implant: range to "
          f"1e-6, dose short by {above_surface:.2%}, which is exactly the "
          f"Gaussian tail sitting above the surface in eq 8.19, the silicon "
          f"holding that dose to {abs(q_si / i_thin['dose_transmitted_cm2'] - 1):.0e}, "
          f"and the profile to {worst / c_thin.max():.1e} of peak")
    # The residual is the test thickness itself: 1e-9 um of oxide is about
    # 1.3e-9 um of silicon equivalent against a 0.127 um range, so the peak
    # moves by a part in 1e8 and the profile follows.
    assert worst / c_thin.max() < 1e-7

    check("9")
    # Test 9: an oxide thick enough to stop the ion is a mask, not a
    # screen, and the screen path says so instead of returning a profile
    # with the peak above the surface.
    try:
        screen_oxide_profile(xs, "arsenic", 30.0, 1e14, 0.5)
        raise AssertionError("expected ValueError for a masking thickness")
    except ValueError:
        pass
    print("(9) an oxide past the ion's range is refused by the screen path "
          "and sent to the masking equations instead")

    print("self-test OK: eqs 8.15, 8.16 and 8.19 reproduce both parts "
          "of the printed gate-masking example through the Table 8.1 "
          "moments")


if __name__ == "__main__":
    _selftest()
