"""
predep.py

Analytic design of diffused layers. Integrated Circuit Fabrication
(ICF) chapter 7.

Two closed-form solutions, chained the way the well-design worked
example chains them to design a CMOS well: a short predeposition sets
the dose, then a long drive-in places the junction.

  Eq 7.15   Limited source Gaussian,
                     C(x) = (Q / sqrt(pi Dt)) exp(-x^2 / 4Dt).
                     Surface concentration is Q / sqrt(pi Dt).
  Eq 7.26   Constant surface source,
                     C(x) = Cs erfc(x / (2 sqrt(Dt))).
  Eq 7.27   Its dose, Q = (2 Cs / sqrt(pi)) sqrt(Dt).

The example's printed numbers anchor every test below. Sheet
resistance 900 ohm/sq and junction depth 3 um give average
conductivity 3.7 (ohm cm)^-1. Reading Irvin figure 7.15 gives
Cs = 4e17 cm^-3 over a 1e15 substrate. The drive-in then needs
Dt = 3.7e-9 cm^2, which at 1100 C and D = 1.5e-13 takes 6.8 hours,
implying a dose of 4.3e13 cm^-2. A predeposition at 950 C with boron
at solid solubility, about 2.5e20 cm^-3, and D = 4.2e-15 delivers
that in 5.5 seconds at Dt = 2.3e-14 cm^2, far below the drive-in Dt,
which is what justifies treating the predeposition as a delta
function.

Figure readings taken as given. Cs = 4e17 from figure 7.15: computing
Irvin curves needs a mobility or resistivity source not present in
these chapters, so the value enters as printed. D = 1.5e-13 at 1100 C
and 4.2e-15 at 950 C from figure 7.14: the Table 7.2 fit lands 5 and
10 percent under these, and the self-test measures both gaps rather
than hiding them.

Two caveats, both stated in the example itself.

  Intrinsic diffusivity is not really valid during the predeposition,
  since boron at solid solubility is far above ni at 950 C.
  Quantifying the correction needs ni at 950 C. That is now available
  through diffusivity.ni_intrinsic, but the correction is still not
  applied here, because the point of this module is reproducing the
  printed arithmetic.

  The 2.5e20 solid solubility is printed for boron at 950 C only. No
  general table exists in these chapters, so it is one named constant
  rather than a lookup.

Units: depth um at the interfaces, Dt in cm^2, D in cm^2/s, time in
seconds, dose cm^-2, concentration cm^-3.
"""

from __future__ import annotations

import math

import numpy as np

from . import constants
from .refusals import check_nonnegative
from .ted import C_SI_CM3

B_SOLID_SOLUBILITY_950C = 2.5e20   # cm^-3, boron, section 7.5 (approximate)

_ERFC = np.vectorize(math.erfc)


# Predeposition: the constant-surface erfc half.

def erfc_predep_profile(x_um, cs_cm3, dt_cm2):
    """Eq 7.26: C(x) = Cs erfc(x / (2 sqrt(Dt)))."""
    x_cm = np.asarray(x_um, dtype=float) * 1e-4
    return float(cs_cm3) * _ERFC(x_cm / (2.0 * math.sqrt(dt_cm2))
                                 ).astype(float)


def predep_dose_cm2(cs_cm3, dt_cm2):
    """Eq 7.27: Q = (2 Cs / sqrt(pi)) sqrt(Dt)."""
    if check_nonnegative("cs_cm3", cs_cm3) > C_SI_CM3:
        raise ValueError(f"cs_cm3 {cs_cm3:g} is above the silicon atom density {C_SI_CM3:g} cm^-3")
    check_nonnegative("dt_cm2", dt_cm2)
    return 2.0 * float(cs_cm3) * math.sqrt(dt_cm2) / math.sqrt(math.pi)


def predep_dt_cm2(dose_cm2, cs_cm3):
    """
    Eq 7.27 inverted for the thermal budget:
    Dt = (Q sqrt(pi) / (2 Cs))^2. The budget is fixed by the dose and
    the surface concentration alone; the diffusivity only sets how
    long that budget takes to accumulate.
    """
    return (float(dose_cm2) * math.sqrt(math.pi)
            / (2.0 * float(cs_cm3))) ** 2


def predep_time_s(dose_cm2, cs_cm3, d_cm2s):
    """Eq 7.27 inverted for time: t = Dt / D."""
    return predep_dt_cm2(dose_cm2, cs_cm3) / float(d_cm2s)


# Drive-in: the limited-source Gaussian half.

def gaussian_drivein_profile(x_um, dose_cm2, dt_cm2):
    """Eq 7.15: C(x) = (Q / sqrt(pi Dt)) exp(-x^2 / 4Dt)."""
    x_cm = np.asarray(x_um, dtype=float) * 1e-4
    peak = float(dose_cm2) / math.sqrt(math.pi * dt_cm2)
    return peak * np.exp(-x_cm ** 2 / (4.0 * dt_cm2))


def drivein_surface_cm3(dose_cm2, dt_cm2):
    """Eq 7.15 at x = 0: the drive-in surface concentration."""
    return float(dose_cm2) / math.sqrt(math.pi * dt_cm2)


def drivein_dt_cm2(xj_um, surface_cm3, background_cm3):
    """
    Eq 7.15 solved for the thermal budget that puts the junction at
    xj: Dt = xj^2 / (4 ln(Cs / CB)). The junction is
    where the Gaussian falls to the substrate background.
    """
    xj_cm = float(xj_um) * 1e-4
    return xj_cm ** 2 / (4.0 * math.log(float(surface_cm3)
                                        / float(background_cm3)))


def junction_depth_um(dt_cm2, surface_cm3, background_cm3):
    """Eq 7.15 solved for depth: xj = sqrt(4 Dt ln(Cs / CB))."""
    xj_cm = math.sqrt(4.0 * dt_cm2 * math.log(float(surface_cm3)
                                              / float(background_cm3)))
    return xj_cm * 1e4


# Self-tests against the printed numbers of the well-design example,
# walked the same way the example walks them. Each computed step is
# checked against its printed value, then the next step continues from
# the printed value rather than the computed one, so small differences
# cannot accumulate down the chain.
def _selftest(check=lambda label: None):
    """Legacy numbered self-test; check(label) is called as each numbered check starts."""
    print(constants.banner())  # I2: every run names its constants mode
    from .diffusivity import set_banner
    print(set_banner())  # I3: and its diffusivity set
    from .diffusivity import lumped_intrinsic
    from .extrinsic import diffuse_variable

    RHO_S = 900.0          # ohm/sq
    XJ_UM = 3.0            # um
    CS_IRVIN = 4e17        # cm^-3, the book's Figure 7.15 reading
    CB = 1e15              # cm^-3, substrate
    DT_DI = 3.7e-9         # cm^2, printed drive-in budget
    D_1100 = 1.5e-13       # cm^2/s, the book's Figure 7.14 reading
    Q_WELL = 4.3e13        # cm^-2, printed dose
    D_950 = 4.2e-15        # cm^2/s, the book's Figure 7.14 reading

    check("1")
    # Test 1: average conductivity, 1 / (rho_s xj). Printed 3.7.
    sigma = 1.0 / (RHO_S * XJ_UM * 1e-4)
    print(f"(1) average conductivity {sigma:.3f} (ohm cm)^-1 "
          f"(book: 3.7)")
    assert abs(sigma - 3.7) / 3.7 < 0.01

    check("2")
    # Test 2: drive-in budget, from the junction condition.
    # Printed: 3.7e-9 cm^2.
    dt_di = drivein_dt_cm2(XJ_UM, CS_IRVIN, CB)
    print(f"(2) drive-in Dt = {dt_di:.3e} cm^2 (book: 3.7e-9)")
    assert abs(dt_di - DT_DI) / DT_DI < 0.025

    # Check 3 compares with the example's printed figure reading: book_examples constants (I2, D-12).
    with constants.mode("book_examples"):
        print(constants.banner())
        check("3")
        # Test 3: drive-in time at 1100 C from the printed budget and the
        # printed diffusivity. Printed 6.8 hours. Table 7.2 lands about 5
        # percent under the figure reading.
        t_di_h = DT_DI / D_1100 / 3600.0
        d_tab = lumped_intrinsic("boron", 1100.0)
        print(f"(3) drive-in time {t_di_h:.2f} h (book: 6.8); Table 7.2 "
              f"gives D = {d_tab:.3g} vs figure reading 1.5e-13 "
              f"({abs(d_tab - D_1100) / D_1100:.1%} apart)")
        assert abs(t_di_h - 6.8) / 6.8 < 0.025
        assert abs(d_tab - D_1100) / D_1100 < 0.08

    check("4")
    # Test 4: dose behind the drive-in, Q = Cs sqrt(pi Dt). Printed
    # 4.3e13. Surface concentration round-trips.
    q = CS_IRVIN * math.sqrt(math.pi * DT_DI)
    print(f"(4) well dose {q:.3e} cm^-2 (book: 4.3e13)")
    assert abs(q - Q_WELL) / Q_WELL < 0.01
    assert abs(drivein_surface_cm3(q, DT_DI) - CS_IRVIN) \
        / CS_IRVIN < 1e-12

    # Check 5 compares with the example's printed figure reading: book_examples constants (I2, D-12).
    with constants.mode("book_examples"):
        print(constants.banner())
        check("5")
        # Test 5: predeposition design at 950 C. Printed 5.5 sec at
        # Dt = 2.3e-14 cm^2. That is far below the drive-in budget, which
        # is what justifies calling it a delta function. Table 7.2 lands
        # about 10 percent under the figure reading here.
        t_pre = predep_time_s(Q_WELL, B_SOLID_SOLUBILITY_950C, D_950)
        dt_pre = predep_dt_cm2(Q_WELL, B_SOLID_SOLUBILITY_950C)
        d_tab9 = lumped_intrinsic("boron", 950.0)
        print(f"(5) predep time {t_pre:.2f} s (book: 5.5), "
              f"Dt = {dt_pre:.3e} (book: 2.3e-14), ratio to drive-in "
              f"{dt_pre / DT_DI:.1e}; Table 7.2 gives D = {d_tab9:.3g} vs "
              f"figure reading 4.2e-15 "
              f"({abs(d_tab9 - D_950) / D_950:.1%} apart)")
        assert abs(t_pre - 5.5) / 5.5 < 0.015
        assert abs(dt_pre - 2.3e-14) / 2.3e-14 < 0.015
        assert dt_pre / DT_DI < 1e-4
        assert abs(d_tab9 - D_950) / D_950 < 0.13

    check("6")
    # Test 6: eq 7.15 inverts consistently. A profile built from the
    # computed budget should put the surface at Cs and the junction at
    # CB.
    q6 = CS_IRVIN * math.sqrt(math.pi * dt_di)
    c_surf = float(gaussian_drivein_profile(0.0, q6, dt_di))
    c_xj = float(gaussian_drivein_profile(XJ_UM, q6, dt_di))
    xj_back = junction_depth_um(dt_di, CS_IRVIN, CB)
    print(f"(6) round trip: C(0) = {c_surf:.3e}, C(xj) = {c_xj:.3e}, "
          f"xj back = {xj_back:.6f} um")
    assert abs(c_surf - CS_IRVIN) / CS_IRVIN < 1e-12
    assert abs(c_xj - CB) / CB < 1e-9
    assert abs(xj_back - XJ_UM) < 1e-9

    check("7")
    # Test 7: run the predeposition numerically and see if it agrees.
    # Constant D, surface pinned at solid solubility, the printed 5.5
    # sec, through the eq 7.42 solver. Should land the printed dose and
    # the eq 7.26 profile.
    #
    # The grid is finer than the silicon lattice. That is fine here:
    # the check is on the mathematics of the two solutions agreeing,
    # not on atomistic realism.
    x = np.linspace(0.0, 0.02, 201)
    c_num, _ = diffuse_variable(
        x, np.zeros_like(x),
        lambda c: np.full_like(np.asarray(c, float), D_950),
        5.5, surface_c_cm3=B_SOLID_SOLUBILITY_950C)
    q_num = np.trapezoid(c_num, x) * 1e-4
    c_ana = erfc_predep_profile(x, B_SOLID_SOLUBILITY_950C,
                                D_950 * 5.5)
    mask = c_ana > 1e-3 * B_SOLID_SOLUBILITY_950C
    worst = float(np.max(np.abs(c_num[mask] - c_ana[mask])
                       / c_ana[mask]))
    print(f"(7) numerical predep: dose {q_num:.3e} vs printed 4.3e13 "
          f"({abs(q_num - Q_WELL) / Q_WELL:.1%}), worst profile difference from "
          f"eq 7.26 {worst:.2%}")
    assert abs(q_num - Q_WELL) / Q_WELL < 0.015
    assert worst < 0.02

    check("8")
    # Test 8: the caveat the example states about itself, now
    # quantified. The book notes that intrinsic diffusivity is not really
    # valid during the predeposition, because boron at solid solubility
    # sits far above ni at 950 C. Every piece needed to size that is
    # now in place: ni_intrinsic supplies ni at 950 C, Table 7.3
    # supplies boron's concentration dependence, and extrinsic.py
    # solves eq 7.42 with both the field factor and D(C).
    #
    # The predeposition is rerun that way, bisecting on time to deliver
    # the printed dose, and compared against the printed 5.5 seconds.
    from .diffusivity import TABLE_7_3, arrhenius, example_carrier_ratio, ni_intrinsic
    from .extrinsic import concentration_dependent_d

    ni_950 = ni_intrinsic(950.0)
    r_surface = example_carrier_ratio(B_SOLID_SOLUBILITY_950C, ni_950)
    d0 = arrhenius(*TABLE_7_3["boron"]["D0"], 950.0)
    dp = arrhenius(*TABLE_7_3["boron"]["Dp"], 950.0)
    enhance = (d0 + dp * r_surface) / (d0 + dp)

    dfun = concentration_dependent_d("boron", 950.0, ni_950, field=True)
    xn = np.linspace(0.0, 0.30, 601)
    zeros = np.zeros_like(xn)

    def dose_after(t_s):
        c, _ = diffuse_variable(xn, zeros, dfun, t_s,
                               surface_c_cm3=B_SOLID_SOLUBILITY_950C)
        return float(np.trapezoid(c, xn) * 1e-4)

    lo, hi = 1e-4, 5.5
    assert dose_after(hi) > Q_WELL > dose_after(lo)
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if dose_after(mid) < Q_WELL:
            lo = mid
        else:
            hi = mid
    t_extrinsic = 0.5 * (lo + hi)

    print(f"(8) the printed caveat, sized: ni(950 C) = {ni_950:.2e}, so "
          f"boron at solid solubility sits {r_surface:.0f} times above "
          f"it and eq 7.44 raises D by {enhance:.0f}x at the surface. "
          f"Delivering the printed dose then takes "
          f"{t_extrinsic:.3f} s against the intrinsic 5.5")
    assert 20.0 < enhance < 70.0
    assert t_extrinsic < 1.0
    # Sanity: the intrinsic run must still reproduce the printed answer,
    # so the two paths differ only by the concentration dependence.
    assert abs(t_pre - 5.5) / 5.5 < 0.015
    print(f"    The example's own conclusion only hardens. It calls "
          f"5.5 s impractical in a furnace; counting the extrinsic "
          f"enhancement makes it {5.5 / t_extrinsic:.0f} times shorter "
          f"still, which is why the dose is implanted rather than "
          f"diffused in")

    print("self-test OK: eqs 7.15, 7.26 and 7.27 reproduce every "
          "printed number of the well-design example, and the "
          "example's own conclusion stands: 5.5 sec is impractical in "
          "a furnace, which is why the dose is implanted")


if __name__ == "__main__":
    _selftest()
