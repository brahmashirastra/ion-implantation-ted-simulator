"""
segregation.py

Dopant loss across a silicon-oxide interface. Integrated Circuit
Fabrication (ICF) section 7.11.

  Eq 7.47  The interchange, X_A in phase A against X_B in
                    phase B, with forward and reverse rate constants.
  Eq 7.48  Net reaction rate, R = k1 C_A - k2 C_B.
  Eq 7.49  Flux across the interface,

                        F = h (C_A / m - C_B)

                    with h the mass transport velocity and m the
                    segregation coefficient. In steady state F goes to
                    zero and the concentration is discontinuous across
                    the interface.
  Eq 7.50  m = C_Si / C_SiO2, approximately 0.3 for boron and
                    10 for arsenic, antimony and phosphorus.

Why this matters here. Every other module in this project conserves
dose exactly, because the surface is a mirror and dopant cannot leave
the wafer. Real anneals lose dopant into the oxide above, and boron
loses the most: m below one means equilibrium puts more boron in the
oxide than in the silicon, so a fresh oxide draws it out of the
surface. Arsenic, antimony and phosphorus have m of about 10 and are
instead rejected, so they lose far less. That asymmetry is printed and
this module reproduces it.

Two interfaces are offered. diffuse_with_segregation holds the
boundary still, which suits a wafer sitting under an oxide that is not
growing. diffuse_with_moving_interface lets it advance, which is what
happens during an oxidation and what produces the pile-up of figure
7.21. The moving case takes the oxide growth rate as an argument; the
Deal-Grove project supplies it, and nothing here models oxide growth.

The one unsourced quantity. m is printed; h is not. The text says only
that h sets the speed at which equilibrium is reached and that both h
and m may be exponentially activated, and that process
simulators carry experimentally determined values. So h is a caller
parameter, and the two limits that bracket any choice of it are what
the self-tests pin down: h = 0 reproduces the mirror boundary exactly,
and large h drives the interface to the eq 7.50 ratio.

Units: depth in um on grids, concentration cm^-3, h in cm/s, oxide
thickness in um at the interface, time in seconds.
"""

from __future__ import annotations

import numpy as np

from . import constants

# Eq 7.50. m = C_Si / C_SiO2, so m below one pulls dopant
# into the oxide and m above one holds it in the silicon. The book
# gives these as approximate and notes they are usually temperature
# activated, with process simulators carrying fitted values.
SEGREGATION_M = {
    "boron": 0.3,
    "arsenic": 10.0,
    "antimony": 10.0,
    "phosphorus": 10.0,
}

# Silicon consumed per unit oxide grown: N1(O2)/N(Si) = 2.2e22/5.0e22 = 0.44, both densities as ICF prints
# them (PDF p.262 and Appendix A.5, p.613). ICF's 2.2x expansion (Fig. 6.4) gives 1/2.2 = 0.4545 instead; the
# book never prints 0.44. The maintainer chose 0.44 (C-51). The oxidation repo keeps its own copy (no imports
# between suite repos).
SI_CONSUMED_FRACTION = 0.44

# Wet O2, 1000 C, (100) Si, oxide 0.2 um: dx/dt = B/(A + 2x) with plummer2023icf Table 6-1 (PDF p264), B/A divided
# by 1.68 for (100). Own calculation, tests/test_wet_rate.py. Drives self-test 8 and README Figure 15.
WET_1000C_RATE_UM_MIN = 0.0069


def interface_flux(c_si_surface, c_oxide, m, h_cm_s):
    """
    Eq 7.49, the flux of dopant from silicon into the oxide, in
    cm^-2 s^-1.

        F = h (C_Si / m - C_ox)

    Positive means dopant leaving the silicon. It vanishes when
    C_Si / C_ox reaches m, which is eq 7.50.
    """
    return float(h_cm_s) * (float(c_si_surface) / float(m)
                            - float(c_oxide))


def equilibrium_split(dose_cm2, m, x_si_um, t_ox_um):
    """
    Where a fixed dose ends up once the interface reaches equilibrium,
    for a closed silicon slab and oxide layer with both well mixed.

    Setting C_Si / C_ox = m and conserving dose over the two
    thicknesses gives the split outright, which is the target the
    time-stepped solution has to approach.

    Returns (C_Si, C_ox, fraction of dose left in the silicon).
    """
    xs, tox = float(x_si_um) * 1e-4, float(t_ox_um) * 1e-4
    # dose = C_Si xs + C_ox tox, with C_ox = C_Si / m.
    c_si = float(dose_cm2) / (xs + tox / float(m))
    c_ox = c_si / float(m)
    return c_si, c_ox, c_si * xs / float(dose_cm2)


def diffuse_with_segregation(x_um, c0_cm3, d_cm2s, time_s, species,
                             h_cm_s, t_ox_um, c_ox0_cm3=0.0,
                             m=None):
    """
    Anneal a profile with the surface open to an oxide, eq 7.49.

    The silicon is the eq 7.37 explicit scheme of solver.py. The oxide
    is one well-mixed box of thickness t_ox_um, so it fills as dopant
    crosses and the interface can reach equilibrium rather than
    draining forever. The deep end stays a no-flux mirror.

    The surface node holds a half cell of width dx/2, so its balance is

        (dx/2) dC_0/dt = D (C_1 - C_0)/dx - F

    which reduces to the mirror update of solver.py when F is zero.
    Dopant leaving the silicon is added to the oxide box, so the two
    together conserve the dose exactly.

    Parameters
    ----------
    x_um       : uniform depth grid in silicon, um
    c0_cm3     : initial silicon profile, cm^-3
    d_cm2s     : dopant diffusivity in silicon, cm^2/s
    time_s     : anneal time
    species    : sets m from eq 7.50 unless m is given
    h_cm_s     : mass transport velocity of eq 7.49. Not printed in the
                 source; see the module docstring
    t_ox_um    : oxide thickness, um
    c_ox0_cm3  : initial oxide concentration, cm^-3
    m          : override the eq 7.50 coefficient

    Returns
    -------
    (profile, info) with info carrying the oxide concentration, the
    dose on each side, the fraction lost, and the dose-conservation
    residual.
    """
    x = np.asarray(x_um, dtype=float)
    c = np.asarray(c0_cm3, dtype=float).copy()
    seg_m = float(SEGREGATION_M[species.lower()] if m is None else m)
    h = float(h_cm_s)
    if h < 0.0:
        raise ValueError("h must not be negative")
    if d_cm2s <= 0.0:
        raise ValueError("diffusivity must be positive")

    dx_um = x[1] - x[0]
    if not np.allclose(np.diff(x), dx_um):
        raise ValueError("solver expects a uniform grid")
    dx_cm = dx_um * 1e-4
    t_ox_cm = float(t_ox_um) * 1e-4
    if t_ox_cm <= 0.0:
        raise ValueError("oxide thickness must be positive")

    dose_in = np.trapezoid(c, x) * 1e-4 + float(c_ox0_cm3) * t_ox_cm

    # The step is set by eq 7.38 on the diffusion term alone. The eq
    # 7.49 exchange is stiff for a fast interface, since h/m acts on a
    # half cell of width dx/2, and treating it explicitly would force
    # the step down by orders of magnitude. It is taken implicitly
    # instead, which costs nothing in accuracy at these steps because
    # the exchange is linear in the two concentrations, and removes the
    # limit entirely. The diffusion term stays explicit, so the eq 7.38
    # bound still governs and the h = 0 case reduces to solver.py
    # exactly.
    dt_max = 0.5 * dx_cm ** 2 / d_cm2s
    n_steps = max(1, int(np.ceil(time_s / dt_max)))
    dt = time_s / n_steps
    r = d_cm2s * dt / dx_cm ** 2

    half = 0.5 * dx_cm                  # surface control volume
    c_ox = float(c_ox0_cm3)
    for _ in range(n_steps):
        c_new = c.copy()
        c_new[1:-1] = c[1:-1] + r * (c[:-2] - 2.0 * c[1:-1] + c[2:])
        # Deep end stays a mirror.
        c_new[-1] = c[-1] + r * 2.0 * (c[-2] - c[-1])

        # Surface half cell and oxide box, solved together with the
        # exchange evaluated at the new time level:
        #   half (C0' - C0)/dt = D (C1 - C0)/dx - h (C0'/m - Cox')
        #   t_ox (Cox' - Cox)/dt = h (C0'/m - Cox')
        diff_in = d_cm2s * (c[1] - c[0]) / dx_cm
        if h > 0.0:
            a11 = half / dt + h / seg_m
            a12 = -h
            a21 = -h / seg_m
            a22 = t_ox_cm / dt + h
            b1 = half * c[0] / dt + diff_in
            b2 = t_ox_cm * c_ox / dt
            det = a11 * a22 - a12 * a21
            c0_new = (b1 * a22 - a12 * b2) / det
            c_ox = (a11 * b2 - a21 * b1) / det
        else:
            c0_new = c[0] + diff_in * dt / half
        c_new[0] = c0_new
        c = c_new

    dose_si = np.trapezoid(c, x) * 1e-4
    dose_ox = c_ox * t_ox_cm
    info = {"c_oxide_cm3": c_ox,
            "dose_si_cm2": dose_si,
            "dose_oxide_cm2": dose_ox,
            "fraction_lost": dose_ox / dose_in if dose_in > 0 else 0.0,
            "m": seg_m, "h_cm_s": h,
            "n_steps": n_steps, "dt_s": dt, "r": r,
            "dose_residual": abs(dose_si + dose_ox - dose_in)
                             / dose_in if dose_in > 0 else 0.0}
    return c, info


def diffuse_with_moving_interface(x_um, c0_cm3, d_cm2s, time_s, species,
                                  h_cm_s, growth_rate_um_min,
                                  t_ox0_um=0.01, c_ox0_cm3=0.0, m=None,
                                  si_consumed_fraction=SI_CONSUMED_FRACTION):
    """
    Anneal a profile while the Si/SiO2 interface advances into the wafer.

    The other solver here holds the interface still. A growing oxide does
    not: it eats silicon, so the boundary sweeps through the dopant profile.
    That is what produces the pile-up of figure 7.21, which a static
    interface cannot show at all.

    The frame. The grid is fixed to the interface, x measured from it into
    the silicon, so in that frame the wafer drifts toward x = 0 at the
    interface velocity and a convection term appears:

        dC/dt = D d2C/dx2 + v dC/dx

    with v = 0.44 dX_ox/dt, since 44 percent of a grown oxide comes from
    consumed substrate, ICF chapter 6. The drift is upwinded, which is first
    order and sign-correct, rather than centred, which would ring.

    Why this makes a pile-up. Dopant is carried to the interface by the
    drift and crosses into the oxide only as fast as eq 7.49 allows. For a
    dopant the oxide rejects, m about 10 for phosphorus, arsenic and
    antimony, that is slow, so it accumulates in a spike of width about
    D/v, tens of nanometres here. Boron, at m = 0.3, is pulled in instead
    and depletes. Both signs come from the same two numbers.

    The oxide is a well-mixed box that grows, so what enters it is diluted
    by fresh oxide as it goes.

    Parameters
    ----------
    growth_rate_um_min : oxide growth rate, held constant for the step. The
                         Deal-Grove project supplies it; an average suits a
                         short step.
    t_ox0_um           : oxide already present when the step starts.

    Returns (profile, info) with the interface advance, oxide state, the
    pile-up length D/v, and the dose on each side.
    """
    x = np.asarray(x_um, dtype=float)
    c = np.asarray(c0_cm3, dtype=float).copy()
    seg_m = float(SEGREGATION_M[species.lower()] if m is None else m)
    h = float(h_cm_s)
    if d_cm2s <= 0.0:
        raise ValueError("diffusivity must be positive")
    if growth_rate_um_min < 0.0:
        raise ValueError("growth rate must not be negative")
    for name, value in (("time_s", time_s), ("h_cm_s", h), ("t_ox0_um", t_ox0_um), ("c_ox0_cm3", c_ox0_cm3)):
        if not float(value) >= 0.0:
            raise ValueError(f"{name} must not be negative, got {value}")

    dx_um = x[1] - x[0]
    if not np.allclose(np.diff(x), dx_um):
        raise ValueError("solver expects a uniform grid")
    dx_cm = dx_um * 1e-4

    rate_cm_s = float(growth_rate_um_min) * 1e-4 / 60.0
    v = float(si_consumed_fraction) * rate_cm_s
    t_ox_cm = float(t_ox0_um) * 1e-4

    dose_in = np.trapezoid(c, x) * 1e-4 + float(c_ox0_cm3) * t_ox_cm

    # Diffusion and drift share one stability condition, they do not each
    # get their own. The interior update weights the node itself by
    # 1 - 2r - cfl, so that has to stay non-negative: eq 7.38's r <= 1/2 is
    # the drift-free corner of it, and taking r = 1/2 with any drift at all
    # puts the scheme over the edge.
    dt_max = 0.9 / (2.0 * d_cm2s / dx_cm ** 2 + v / dx_cm)
    n_steps = max(1, int(np.ceil(time_s / dt_max)))
    dt = time_s / n_steps
    r = d_cm2s * dt / dx_cm ** 2
    cfl = v * dt / dx_cm
    if 2.0 * r + cfl > 1.0:
        raise RuntimeError("advection-diffusion stability bound violated")

    half = 0.5 * dx_cm
    c_ox = float(c_ox0_cm3)
    for _ in range(n_steps):
        c_new = c.copy()
        c_new[1:-1] = (c[1:-1]
                       + r * (c[:-2] - 2.0 * c[1:-1] + c[2:])
                       + cfl * (c[2:] - c[1:-1]))
        # Deep end mirrors, with fresh wafer drifting in at its own value,
        # a no-op for a profile whose tail has died out.
        c_new[-1] = c[-1] + r * 2.0 * (c[-2] - c[-1])

        # Interface cell and oxide box, solved together with the eq 7.49
        # exchange at the new time level. The drift delivers v C1 into the
        # surface cell; the exchange removes whatever crosses; the growing
        # oxide dilutes what has already crossed.
        diff_in = d_cm2s * (c[1] - c[0]) / dx_cm
        conv_in = v * c[1]
        if h > 0.0 and t_ox_cm > 0.0:
            a11 = half / dt + h / seg_m
            a12 = -h
            a21 = -h / seg_m
            a22 = t_ox_cm / dt + h + rate_cm_s
            b1 = half * c[0] / dt + diff_in + conv_in
            b2 = t_ox_cm * c_ox / dt
            det = a11 * a22 - a12 * a21
            c0_new = (b1 * a22 - a12 * b2) / det
            c_ox = (a11 * b2 - a21 * b1) / det
        else:
            c0_new = c[0] + (diff_in + conv_in) * dt / half
        c_new[0] = c0_new
        c = c_new
        t_ox_cm += rate_cm_s * dt

    dose_si = np.trapezoid(c, x) * 1e-4
    dose_ox = c_ox * t_ox_cm
    return c, {"c_oxide_cm3": c_ox,
               "t_oxide_um": t_ox_cm * 1e4,
               "interface_advance_um": v * time_s * 1e4,
               "pileup_length_um": (d_cm2s / v * 1e4) if v > 0 else np.inf,
               "dose_si_cm2": dose_si,
               "dose_oxide_cm2": dose_ox,
               "dose_in_cm2": dose_in,
               "m": seg_m, "v_cm_s": v,
               "n_steps": n_steps, "dt_s": dt, "r": r, "cfl": cfl}


# Self-tests. The mirror limit, dose bookkeeping, the eq 7.50 ratio as
# the long-time target, and the printed direction of the boron against
# phosphorus asymmetry.
def _selftest(check=lambda label: None):
    """Legacy numbered self-test; check(label) is called as each numbered check starts."""
    print(constants.banner())  # I2: every run names its constants mode
    from .diffusivity import set_banner
    print(set_banner())  # I3: and its diffusivity set
    from .diffusivity import intrinsic_diffusivity
    from .solver import diffuse

    x = np.linspace(0.0, 0.6, 1201)
    dose = 1e14
    drp, rp = 0.04, 0.10
    c0 = dose / (np.sqrt(2.0 * np.pi) * drp * 1e-4) * np.exp(
        -0.5 * ((x - rp) / drp) ** 2)
    tc = 1000.0
    d_b = intrinsic_diffusivity("boron", tc)

    check("1")
    # Test 1: eq 7.50 as transcribed, and what it means. Boron below
    # one is pulled into the oxide, the other three are held back.
    print("(1) eq 7.50 segregation coefficients: " + ", ".join(
        f"{s} {v:g}" for s, v in sorted(SEGREGATION_M.items())))
    assert SEGREGATION_M["boron"] < 1.0
    assert all(SEGREGATION_M[s] > 1.0
               for s in ("arsenic", "antimony", "phosphorus"))

    check("2")
    # Test 2: h = 0 closes the interface, so the scheme must reproduce
    # solver.py step for step and lose nothing.
    c_ref, _ = diffuse(x, c0, d_b, 600.0)
    c_shut, i_shut = diffuse_with_segregation(
        x, c0, d_b, 600.0, "boron", 0.0, t_ox_um=0.05)
    worst = float(np.max(np.abs(c_shut - c_ref))) / float(c_ref.max())
    print(f"(2) h = 0 reproduces the mirror boundary to {worst:.1e} of "
          f"peak, with {i_shut['fraction_lost']:.1e} of the dose lost")
    assert worst < 1e-12
    assert i_shut["fraction_lost"] == 0.0

    check("3")
    # Test 3: dose bookkeeping. Whatever leaves the silicon has to
    # appear in the oxide, to machine precision.
    c_open, i_open = diffuse_with_segregation(
        x, c0, d_b, 600.0, "boron", 1e-6, t_ox_um=0.05)
    print(f"(3) open interface: {i_open['fraction_lost']:.1%} of the "
          f"dose ends in the oxide, and silicon plus oxide balances to "
          f"{i_open['dose_residual']:.1e}")
    assert i_open["dose_residual"] < 1e-12
    assert i_open["fraction_lost"] > 0.0

    check("4a")
    # Test 4a: a fast interface sits at local equilibrium. The eq 7.50
    # ratio is a boundary condition rather than only a long-time limit, so
    # with h large the surface and the oxide should hold that ratio
    # while the bulk is still far from settled.
    c_fast, i_fast = diffuse_with_segregation(
        x, c0, d_b, 600.0, "boron", 1e-2, t_ox_um=0.05)
    ratio = float(c_fast[0]) / i_fast["c_oxide_cm3"]
    print(f"(4a) fast interface, h = 1e-2 cm/s: C_Si/C_ox at the "
          f"surface is {ratio:.4f} against the printed m = "
          f"{SEGREGATION_M['boron']}")
    assert abs(ratio - SEGREGATION_M["boron"]) \
        / SEGREGATION_M["boron"] < 0.01

    check("4b")
    # Test 4b: the closed-form partition, on a slab thin enough for the
    # bulk to equilibrate too. Both sides well mixed and the dose fixed
    # leaves only one answer, and the time-stepped run has to find it.
    # The slab crosses in L^2/D of about 290 s, so 1000 s settles it.
    xt = np.linspace(0.0, 0.02, 81)
    c_uni = np.full_like(xt, 1e18)
    dose_uni = np.trapezoid(c_uni, xt) * 1e-4
    c_eq, i_eq = diffuse_with_segregation(
        xt, c_uni, d_b, 1.0e3, "boron", 1e-2, t_ox_um=0.02)
    _, _, frac_si = equilibrium_split(dose_uni,
                                      SEGREGATION_M["boron"],
                                      xt[-1], 0.02)
    frac_si_run = i_eq["dose_si_cm2"] / (i_eq["dose_si_cm2"]
                                         + i_eq["dose_oxide_cm2"])
    flat = float(c_eq.max() - c_eq.min()) / float(c_eq.mean())
    print(f"(4b) thin slab driven to equilibrium: {frac_si_run:.2%} of "
          f"the dose stays in the silicon against the closed-form "
          f"{frac_si:.2%}, with the profile flat to {flat:.1e}")
    assert abs(frac_si_run - frac_si) < 0.005
    assert flat < 0.01

    check("5")
    # Test 5: the printed asymmetry, with m isolated. Species differ in
    # diffusivity as well as in m, so the comparison that tests eq 7.50
    # holds everything else fixed and changes only the coefficient.
    #
    # Far from equilibrium the flux is about h C_surface / m, so the
    # loss ratio starts near the inverse ratio of m, here 33. It comes
    # out well below that because the low-m case depletes its own
    # surface and throttles the flux, which is the self-limiting
    # behaviour that makes boron loss a surface effect rather than a
    # runaway.
    lost_m = {}
    for label, m_val in (("m = 0.3, boron", 0.3),
                         ("m = 10, n-type", 10.0)):
        _, i_m = diffuse_with_segregation(
            x, c0, d_b, 600.0, "boron", 1e-6, t_ox_um=0.05, m=m_val)
        lost_m[label] = i_m["fraction_lost"]
    vals = list(lost_m.values())
    print("(5) same profile and diffusivity, only eq 7.50 changed: "
          + ", ".join(f"{k} loses {v:.2%}" for k, v in lost_m.items())
          + f", a factor of {vals[0] / vals[1]:.1f} where the inverse "
          f"ratio of m alone would give 33")
    assert vals[0] > 3.0 * vals[1]

    # Then the species as they actually are, diffusivity included. The
    # ordering is what the text describes: boron is drawn into the oxide,
    # the donors are held back.
    lost = {}
    for sp in ("boron", "phosphorus", "arsenic"):
        d_sp = intrinsic_diffusivity(sp, tc)
        _, i_sp = diffuse_with_segregation(
            x, c0, d_sp, 600.0, sp, 1e-6, t_ox_um=0.05)
        lost[sp] = i_sp["fraction_lost"]
    print("    with each species at its own diffusivity: " + ", ".join(
        f"{s} {v:.2%}" for s, v in lost.items()))
    assert lost["boron"] > 3.0 * lost["phosphorus"]
    assert lost["boron"] > 10.0 * lost["arsenic"]

    check("6")
    # Test 6: the two regimes h separates. Small h leaves the interface
    # far from equilibrium and loss scales with h; large h pins the
    # surface at the eq 7.50 ratio and diffusion in the silicon becomes
    # the limit, so loss stops responding.
    series = []
    for h in (1e-12, 1e-11, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6):
        _, i_h = diffuse_with_segregation(
            x, c0, d_b, 600.0, "boron", h, t_ox_um=0.05)
        series.append((h, i_h["fraction_lost"]))
    slope_lo = series[1][1] / series[0][1]
    slope_hi = series[-1][1] / series[-2][1]
    print("(6) loss against h: " + ", ".join(
        f"{h:.0e} gives {v:.3%}" for h, v in series))
    print(f"    a tenfold rise in h multiplies loss by {slope_lo:.1f} "
          f"at the low end, where the interface is the bottleneck, and "
          f"{slope_hi:.2f} at the high end, where diffusion in the "
          f"silicon has become the limiting step and h stops mattering")
    assert slope_lo > 9.0
    assert slope_hi < 1.05
    assert all(b[1] >= a[1] for a, b in zip(series, series[1:]))

    check("7")
    # Test 7: zero growth rate must reduce the moving-interface solver to
    # the static one, which is the regression that says the drift term was
    # added and nothing else changed.
    c_mv, i_mv = diffuse_with_moving_interface(
        x, c0, d_b, 600.0, "boron", 1e-6, growth_rate_um_min=0.0,
        t_ox0_um=0.05)
    # Not bit-identical, and should not be: the two pick different step
    # sizes, since this one reserves headroom in the stability budget for a
    # drift term that happens to be zero here. Agreement to a part in 1e6 is
    # the statement that only the drift was added.
    gap7 = float(np.max(np.abs(c_mv - c_open))) / float(c_open.max())
    print(f"(7) at zero growth the moving-interface solver reproduces the "
          f"static one to {gap7:.1e} of peak, the two differing only in "
          f"time step")
    assert gap7 < 1e-5
    assert i_mv["interface_advance_um"] == 0.0

    check("8")
    # Test 8: the pile-up of figure 7.21. Phosphorus, which the oxide
    # rejects at m = 10, must build a spike at the advancing interface,
    # while boron at m = 0.3 is drawn in and depletes. Same solver, same
    # oxidation, opposite signs, from eq 7.50 alone.
    xf = np.linspace(0.0, 0.30, 601)          # 0.5 nm grid
    flat = np.full_like(xf, 1e18)             # uniform doping, as fig 7.21
    growth = WET_1000C_RATE_UM_MIN
    out = {}
    for sp in ("phosphorus", "boron"):
        d_sp = intrinsic_diffusivity(sp, 1000.0)
        cc, ii = diffuse_with_moving_interface(
            xf, flat, d_sp, 1800.0, sp, 1e-6, growth_rate_um_min=growth,
            t_ox0_um=0.2)
        out[sp] = (cc, ii)
    cp, ip = out["phosphorus"]
    cb, ib = out["boron"]
    print(f"(8) 30 min wet oxidation at 1000 C, interface advancing "
          f"{ip['interface_advance_um'] * 1e3:.0f} nm:")
    print(f"    phosphorus (m {ip['m']:g}) surface "
          f"{cp[0] / 1e18:.2f}x the bulk, pile-up length "
          f"{ip['pileup_length_um'] * 1e3:.0f} nm")
    print(f"    boron      (m {ib['m']:g}) surface "
          f"{cb[0] / 1e18:.2f}x the bulk")
    assert cp[0] > 1.05e18, "phosphorus should pile up at the interface"
    assert cb[0] < 0.95e18, "boron should deplete into the oxide"
    # The spike has to be local, decaying over roughly D/v back to the bulk.
    far = int(0.15 / (xf[1] - xf[0]))
    assert abs(cp[far] - 1e18) / 1e18 < 0.02
    print("    the phosphorus spike is local, back to the bulk value within "
          "a few pile-up lengths, which is the figure 7.21 shape")

    check("9")
    # Test 9: dose bookkeeping under a moving interface. What leaves the
    # silicon has to be in the oxide, and the drift must not create or
    # destroy dopant on its own.
    for sp, (cc, ii) in out.items():
        total = ii["dose_si_cm2"] + ii["dose_oxide_cm2"]
        swept = 1e18 * ii["interface_advance_um"] * 1e-4
        resid = abs(total - (ii["dose_in_cm2"] + swept)) / total
        print(f"(9) {sp}: silicon {ii['dose_si_cm2']:.3e} + oxide "
              f"{ii['dose_oxide_cm2']:.3e} against start plus swept-in "
              f"{ii['dose_in_cm2'] + swept:.3e} cm^-2, residual {resid:.1e}")
        assert resid < 0.02

    print("self-test OK: eq 7.49 reduces to the mirror boundary at "
          "h = 0, conserves dose across the interface, reaches the eq "
          "7.50 ratio at long times, and reproduces the printed boron "
          "against phosphorus asymmetry")


if __name__ == "__main__":
    _selftest()
