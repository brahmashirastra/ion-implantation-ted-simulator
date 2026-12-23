"""
electrical.py

What a doped layer measures electrically. Integrated Circuit
Fabrication (ICF) section 7.7.

  Eq 7.1  J = n q v = n q mu E = sigma E, so sigma = n q mu.
  Eq 7.2  rho = 1 / (n q mu), in ohm cm.
  Eq 7.3  rho_s = rho / xj, in ohm per square. Valid only
                   where doping is uniform through the layer.
  Eq 7.4  The general case, doping and mobility both varying
                   with depth:

                       rho_s = 1 / (sigma_bar xj)
                             = 1 / (q integral_0^xj [n(x) - N_B]
                                    mu[n(x)] dx)

                   The junction sits where the profile meets the
                   background N_B.

  Caughey and Thomas, Proc. IEEE 55 (1967) 2192, eqs 1 to 4 and
  Tables I and II. The doping and field dependence of mobility in
  silicon, fitted to Irvin's resistivity curves.

Sheet resistance is the one number a process engineer quotes for a
diffused layer, and eq 7.4 is how a profile becomes that number. It
closes the loop the rest of this project opens: implant, anneal,
diffuse, then measure.

Mobility. Eq 7.4 needs mu as a function of local doping. Two sources
supply it, and both are carried.

  Sze appendix H prints the lightly doped silicon values, 1450 and 500
  cm^2/V-s. constant_mobility returns those. Mobility falls by roughly
  a decade between 1e15 and 1e20, so a constant is right only for a
  lightly doped layer, and test 4 measures what it costs.

  Caughey and Thomas eq 1 with Table I gives the doping dependence
  outright, fitted to Irvin's silicon resistivity curves and stated
  good to 10 percent up to 1e20 cm^-3. caughey_thomas_mobility returns
  that, clamped at the stated bound rather than extrapolated.

That 1e20 bound is where this module stops being trustworthy, and it
coincides with the one solid solubility value the project has, so the
same doses break both. Boron at 30 keV crosses near 3e15 cm^-2, above
anything modelled here. PROVENANCE.md tabulates it.

The second closes a loop. ICF figure 7.15 is Irvin's curves, and the
well-design example reads a surface concentration off it, a value
this project had to inherit because no mobility source was available.
Caughey and Thomas fitted the same curves, so evaluating eq 1 does
what reading that figure does. Eq 7.4 then returns 867 ohm/sq for the
worked example against the printed 900, computed from the profile with
no curve read. Test 5.

Named mobility models (milestone I8, specs/I8_mobility.md; Vol I ch03
decision box). `mobility(species_or_carrier, N, model=...)` and
`mobility_model(...)` name the model in every result:

  caughey_thomas1967  eq 1, Table I (default; the model behind ICF
                      figure 7.15 and the 867 / 900 check), clamped at
                      1e20 cm^-3 with a warning.
  masetti1983         Masetti, Severi and Solmi, IEEE TED 30 (1983) 764,
                      Table I: eq 1 for electrons, one row each for As and
                      P (the donor picks the row), eq 4 for holes in
                      boron-doped silicon, whose mu_max is not reduced by
                      mu0. No clamp (no validity bound in the source as
                      read); a warning above 1e20 cm^-3, the project's
                      validity (C-11, C-31; D-6). Boron alpha 0.719 and
                      p_c 9.23e16 are blotted in the print and inferred
                      from the printed 160.3 cm^2/V-s at 1e18 (C-07).

Warnings are Python warnings (MobilityWarning) and are also returned
with each result, so the structure sidecar (I9) can carry them.

Units: depth in um on grids, concentration cm^-3, mobility cm^2/V-s,
sheet resistance ohm per square, conductivity per ohm cm.
"""

from __future__ import annotations

import warnings
from types import MappingProxyType
from typing import NamedTuple

import numpy as np

# Electronic charge, coulombs. Printed in the Gibbons unit-conversion
# list of section 3.3 alongside the Bohr radius and permittivity.
Q_COULOMB = 1.602e-19

# Lightly doped silicon drift mobilities at 300 K, Sze appendix H,
# "Properties of Si and GaAs". These are the zero-doping limits, not a
# doping-dependent model. See the module docstring.
MU_N_LIGHT = 1450.0        # electrons, cm^2/V-s
MU_P_LIGHT = 500.0         # holes, cm^2/V-s

DOPANT_CARRIER = {"boron": "p", "indium": "p",
                  "arsenic": "n", "antimony": "n", "phosphorus": "n"}

# Caughey and Thomas, Proc. IEEE 55 (1967) 2192, eq 1 and Table I. The
# doping dependence of mobility, fitted to Irvin's composite silicon
# resistivity curves:
#
#     mu = (mu_max - mu_min) / (1 + (N / N_ref)^alpha) + mu_min
#
# Entries are (mu_max, mu_min, alpha, N_ref). The paper states the fit
# holds to better than 10 percent up to 1e20 cm^-3.
#
# This is the model ICF figure 7.15 folds in: Caughey and Thomas fit
# Irvin, and ICF reads Irvin. Computing it is therefore the same
# operation as reading that figure, which is what closes the one
# inherited figure reading in predep.py.
CAUGHEY_THOMAS = {
    "n": (1330.0, 65.0, 0.72, 8.5e16),
    "p": (495.0, 47.7, 0.76, 6.3e16),
}
CT_VALID_MAX_CM3 = 1e20          # stated 10 percent bound

# Masetti, Severi and Solmi 1983, Table I (printed p.766), read from the print (C-07): electrons eq 1, one
# row per donor; holes eq 4, boron-doped. Boron alpha and p_c are blotted in the scan; 0.719 and 9.23e16
# reproduce the paper's 160.3 cm^2/V-s at 1e18 (own calculation, C-07, D-6). The competing values B C_s
# 5.10e20 (an OCR misreading) and As C_s 3.34e20 (not in the paper) are not carried (D-23).
MASETTI_1983 = MappingProxyType({
    "arsenic": MappingProxyType({"mu0": 52.2, "mu_max": 1417.0, "mu1": 43.4, "C_r": 9.68e16, "C_s": 3.43e20,
                                 "alpha": 0.680, "beta": 2.00}),
    "phosphorus": MappingProxyType({"mu0": 68.5, "mu_max": 1414.0, "mu1": 56.1, "C_r": 9.20e16,
                                    "C_s": 3.41e20, "alpha": 0.711, "beta": 1.98}),
    "boron": MappingProxyType({"mu0": 44.9, "mu_max": 470.5, "mu1": 29.0, "C_r": 2.23e17, "C_s": 6.10e20,
                               "alpha": 0.719, "beta": 2.00, "p_c": 9.23e16}),
})
# No Masetti validity bound is applied (T-I8-2, D-6); above this the project itself is outside its validity
# (C-11, C-31), the same threshold as the CT clamp, so a warning is emitted.
MASETTI_WARN_ABOVE_CM3 = CT_VALID_MAX_CM3

MOBILITY_MODELS = ("caughey_thomas1967", "masetti1983")
DEFAULT_MOBILITY_MODEL = "caughey_thomas1967"      # Vol I ch03 decision box
MOBILITY_SOURCES = MappingProxyType({
    "caughey_thomas1967": "caughey1967 eq 1, Table I p.2192; clamped at 1e20 cm^-3",
    "masetti1983": "masetti1983 eqs 1, 4, Table I p.766; no clamp, warning above 1e20 cm^-3",
})

# Caughey and Thomas eq 2 and Table II, the field dependence, as
# (v_m cm/s, E_c V/cm, beta). Ledgered for completeness and not
# consumed: diffusion in this project happens with no applied field,
# and the internal field of extrinsic.py enters through eq 7.41
# instead. Kept because the low-field limit mu_0 = v_m / E_c is a
# printed cross-check on Table I, asserted in test 8.
CT_FIELD = {
    "n": (1.1e7, 8.0e3, 2.0),
    "p": (9.5e6, 1.95e4, 1.0),
}


def caughey_thomas_mobility(species, clamp=True):
    """
    Doping-dependent mobility, Caughey and Thomas eq 1 with Table I.

    Returns a callable of local doping in cm^-3, so it drops into
    sheet_resistance in place of constant_mobility. The carrier type
    follows the dopant: boron and indium give holes, the rest
    electrons.

    N is taken as the local dopant concentration. Strictly the
    scattering density is the total ionized impurity concentration,
    which near the junction also includes the background, but the eq
    7.4 integrand carries a factor of (n - N_B) that vanishes there,
    so the difference does not reach the answer.

    With clamp true, concentrations above the stated 1e20 validity
    bound are evaluated at that bound rather than extrapolated. The
    function is nearly flat at mu_min by then, so the clamp changes
    little and keeps the model inside the range its authors state.
    """
    mu_max, mu_min, alpha, n_ref = CAUGHEY_THOMAS[
        DOPANT_CARRIER[species.lower()]]

    def mu_of_c(c_cm3):
        n = np.abs(np.asarray(c_cm3, dtype=float))
        if clamp:
            n = np.minimum(n, CT_VALID_MAX_CM3)
        return (mu_max - mu_min) / (1.0 + (n / n_ref) ** alpha) + mu_min

    mu_of_c.model = "caughey_thomas1967"
    return mu_of_c


class MobilityError(ValueError):
    """Unknown mobility model, species or carrier, or a Masetti call that has no row for it."""


class MobilityWarning(UserWarning):
    """Doping above a mobility model's validity (clamped for CT, evaluated for Masetti)."""


class MobilityResult(NamedTuple):
    """Mobility with the model that produced it; warnings are sidecar text (I9)."""
    mu_cm2Vs: np.ndarray
    model: str
    carrier: str
    row: str
    warnings: tuple


def _resolve_mobility(species_or_carrier, model):
    if not isinstance(model, str):
        raise TypeError(f"a mobility model is selected by name ({', '.join(MOBILITY_MODELS)}), "
                        f"not by {type(model).__name__}; models are never combined")
    if model not in MOBILITY_MODELS:
        raise MobilityError(f"unknown mobility model {model!r}; accepted: {', '.join(MOBILITY_MODELS)}")
    key = str(species_or_carrier).lower()
    if key in ("n", "p"):
        carrier = key
    elif key in DOPANT_CARRIER:
        carrier = DOPANT_CARRIER[key]
    else:
        raise MobilityError(f"unknown species or carrier {species_or_carrier!r}; accepted: n, p, "
                            f"{', '.join(sorted(DOPANT_CARRIER))}")
    if model == "caughey_thomas1967":
        return carrier, ("electrons" if carrier == "n" else "holes")
    if key == "n":
        raise MobilityError("Masetti electrons need the donor species (arsenic or phosphorus) to pick the "
                            "Table I row")
    row = "boron" if key == "p" else key
    if row not in MASETTI_1983:
        raise MobilityError(f"Masetti 1983 Table I has rows for boron, arsenic and phosphorus only; "
                            f"{species_or_carrier!r} is refused rather than extrapolated")
    return carrier, row


def _ct(n, carrier):
    mu_max, mu_min, alpha, n_ref = CAUGHEY_THOMAS[carrier]
    return (mu_max - mu_min) / (1.0 + (n / n_ref) ** alpha) + mu_min


def _masetti(n, row):
    r = MASETTI_1983[row]
    with np.errstate(divide="ignore", over="ignore"):
        tail = r["mu1"] / (1.0 + (r["C_s"] / n) ** r["beta"])
        if row == "boron":
            # Eq 4: mu_p = mu0 exp(-p_c/p) + mu_max/[1 + (p/C_r)^alpha] - mu1/[1 + (C_s/p)^beta].
            head = r["mu0"] * np.exp(-r["p_c"] / n) + r["mu_max"] / (1.0 + (n / r["C_r"]) ** r["alpha"])
        else:
            # Eq 1: mu_n = mu0 + (mu_max - mu0)/[1 + (n/C_r)^alpha] - mu1/[1 + (C_s/n)^beta].
            head = r["mu0"] + (r["mu_max"] - r["mu0"]) / (1.0 + (n / r["C_r"]) ** r["alpha"])
    return head - tail


def _evaluate(n, model, carrier, row):
    msgs = []
    if model == "caughey_thomas1967":
        if np.any(n > CT_VALID_MAX_CM3):
            msgs.append(f"caughey_thomas1967: doping up to {float(np.max(n)):.3g} cm^-3 clamped at 1e20 cm^-3, "
                        f"the stated 10 percent validity bound")
        mu = _ct(np.minimum(n, CT_VALID_MAX_CM3), carrier)
    else:
        if np.any(n > MASETTI_WARN_ABOVE_CM3):
            msgs.append(f"masetti1983: doping up to {float(np.max(n)):.3g} cm^-3 above 1e20 cm^-3, outside the "
                        f"project's validity (C-11, C-31); no clamp applied (T-I8-2)")
        mu = _masetti(n, row)
    for m in msgs:
        warnings.warn(m, MobilityWarning, stacklevel=3)
    return mu, tuple(msgs)


def mobility(species_or_carrier, N_cm3, model=DEFAULT_MOBILITY_MODEL):
    """
    Low-field mobility, cm^2/V-s, from a named model, returned with that name (MobilityResult).

    species_or_carrier: a dopant (boron, indium -> holes; arsenic, phosphorus, antimony -> electrons) or a
    carrier "n"/"p". caughey_thomas1967 depends on the carrier only. masetti1983 picks its Table I row by
    species: arsenic or phosphorus for electrons ("n" alone is refused), boron (or "p") for holes; antimony
    and indium have no row and are refused. N is the local dopant concentration (absolute value taken).
    """
    carrier, row = _resolve_mobility(species_or_carrier, model)
    n = np.abs(np.asarray(N_cm3, dtype=float))
    mu, msgs = _evaluate(n, model, carrier, row)
    return MobilityResult(mu_cm2Vs=mu, model=model, carrier=carrier, row=row, warnings=msgs)


class MobilityModel:
    """
    A named mobility model as a callable of concentration (cm^-3 -> cm^2/V-s), for sheet_resistance_ohm_sq.
    `model`, `carrier` and `row` name it; `warnings` collects each distinct warning raised by its calls.
    """

    def __init__(self, species_or_carrier, model=DEFAULT_MOBILITY_MODEL):
        self.carrier, self.row = _resolve_mobility(species_or_carrier, model)
        self.model = model
        self.species_or_carrier = species_or_carrier
        self.warnings = []

    def __call__(self, c_cm3):
        mu, msgs = _evaluate(np.abs(np.asarray(c_cm3, dtype=float)), self.model, self.carrier, self.row)
        self.warnings.extend(m for m in msgs if m not in self.warnings)
        return mu

    def __repr__(self):
        return f"MobilityModel({self.species_or_carrier!r}, model={self.model!r})"


def mobility_model(species_or_carrier, model=DEFAULT_MOBILITY_MODEL):
    """The named model as a callable for eq 7.4 (see MobilityModel)."""
    return MobilityModel(species_or_carrier, model)


def mobility_banner(model=DEFAULT_MOBILITY_MODEL):
    """One line naming the mobility model and its source, printed with every run's output."""
    if model not in MOBILITY_MODELS:
        raise MobilityError(f"unknown mobility model {model!r}; accepted: {', '.join(MOBILITY_MODELS)}")
    return f"mobility model: {model} ({MOBILITY_SOURCES[model]})"


def caughey_thomas_low_field_mobility(carrier):
    """
    Low-field mobility from the field-dependence table, mu_0 = v_m /
    E_c, Caughey and Thomas Table II. The paper prints 487 for holes
    and 1375 for electrons.

    An independent cross-check on Table I: the two tables were fitted
    to different data, so their low-field limits agreeing to a few
    percent is evidence for both.
    """
    v_m, e_c, _ = CT_FIELD[carrier]
    return v_m / e_c


def constant_mobility(species):
    """
    Lightly doped mobility for the carrier a dopant produces, from Sze
    appendix H.

    Boron and indium are acceptors, so the carriers are holes at 500
    cm^2/V-s. Arsenic, antimony and phosphorus are donors, so electrons
    at 1450.

    Returns a callable of concentration, ignoring its argument, so it
    drops into sheet_resistance in place of a real model. That it
    ignores concentration is the whole limitation.
    """
    mu = (MU_P_LIGHT if DOPANT_CARRIER[species.lower()] == "p"
          else MU_N_LIGHT)

    def mu_of_c(c_cm3):
        return np.full_like(np.asarray(c_cm3, dtype=float), mu)

    return mu_of_c


def junction_depth_um(x_um, c_cm3, background_cm3):
    """
    Depth where the profile falls to the background doping, the
    junction as eq 7.4 defines it.

    Found by interpolating between the two grid points that straddle
    the crossing, so the answer is not tied to the grid spacing.
    Raises if the profile never reaches the background, which means
    the grid is too shallow to contain the junction.
    """
    x = np.asarray(x_um, dtype=float)
    c = np.asarray(c_cm3, dtype=float)
    nb = float(background_cm3)
    above = c >= nb
    if not above[0]:
        raise ValueError("Profile starts below the background; there is "
                         "no junction at the surface.")
    if above.all():
        raise ValueError("Profile never falls to the background on this "
                         "grid; extend it deeper.")
    i = int(np.argmax(~above))          # first index below background
    c0, c1 = c[i - 1], c[i]
    # Interpolate in log concentration, which is where these profiles
    # are close to straight.
    f = (np.log(c0) - np.log(nb)) / (np.log(c0) - np.log(c1))
    return float(x[i - 1] + f * (x[i] - x[i - 1]))


def sheet_resistance_ohm_sq(x_um, c_cm3, background_cm3, mobility):
    """
    Sheet resistance of a diffused layer, eq 7.4.

    Integrates the net carrier concentration times its mobility from
    the surface to the junction, then inverts. Only the part of the
    profile above the background conducts in the layer, which is what
    subtracting N_B expresses.

    Parameters
    ----------
    x_um            : depth grid, um
    c_cm3           : dopant concentration at each depth, cm^-3
    background_cm3  : substrate doping N_B, cm^-3
    mobility        : callable mapping a concentration array to a
                      mobility array in cm^2/V-s. constant_mobility
                      supplies the lightly doped limit.

    Returns
    -------
    Sheet resistance in ohm per square.
    """
    x = np.asarray(x_um, dtype=float)
    c = np.asarray(c_cm3, dtype=float)
    nb = float(background_cm3)
    xj = junction_depth_um(x, c, nb)

    # Integrate over the layer only, from the surface to the junction,
    # with the junction added as an explicit endpoint so the upper
    # limit is exact rather than the nearest grid point.
    keep = x < xj
    xi = np.append(x[keep], xj)
    ci = np.append(c[keep], nb)
    net = ci - nb
    integrand = net * np.asarray(mobility(ci), dtype=float)
    # Depth in um, so 1e-4 puts the integral in cm^-2.
    sheet_carriers = np.trapezoid(integrand, xi) * 1e-4
    if sheet_carriers <= 0.0:
        raise ValueError("Layer carries no net conduction.")
    return 1.0 / (Q_COULOMB * sheet_carriers)


def average_conductivity(x_um, c_cm3, background_cm3, mobility):
    """
    Average conductivity of the layer, per ohm cm. Eq 7.4 read as
    sigma_bar = 1 / (rho_s xj), which is the quantity Irvin's curves
    plot against surface concentration.
    """
    rs = sheet_resistance_ohm_sq(x_um, c_cm3, background_cm3, mobility)
    xj_cm = junction_depth_um(x_um, c_cm3, background_cm3) * 1e-4
    return 1.0 / (rs * xj_cm)


def effective_mobility(x_um, c_cm3, background_cm3, rho_s_ohm_sq):
    """
    Mobility a measured sheet resistance implies, averaging over the
    layer.

    Eq 7.4 solved for a single mu taken outside the integral:

        mu_eff = 1 / (q rho_s integral_0^xj [n(x) - N_B] dx)

    This is the one route from printed numbers to a mobility without
    reading a curve. Given a profile and a measured sheet resistance,
    it returns the concentration-weighted average mobility the layer
    must have had. Applied to the well-design example it converts
    the book's Irvin-curve reading into a number that can be compared
    against the lightly doped constants, which is how test 4 measures
    the size of the mobility difference.
    """
    x = np.asarray(x_um, dtype=float)
    c = np.asarray(c_cm3, dtype=float)
    nb = float(background_cm3)
    xj = junction_depth_um(x, c, nb)
    keep = x < xj
    xi = np.append(x[keep], xj)
    ci = np.append(c[keep], nb)
    dose = np.trapezoid(ci - nb, xi) * 1e-4      # cm^-2
    return 1.0 / (Q_COULOMB * float(rho_s_ohm_sq) * dose)


# Self-tests. The uniform case must collapse eq 7.4 onto eq 7.3, and
# the well-design example supplies every printed target.
def _selftest(check=lambda label: None):
    """Legacy numbered self-test; check(label) is called as each numbered check starts."""
    import math

    print(mobility_banner())  # I8: every run names its mobility model
    from .predep import gaussian_drivein_profile
    from .predep import junction_depth_um as analytic_xj

    check("1")
    # Test 1: eq 7.4 must reduce to eq 7.3 for uniform doping. A slab
    # doped n on a negligible background has rho = 1/(n q mu) and
    # rho_s = rho / xj, which eq 7.4 has to reproduce exactly.
    n_slab, w_um, mu_slab = 1e17, 1.0, 800.0
    x = np.linspace(0.0, 2.0, 200001)
    nb_small = 1e10
    c_slab = np.where(x <= w_um, n_slab, nb_small * 0.5)
    rs_num = sheet_resistance_ohm_sq(
        x, c_slab, nb_small,
        lambda c: np.full_like(np.asarray(c, float), mu_slab))
    rho_analytic = 1.0 / (n_slab * Q_COULOMB * mu_slab)
    rs_analytic = rho_analytic / (w_um * 1e-4)
    print(f"(1) uniform slab: eq 7.4 gives {rs_num:.4f} ohm/sq, "
          f"eq 7.3 gives {rs_analytic:.4f} "
          f"({abs(rs_num - rs_analytic) / rs_analytic:.2e} relative)")
    assert abs(rs_num - rs_analytic) / rs_analytic < 1e-4

    check("2")
    # Test 2: junction depth against the eq 7.15 closed form. The
    # drive-in Gaussian of the well-design example has an analytic
    # junction depth, so the numerical crossing must land on it.
    CS, CB, DT = 4e17, 1e15, 3.7e-9
    q_well = CS * math.sqrt(math.pi * DT)
    xg = np.linspace(0.0, 6.0, 600001)
    c_well = gaussian_drivein_profile(xg, q_well, DT)
    xj_num = junction_depth_um(xg, c_well, CB)
    xj_ana = analytic_xj(DT, CS, CB)
    # The printed Dt is rounded to 3.7e-9 where 3.755e-9 puts the
    # junction at exactly 3 um, so the crossing lands a little under
    # the printed depth. That is the same rounding band the rest of the
    # project carries.
    print(f"(2) junction depth: numerical {xj_num:.5f} um against the "
          f"eq 7.15 closed form {xj_ana:.5f} um, and the printed 3 um "
          f"to {abs(xj_num - 3.0) / 3.0:.1%}")
    assert abs(xj_num - xj_ana) / xj_ana < 1e-4
    assert abs(xj_num - 3.0) / 3.0 < 0.01

    check("3")
    # Test 3: the eq 7.15 identity. Sheet resistance and junction depth
    # fix the average conductivity, printed as 3.7 per ohm cm for the
    # 900 ohm/sq, 3 um layer. That relation is eq 7.3 rearranged and
    # holds whatever the mobility is.
    RHO_S, XJ = 900.0, 3.0
    sigma_printed = 1.0 / (RHO_S * XJ * 1e-4)
    print(f"(3) average conductivity from the printed pair: "
          f"{sigma_printed:.3f} per ohm cm (book: 3.7)")
    assert abs(sigma_printed - 3.7) / 3.7 < 0.01

    check("4")
    # Test 4: the mobility difference, measured rather than asserted.
    #
    # The example prints the sheet resistance, the junction depth and,
    # through Irvin's curve, the surface concentration. Eq 7.4 run
    # backwards over that profile therefore returns the effective
    # mobility the reading implies, with nothing estimated. Comparing
    # it against the Sze lightly doped hole mobility is the size of
    # what a constant cannot do.
    mu_eff = effective_mobility(xg, c_well, CB, RHO_S)
    ratio = MU_P_LIGHT / mu_eff
    print(f"(4) effective hole mobility implied by the printed 900 "
          f"ohm/sq layer: {mu_eff:.0f} cm^2/V-s, against the Sze "
          f"lightly doped 500. A constant overstates it {ratio:.1f} "
          f"times")
    assert 100.0 < mu_eff < 250.0
    assert 2.0 < ratio < 5.0

    # And the consequence for the answer: the constant-mobility run
    # lands the sheet resistance low by that same factor, because eq
    # 7.4 is linear in mu.
    rs_const = sheet_resistance_ohm_sq(xg, c_well, CB,
                                       constant_mobility("boron"))
    print(f"    Constant mobility gives {rs_const:.0f} ohm/sq against "
          f"the printed 900, low by {RHO_S / rs_const:.1f} times, "
          f"since eq 7.4 is linear in mobility")
    assert abs((RHO_S / rs_const) - ratio) / ratio < 0.02

    check("5")
    # Test 5: Caughey and Thomas against the printed example. This is
    # the test the module exists for.
    #
    # Eq 1 is fitted to Irvin's resistivity curves, and ICF figure 7.15
    # is Irvin's curves, so computing eq 1 does what the book does when
    # it reads Cs = 4e17 off that figure. If the chain holds, eq 7.4
    # with this mobility should return the printed 900 ohm/sq from the
    # profile alone, with no curve read and nothing fitted here.
    mu_ct = caughey_thomas_mobility("boron")
    rs_ct = sheet_resistance_ohm_sq(xg, c_well, CB, mu_ct)
    print(f"(5) Caughey and Thomas eq 1 through eq 7.4: "
          f"{rs_ct:.0f} ohm/sq against the printed 900, "
          f"{abs(rs_ct - RHO_S) / RHO_S:.1%} off. The constant-mobility "
          f"run gave {rs_const:.0f}")
    assert abs(rs_ct - RHO_S) / RHO_S < 0.15
    # It must also land near the effective mobility test 4 derived from
    # the printed numbers, since both describe the same layer.
    mu_ct_eff = effective_mobility(xg, c_well, CB, rs_ct)
    print(f"    Implied average mobility {mu_ct_eff:.0f} cm^2/V-s "
          f"against the {mu_eff:.0f} that the printed 900 requires")
    assert abs(mu_ct_eff - mu_eff) / mu_eff < 0.15

    check("6")
    # Test 6: the two Caughey and Thomas tables cross-check each other.
    # Table I gives mu_max at low doping; Table II gives mu_0 = v_m /
    # E_c. They were fitted to different data and the paper prints both
    # limits, so agreement is evidence for each.
    for carrier, printed in (("p", 487.0), ("n", 1375.0)):
        mu0 = caughey_thomas_low_field_mobility(carrier)
        mu_max = CAUGHEY_THOMAS[carrier][0]
        assert abs(mu0 - printed) / printed < 0.005
        assert abs(mu0 - mu_max) / mu_max < 0.05
    print("(6) Table II low-field limits reproduce the printed 487 and "
          "1375 cm^2/V-s, both within 5 percent of the Table I "
          "mu_max, from independent fits")

    check("7")
    # Test 7: eq 1 limits and monotonicity. It must run from mu_max at
    # low doping to mu_min at high, falling throughout.
    for sp in ("boron", "phosphorus"):
        mu_f = caughey_thomas_mobility(sp, clamp=False)
        car = DOPANT_CARRIER[sp]
        mu_max, mu_min, _, n_ref = CAUGHEY_THOMAS[car]
        grid = np.logspace(13.0, 21.0, 400)
        vals = mu_f(grid)
        assert abs(float(mu_f(np.array([1e12]))[0]) - mu_max) / mu_max < 0.01
        assert float(vals[-1]) < 1.15 * mu_min
        assert np.all(np.diff(vals) < 0.0)
        # At N_ref the bracket is exactly 2, so eq 1 returns the mean of
        # the two limits. That is the one point the form fixes outright.
        assert abs(float(mu_f(np.array([n_ref]))[0])
                   - 0.5 * (mu_max + mu_min)) < 1e-9
    print("(7) Eq 1 runs from mu_max to mu_min, falls monotonically, "
          "and returns their mean at N_ref for both carriers")

    check("8")
    # Test 8: sheet resistance rises as the layer is made shallower at
    # fixed surface concentration, which is the tradeoff eq 7.4 makes:
    # shallow junctions for short-channel control cost series
    # resistance.
    rows = []
    for dt in (3.7e-9, 1.0e-9, 3.0e-10):
        q_i = CS * math.sqrt(math.pi * dt)
        c_i = gaussian_drivein_profile(xg, q_i, dt)
        rows.append((junction_depth_um(xg, c_i, CB),
                     sheet_resistance_ohm_sq(xg, c_i, CB, mu_ct)))
    assert all(b[0] < a[0] and b[1] > a[1]
               for a, b in zip(rows, rows[1:]))
    print("(8) shallower costs resistance, at fixed surface "
          "concentration: " + ", ".join(
              f"{xj:.2f} um gives {rs:.0f} ohm/sq" for xj, rs in rows))

    check("9")
    # Test 9: an implanted and annealed layer, end to end. This is the
    # whole project in two numbers: Table 8.1 moments, a Pearson
    # profile, a TED anneal, then eq 7.4 with a sourced mobility.
    from .range_tables import build_implant_profile, range_statistics
    from .ted_anneal import anneal_with_ted

    xi = np.linspace(0.0, 1.0, 2001)
    dose = 5e13
    c0, _ = build_implant_profile(xi, "boron", 30.0, dose)
    rp_um, _ = range_statistics("boron", 30.0)
    c1, info = anneal_with_ted(xi, c0, "boron", 900.0, 30.0,
                               rp_um * 1e-4, dose)
    rs0 = sheet_resistance_ohm_sq(xi, c0, CB, mu_ct)
    rs1 = sheet_resistance_ohm_sq(xi, c1, CB, mu_ct)
    xj0 = junction_depth_um(xi, c0, CB)
    xj1 = junction_depth_um(xi, c1, CB)
    print(f"(9) boron 30 keV at 5e13, 30 s at 900 C with the "
          f"transient: junction {xj0 * 1e3:.0f} to {xj1 * 1e3:.0f} nm, "
          f"sheet resistance {rs0:.0f} to {rs1:.0f} ohm/sq")
    assert xj1 > xj0
    # The anneal deepens the junction and lowers the sheet resistance.
    # Dose is conserved, so the fall comes entirely from mobility:
    # spreading the same dopant over more depth drops the local
    # concentration, and eq 1 raises the mobility there. With a
    # constant mobility this number would not move at all, which is
    # the clearest statement of what the doping dependence adds.
    assert rs1 < rs0

    print("self-test OK: eq 7.4 reduces to eq 7.3 when doping is "
          "uniform, reproduces the printed junction depth and average "
          "conductivity of the well-design example, and returns the "
          "printed sheet resistance to 4 percent once Caughey and "
          "Thomas supply the mobility")


if __name__ == "__main__":
    _selftest()
