"""
lateral.py

Two-dimensional masked implant (milestone I5, specs/I5_lateral.md): the separable model of Furukawa,
Matsumura and Ishiwara, depth profile times a lateral erfc factor.

  Eq 1 (single edge at x = 0, mask for x < 0, opening for x > 0)
        C(x, y) = C1D(y) * 0.5 erfc(-x / (sqrt(2) sigma_x))
  Eq 2 (opening of half-width a centred on x = 0)
        C(x, y) = C1D(y) * 0.5 [erfc((x - a) / (sqrt(2) sigma_x)) - erfc((x + a) / (sqrt(2) sigma_x))]
  Eq 3  sigma_x = <dX> = dR_perp / sqrt(2)                                   (furukawa1972 p.142)
  Eq 4  Hobler sigma_x(z, E) = sigma_z(E) (1/a1) ln[exp(a1 P1) + exp(a1 P2)] (hobler1987 eqs 9b, 10a-10b)

Furukawa's erfc is the integral from t to infinity of exp(-u^2) with a 1/sqrt(pi) prefactor; eqs 1 and 2
use the standard normalised erfc (Vol I ch03). Eq 1 and eq 2 are ICF eqs 8.20-8.21 in structure.

Two lateral parameters, never interchangeable:
  sigma_x   Cartesian lateral standard deviation, the number that goes into the erfc.
  dR_perp   radial lateral straggle; sigma_x = dR_perp / sqrt(2).
Every source declares which one it supplies, and `lateral_factor` refuses the other keyword for it.

Sources (D-5, D-19):
  gibbons1975   default; supplies dR_perp (the Gibbons "lateral standard deviation" column is the radial
                straggle, C-13 and C-41 settled), log-log interpolation between sheet energies.
  furukawa1972  supplies sigma_x = <dX> from Table I(a), linear interpolation between table energies.
  hobler1987    supplies sigma_x(z); coefficients second-hand, a cross-check only (C-41).
  placeholder   a caller value with no source; either keyword; the output carries `status: placeholder`.
No source extrapolates: energies outside a table, and a Hobler sigma_x <= 0, are refused.

Units: x, y, a, sigma in um at the API; Furukawa's Angstrom are converted on load. Tilt is not modelled
and a non-zero tilt is refused.
"""

from __future__ import annotations

import math

import numpy as np

SQRT2 = math.sqrt(2.0)

# Furukawa, Matsumura, Ishiwara 1972, Table I(a) (JJAP 11 p.138): Cartesian <dX> in Angstrom, ions in Si.
# Registry imp.furukawa.dX.* (VERIFIED VR#27). Only these five entries are transcribed.
# Boron has two rows on that page: B, with LSS electronic stopping (1267 A at 100 keV), and B*, with Eisen's
# experimental electronic stopping (857 A), which the footnote says fits the measured boron range. The B* row is
# used (Track default, referee audit 2026-12-12 finding 7; page image read 2026-12-12): it also matches Gibbons
# dR_perp/sqrt(2) = 851 A, where the B row was 48 % high. The B row is kept below, labelled, unused.
FURUKAWA_DX_ANGSTROM = {
    "phosphorus": {40.0: 175.0, 60.0: 249.0, 100.0: 393.0},
    "arsenic": {100.0: 146.0},
    "boron": {100.0: 857.0},          # B* row (Eisen S_e), registry imp.furukawa.dX.Bstar.100keV
}
FURUKAWA_DX_BORON_LSS_ANGSTROM = {100.0: 1267.0}  # B row (LSS S_e), registry imp.furukawa.dX.B.100keV
ANGSTROM_PER_UM = 1e4

# Gibbons, Johnson, Mylroie 1975, LSS sheets for ions in Si, column "lateral standard deviation" in um,
# which is the radial dR_perp (D-5). Registry imp.gibbons.<ion>.<E>keV.dRperp (VERIFIED VP1201c);
# sheets: B p6, P p24, As p4, Sb (gibbons1975_si_sheets).
GIBBONS_DRPERP_UM = {
    "boron": {20.0: 0.0409, 50.0: 0.0793, 100.0: 0.1203, 150.0: 0.1480},
    "phosphorus": {20.0: 0.0139, 50.0: 0.0304, 100.0: 0.0560, 150.0: 0.0795},
    "arsenic": {20.0: 0.0062, 50.0: 0.0122, 100.0: 0.0210, 150.0: 0.0295},
    "antimony": {20.0: 0.0045, 50.0: 0.0084, 100.0: 0.0138, 150.0: 0.0188},
}

# Hobler, Langer, Selberherr 1987 (SSE 30, 445-455), amorphous Si, valid 10-300 keV (p.448).
# Coefficients as transcribed in tcad-plan refs/sources_C_process.md 4c (one reader): second-hand.
# Table 1: Rp = a1 E^a2 + a3 (um, E keV); Table 2: sigma_z, same form; Table 5: sigma_x, a1..a9 of eq 10.
HOBLER_ENERGY_RANGE_KEV = (10.0, 300.0)
HOBLER_RP = {
    "boron": (0.00969, 0.767, -0.01815),
    "phosphorus": (0.001555, 0.958, 0.000826),
    "arsenic": (0.000688, 0.983, 0.003962),
    "antimony": (0.000668, 0.921, 0.005072),
}
HOBLER_SIGMA_Z = {
    "boron": (0.0521, 0.216, -0.0684),
    "phosphorus": (0.002242, 0.659, -0.003435),
    "arsenic": (0.000402, 0.874, 0.000582),
    "antimony": (0.000241, 0.884, 0.000923),
}
HOBLER_SIGMA_X = {
    "boron": (-1.443, -0.005637, 1.558, 0.003511, 1.189, -0.013185, -0.2271, 0.014883, 1.422),
    "phosphorus": (-0.9488, 0.002793, 1.205, -0.001370, 1.043, -0.003208, -0.1201, 0.003528, 1.320),
    "arsenic": (-6.724, 0.000582, 0.5117, -0.000649, 0.3709, -0.000512, 0.1299, 0.000375, 0.7277),
    "antimony": (-13.884, 0.000481, 0.3685, -0.001024, 0.4838, -0.000110, 0.1357, -0.000425, 0.7529),
}

# Which lateral parameter each source supplies (spec Interface). The placeholder takes either.
SOURCE_SUPPLIES = {
    "gibbons1975": "dR_perp",
    "furukawa1972": "sigma_x",
    "hobler1987": "sigma_x",
    "placeholder": None,
}
SOURCE_STATUS = {
    "gibbons1975": "verified in print",
    "furukawa1972": "verified in print",
    "hobler1987": "second-hand",
    "placeholder": "placeholder",
}
DEFAULT_LATERAL_SOURCE = "gibbons1975"  # D-5 (C-13, C-41 settled)
PLACEHOLDER_WARNING = "status: placeholder (lateral value supplied by the caller, no source; C-13, C-41)"
HOBLER_WARNING = "hobler1987: coefficients second-hand, cross-check only (C-41)"


def _species_table(table, species, source):
    if species not in table:
        raise ValueError(f"{source} carries no lateral value for {species!r}; "
                         f"available: {', '.join(sorted(table))}")
    return table[species]


def _bracket(energies, energy_kev, source, species):
    """Exact hit, or the pair of table energies around energy_kev; anything outside is refused."""
    ks = sorted(energies)
    e = float(energy_kev)
    if e in energies:
        return e, e
    for lo, hi in zip(ks, ks[1:]):
        if lo < e < hi:
            return lo, hi
    raise ValueError(f"{source}: {species} at {e:g} keV is outside the tabulated energies "
                     f"{', '.join(f'{k:g}' for k in ks)} keV; refusing to extrapolate")


def furukawa_sigma_x_um(species, energy_kev):
    """Furukawa Table I(a) <dX> in um (Cartesian sigma_x); linear between table energies, no extrapolation."""
    table = _species_table(FURUKAWA_DX_ANGSTROM, species, "furukawa1972")
    lo, hi = _bracket(table, energy_kev, "furukawa1972", species)
    if lo == hi:
        return table[lo] / ANGSTROM_PER_UM
    w = (float(energy_kev) - lo) / (hi - lo)
    return (table[lo] + w * (table[hi] - table[lo])) / ANGSTROM_PER_UM


def gibbons_dR_perp_um(species, energy_kev):
    """Gibbons lateral standard deviation (radial dR_perp) in um; log-log between sheet energies (D-19)."""
    table = _species_table(GIBBONS_DRPERP_UM, species, "gibbons1975")
    lo, hi = _bracket(table, energy_kev, "gibbons1975", species)
    if lo == hi:
        return table[lo]
    w = math.log(float(energy_kev) / lo) / math.log(hi / lo)
    return math.exp(math.log(table[lo]) + w * (math.log(table[hi]) - math.log(table[lo])))


def _hobler_energy(species, energy_kev):
    e = float(energy_kev)
    lo, hi = HOBLER_ENERGY_RANGE_KEV
    if not lo <= e <= hi:
        raise ValueError(f"hobler1987 fits hold only for {lo:g}-{hi:g} keV; {species} at {e:g} keV refused")
    return e


def hobler_rp_um(species, energy_kev):
    """Hobler Table 1, Rp = a1 E^a2 + a3 (eq 9a), um."""
    a1, a2, a3 = _species_table(HOBLER_RP, species, "hobler1987")
    return a1 * _hobler_energy(species, energy_kev) ** a2 + a3


def hobler_sigma_z_um(species, energy_kev):
    """Hobler Table 2, sigma_z = a1 E^a2 + a3 (eq 9b), um."""
    a1, a2, a3 = _species_table(HOBLER_SIGMA_Z, species, "hobler1987")
    return a1 * _hobler_energy(species, energy_kev) ** a2 + a3


def hobler_sigma_x_um(species, energy_kev, z_over_rp):
    """
    Hobler eq 10 with Table 5: sigma_x(z, E) = sigma_z(E) (1/a1) ln[exp(a1 P1) + exp(a1 P2)],
    P1 = a2 z' E + a3 z' + a4 E + a5, P2 = a6 z' E + a7 z' + a8 E + a9, z' = z / Rp(E).

    Second-hand coefficients, a cross-check only. A non-positive result (B 100 keV at z' = 2 gives about
    -13 nm) is outside the fit and refused, never extrapolated.
    """
    a = _species_table(HOBLER_SIGMA_X, species, "hobler1987")
    e = _hobler_energy(species, energy_kev)
    zp = float(z_over_rp)
    p1 = a[1] * zp * e + a[2] * zp + a[3] * e + a[4]
    p2 = a[5] * zp * e + a[6] * zp + a[7] * e + a[8]
    sigma = hobler_sigma_z_um(species, e) * math.log(math.exp(a[0] * p1) + math.exp(a[0] * p2)) / a[0]
    if not sigma > 0.0:
        raise ValueError(f"hobler1987 gives sigma_x = {sigma * 1e3:.1f} nm for {species} at {e:g} keV, "
                         f"z' = {zp:g}: outside the fit's validity; refused (no extrapolation)")
    return sigma


def lateral_parameter(source, species, energy_kev, z_over_rp=None):
    """
    The lateral keyword a sourced table supplies, ready for `lateral_factor(x, source=..., **result)`:
    {"dR_perp": ...} for gibbons1975, {"sigma_x": ...} for furukawa1972 and hobler1987 (which needs z').
    A placeholder has no table and is refused here.
    """
    if source == "gibbons1975":
        return {"dR_perp": gibbons_dR_perp_um(species, energy_kev)}
    if source == "furukawa1972":
        return {"sigma_x": furukawa_sigma_x_um(species, energy_kev)}
    if source == "hobler1987":
        if z_over_rp is None:
            raise ValueError("hobler1987 sigma_x depends on depth: give z_over_rp")
        return {"sigma_x": hobler_sigma_x_um(species, energy_kev, z_over_rp)}
    if source == "placeholder":
        raise ValueError("a placeholder has no table; pass the value to lateral_factor directly")
    raise ValueError(f"unknown lateral source {source!r}; accepted: {', '.join(SOURCE_SUPPLIES)}")


def resolve_sigma_x(*, source, sigma_x=None, dR_perp=None):
    """
    Check the keyword against the source and return (sigma_x in um, info). Exactly one of sigma_x and
    dR_perp; the keyword must be the one the source supplies (a placeholder takes either).
    """
    if source not in SOURCE_SUPPLIES:
        raise ValueError(f"unknown lateral source {source!r}; accepted: {', '.join(SOURCE_SUPPLIES)}")
    if (sigma_x is None) == (dR_perp is None):
        raise ValueError("give exactly one of sigma_x (Cartesian) and dR_perp (radial); they are not "
                         "interchangeable, sigma_x = dR_perp / sqrt(2)")
    keyword = "sigma_x" if sigma_x is not None else "dR_perp"
    supplies = SOURCE_SUPPLIES[source]
    if supplies is not None and keyword != supplies:
        raise ValueError(f"source {source} supplies {supplies}, not {keyword}; sigma_x and dR_perp are "
                         f"not interchangeable (sigma_x = dR_perp / sqrt(2))")
    value = float(sigma_x if sigma_x is not None else dR_perp)
    if not value > 0.0:
        raise ValueError(f"{keyword} must be positive, got {value!r}")
    sigma = value if keyword == "sigma_x" else value / SQRT2
    warnings = []
    if source == "placeholder":
        warnings.append(PLACEHOLDER_WARNING)
    if source == "hobler1987":
        warnings.append(HOBLER_WARNING)
    info = {"source": source, "lateral_parameter": keyword, "sigma_x_um": sigma, "dR_perp_um": sigma * SQRT2,
            "status": SOURCE_STATUS[source], "warnings": warnings}
    return sigma, info


_ERFC = np.vectorize(math.erfc, otypes=[float])


def lateral_factor(x_um, *, sigma_x=None, dR_perp=None, source, a_um=None, tilt_deg=0.0):
    """
    Lateral factor of eq 1 (single edge at x = 0, mask x < 0) or, with a_um, eq 2 (opening |x| < a).

    Returns (factor array, info). info names the source, the keyword given, sigma_x and dR_perp in um, the
    status word, and warnings; a placeholder carries `status: placeholder` there (for the I9 sidecar).
    """
    if float(tilt_deg) != 0.0:
        raise ValueError("tilted implants are not modelled (separable erfc model, no tilt); tilt must be 0")
    sigma, info = resolve_sigma_x(source=source, sigma_x=sigma_x, dR_perp=dR_perp)
    x = np.asarray(x_um, dtype=float)
    s = SQRT2 * sigma
    if a_um is None:
        factor = 0.5 * _ERFC(-x / s)
        info["geometry"] = "edge"
    else:
        a = float(a_um)
        if not a > 0.0:
            raise ValueError(f"opening half-width must be positive, got {a!r}")
        factor = 0.5 * (_ERFC((x - a) / s) - _ERFC((x + a) / s))
        info["geometry"] = "opening"
        info["a_um"] = a
    return factor, info


def masked_implant_2d(x_um, c1d_cm3, *, sigma_x=None, dR_perp=None, source, a_um=None, tilt_deg=0.0):
    """
    C(x, y) = C1D(y) * lateral factor(x), eq 1 or eq 2. c1d_cm3 is the depth profile on its own y grid
    (any builder of profiles.py). Returns (array of shape (len(y), len(x)), info).
    """
    factor, info = lateral_factor(x_um, sigma_x=sigma_x, dR_perp=dR_perp, source=source, a_um=a_um,
                                  tilt_deg=tilt_deg)
    return np.outer(np.asarray(c1d_cm3, dtype=float), factor), info


def lateral_distance_um(level, *, sigma_x_um):
    """
    Distance under the mask (x < 0) at which the single-edge factor of eq 1 falls to `level`, for
    0 < level < 0.5: d = sqrt(2) sigma_x erfcinv(2 level). Linear in sigma_x. Bisection on math.erfc.
    """
    lv = float(level)
    if not 0.0 < lv < 0.5:
        raise ValueError(f"level must lie strictly between 0 and 0.5 (0.5 is the mask edge), got {lv!r}")
    target = 2.0 * lv
    lo, hi = 0.0, 30.0           # erfc(0) = 1 > target > erfc(30), which underflows to 0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if math.erfc(mid) > target:
            lo = mid
        else:
            hi = mid
    return SQRT2 * float(sigma_x_um) * 0.5 * (lo + hi)
