"""Opt-in charged-interstitial (Fermi-level) correction to the box TED duration (D-51, proposed; off by default).

Silicon self-interstitials exist in neutral, negative and positive charge states. Their total equilibrium
concentration therefore depends on the local Fermi level,

    C_I*(n) / C_I*(n_i) = (1 + b_m n/n_i + b_p n_i/n) / (1 + b_m + b_p),
    b_m = exp(-(Eg/2 - (E_C - E_I-)) / kT),   b_p = exp(((E_I+ - E_V) - Eg/2) / kT),

the standard charge-state sum with E_i at midgap and unit degeneracy (assumptions). The levels are the ones Giles
1991 used for this purpose: E_C - E_I- = 0.09 eV and E_I+ - E_V = 0.34 eV (Giles, J. Electrochem. Soc. 138, 1160,
doi 10.1149/1.2085734, PDF p.6, page image read 2026-12-12). Eg(T) = 1.17 - 4.73e-4 T^2 / (T + 636) eV
(Thurmond 1975 form, J. Electrochem. Soc. 122, 1133; DOI not confirmed; assumption, not page-read here) and n_i is
diffusivity.ni_intrinsic.

In the box model the {311} store Q L drains at D_I C_I* (S - 1) / L with S set by the cluster equilibrium. Holding S,
a larger total C_I* drains the store faster, so tau (and the enhanced budget) divides by the ratio above. An implant
that makes its own region p-type (boron) gets more I+ and less TED; an n-type one (phosphorus) gets slightly more.
How the ratio is averaged over the implanted region is a choice: "profile" weights it by the as-implanted
concentration (where the +1 interstitials start), "peak" takes it at the peak; active_cap_cm3 caps the dopant that
counts toward carriers (inactive boron above the cap).

Evidence (tcad-plan research/1212/phosphorus-ted-report.md): Hofker 70 keV 1e14 boron 700-900 C x_j rms 4.7 % ->
2.5 % (icf set); it moves Giles' phosphorus only about 11 %, so it does not explain the phosphorus shortfall.
"""
from __future__ import annotations

import math

import numpy as np

from .adapters import celsius_to_kelvin, kt_ev
from .diffusivity import ni_intrinsic

GILES1991_ACCEPTOR_LEVEL_EV = 0.09   # E_C - E_I-, Giles 1991 JES p.6 (page image read)
GILES1991_DONOR_LEVEL_EV = 0.34      # E_I+ - E_V, same page; Giles 1991 APL abstract gives 0.39
WEIGHTINGS = ("profile", "peak")
DONORS = ("phosphorus", "arsenic", "antimony")
ACCEPTORS = ("boron", "indium")
THURMOND_EG = (1.17, 4.73e-4, 636.0)   # Eg0 eV, alpha eV/K, beta K (Thurmond 1975 form; assumption)
SI_GAP_MAX_EV = 1.12                    # levels must lie inside the gap (room-temperature Si gap)


class ChargedInterstitialError(ValueError):
    """Bad charged_interstitials option."""


def bandgap_ev(temp_c):
    """Eg(T) in eV, Thurmond form (assumption, see module docstring)."""
    eg0, alpha, beta = THURMOND_EG
    tk = celsius_to_kelvin(float(temp_c))
    return eg0 - alpha * tk * tk / (tk + beta)


def ci_ratio_local(temp_c, n_over_ni, acceptor_level_ev=GILES1991_ACCEPTOR_LEVEL_EV,
                   donor_level_ev=GILES1991_DONOR_LEVEL_EV):
    """C_I*(n) / C_I*(n_i) for electron concentration n = n_over_ni * n_i (array or scalar)."""
    kt = kt_ev(temp_c)
    half_gap = bandgap_ev(temp_c) / 2.0
    bm = math.exp(-(half_gap - acceptor_level_ev) / kt)
    bp = math.exp((donor_level_ev - half_gap) / kt)
    r = np.asarray(n_over_ni, dtype=float)
    return (1.0 + bm * r + bp / r) / (1.0 + bm + bp)


def ci_ratio(temp_c, x_um, conc_cm3, species, weighting="profile", active_cap_cm3=None,
             acceptor_level_ev=GILES1991_ACCEPTOR_LEVEL_EV, donor_level_ev=GILES1991_DONOR_LEVEL_EV):
    """Fermi-level factor on the implant's D_I C_I*, averaged over the as-implanted region (see module docstring)."""
    sp = species.lower()
    if sp not in DONORS + ACCEPTORS:
        raise ChargedInterstitialError(f"{species}: not a known donor {DONORS} or acceptor {ACCEPTORS}")
    if weighting not in WEIGHTINGS:
        raise ChargedInterstitialError(f"weighting must be one of {WEIGHTINGS}, got {weighting!r}")
    x = np.asarray(x_um, dtype=float)
    c = np.asarray(conc_cm3, dtype=float)
    if c.shape != x.shape or c.size < 2 or np.any(c < 0) or not np.any(c > 0):
        raise ChargedInterstitialError("conc_cm3 must match x_um, be non-negative and not all zero")
    if active_cap_cm3 is not None:
        if not active_cap_cm3 > 0:
            raise ChargedInterstitialError("active_cap_cm3 must be positive")
        c_act = np.minimum(c, float(active_cap_cm3))
    else:
        c_act = c
    ni = ni_intrinsic(temp_c)
    half = c_act / 2.0
    maj = half + np.sqrt(half * half + ni * ni)
    n_over_ni = maj / ni if sp in DONORS else ni / maj
    r = ci_ratio_local(temp_c, n_over_ni, acceptor_level_ev, donor_level_ev)
    if weighting == "peak":
        return float(r[int(np.argmax(c))])
    return float(np.trapezoid(r * c, x) / np.trapezoid(c, x))


def parse_options(opt):
    """True -> defaults; dict with weighting, active_cap_cm3, acceptor_level_ev, donor_level_ev."""
    if opt is True:
        return {}
    if not isinstance(opt, dict):
        raise ChargedInterstitialError("charged_interstitials must be True or a dict of options")
    allowed = {"weighting", "active_cap_cm3", "acceptor_level_ev", "donor_level_ev"}
    extra = set(opt) - allowed
    if extra:
        raise ChargedInterstitialError(f"unknown charged_interstitials keys {sorted(extra)}; allowed {sorted(allowed)}")
    for k in ("acceptor_level_ev", "donor_level_ev"):
        if k in opt and not 0.0 <= float(opt[k]) <= SI_GAP_MAX_EV:
            raise ChargedInterstitialError(f"{k} must lie inside the Si gap (0 to 1.12 eV)")
    return dict(opt)
