"""
ted_anneal.py

Full transient-enhanced-diffusion anneal: implant profile in,
annealed profile out. Ties together range_tables, solver, diffusivity
and ted.

The model is the box picture of figure 8.47. During the transient the
interstitial supersaturation sits constant at the eq 8.43 value and
lasts the eq 8.47 time tau, then drops back to one. The figure draws
exactly that box, with the shaded area labelled TED = enhancement
times tau.

The box is exact, not a convenience. Section 8.9 states that while enough
clusters remain, some grow and others shrink and the balance holds the
supersaturation steady. Eq 8.45 then makes the escape flux to the
surface d_I C_I_max / R_p, which is constant because C_I_max is, so
the stored dose drains linearly and the clusters run out abruptly at
tau. A decaying supersaturation would be a worse reading of these
equations, not a better one.

What the box does approximate is the depth dependence. Eq 8.45 takes
its gradient over the distance R_p, and figure 8.39 draws the
interstitial profile that implies: equilibrium at the surface sink,
climbing across R_p, level beyond. Passing depth_dependent to
anneal_with_ted applies that shape instead of a uniform enhancement.

How much a given dopant gains is eq 7.52:

    D_eff = D_A (f_I C_I/C_I* + f_V C_V/C_V*)

with f_I from Table 7.4 and f_V = 1 - f_I. Boron and phosphorus are
pure interstitial diffusers, f_I = 1, so they simply scale with the
supersaturation. Arsenic at 0.4 and antimony at 0.02 take a smaller
share of it. Every species in Table 7.4 is accepted; earlier versions
of this module took boron only, because eq 7.52 had not been read
yet.

Caveats inherited from ted.py: tau assumes a dose below the
amorphization threshold, and boron-interstitial complexes stretch
real boron transients past the {311} value, so durations here are a
lower bound.

By default both phases run the dopant at its intrinsic diffusivity,
exactly as the figure 8.47 box model does, so a profile sitting above
ni has its concentration dependence and internal field neglected.
Passing concentration_dependent brings in the extrinsic.py machinery
for both phases. No printed equation says the supersaturation and the
concentration dependence multiply, so that path is a stated
assumption and stays off unless asked for.

The optional S(t, x) hook (milestone I7, specs/I7_ted.md; Vol I ch03
"The optional S(t) hook"; C-12). Passing supersaturation={"callable": f,
"label": text} or {"from_file": path} replaces the closed forms by a
caller-supplied interstitial supersaturation S(t, x), t in s from the
start of the anneal and x in um on the grid. There is no built-in S(t)
and no default number: no source held here prints a closed-form S(t)
(stolk1997, eaglesham1994, cowern1999), so a call in hook mode without a
callable or a file is refused. The supplied S enters eq 7.52 exactly as
the closed-form and override values do (f_I S + f_V C_V/C_V*, with the
chosen vacancy model), which for boron and phosphorus is D = S D_A, the
Vol I hook equation (D-21). The anneal runs through solvers.diffuse_fvm
on a vertex grid with the eq 7.52 factor as its time-dependent D
multiplier. The caller's label, and for a file its path and sha256, go
into info["provenance"] for the structure sidecar (I9). A file is JSON:
{"label": text, "t_s": [...], "S": [...]} for S(t), or with "x_um": [...]
and "S" one row per time for S(t, x); it is interpolated linearly inside
its table and refused outside it.

Units: depth in um on the grid, R_p in cm at this interface, dose
cm^-2, temperature Celsius, time seconds.
"""

from __future__ import annotations

import hashlib
import json
import warnings
from pathlib import Path

import numpy as np

from . import constants
from .damage import (
    BORON_AMORPHIZATION_RT_CM2,
    NSN_AS_100KEV_GIBBONS,
    NSN_B_100KEV_GIBBONS,
    NSN_P_100KEV_GIBBONS,
    amorphization_dose_cm2,
)
from .diffusivity import intrinsic_diffusivity, ni_intrinsic
from .extrinsic import concentration_dependent_d, diffuse_variable
from .refusals import check_nonnegative, check_positive
from .solver import diffuse
from .solvers.fvm import Grid, diffuse_fvm
from .ted import (
    BOX_TED_SETS,
    DEFAULT_TED_SET,
    F_I_TABLE_7_4,
    TedSetError,
    cowern1999_supersaturation,
    cowern1999_tau_s,
    defect_enhanced_diffusivity,
    retardation_window,
    supersaturation,
    tau_enhanced_s,
)
from .ted_ramp import ramp_budget

# Vacancy response during the transient. Eq 7.52 needs C_V/C_V*, and which
# value is right depends on how the transient compares with the time the
# vacancy population takes to notice it.
#
#   "frozen"        C_V/C_V* = 1. The default, and the justified one here,
#                   though by a smaller margin than the raw lifetimes
#                   suggest. Antoniadis and Moskowitz Table III gives an
#                   interstitial-vacancy recombination lifetime tau_V of
#                   order 9000 s at 1000 C, but that is the equilibrium
#                   value. Linearising their eq 14 about its steady state
#                   gives a relaxation rate of S/tau_V, so under a
#                   supersaturation the vacancies respond in tau_V/S, which
#                   at S = 630 is about 14 s rather than 9000. Against a
#                   transient of 0.16 s that is still a factor of ninety,
#                   so the vacancies do stay near equilibrium, but the
#                   comparison is two orders of magnitude and not five.
#
#   "steady_state"  C_V/C_V* = 1/S, from eq 7.60, C_I C_V = C_I* C_V*. ICF
#                   calls this generally assumed. It is the long-time limit,
#                   right for oxidation, which lasts hours; it is the wrong
#                   limit for TED and is offered only as the other bracket.
#
# The two barely differ whenever f_I S is large, which it is throughout the
# TED regime, so the choice is not load-bearing. Self-test 10 measures the
# spread rather than asserting it away.
VACANCY_MODELS = ("frozen", "steady_state")

# anneal_with_ted's hook keyword is also called supersaturation (spec Interface); the closed form keeps this name.
_eq_8_43_supersaturation = supersaturation

# The S(t, x) hook (I7). Accepted keys; the FVM step count is a numerical setting, not a physical value
# (design choice, D-21): CN steps of t/2000 with the giles4 start-up.
HOOK_KEYS = ("callable", "from_file", "label", "n_steps")
HOOK_FILE_KEYS = ("label", "t_s", "x_um", "S")
HOOK_N_STEPS_DEFAULT = 2000

# The OED supersaturation quoted from the oxidation repo for self-test 15 (dry, 1000 C, 60 min, from that project's
# oed.py; no import between suite repos). Disputed against the AM82 Table I measurement (provenance record).
OED_S_QUOTED = 9.27


def _check_s(s, where):
    if not np.all(np.isfinite(s)) or np.any(s <= 0.0):
        bad = np.asarray(s)[~(np.isfinite(s) & (np.asarray(s) > 0.0))].ravel()[0]
        raise ValueError(f"hook S must be finite and positive ({where}); got {bad!r}")


def _load_hook_file(path, x_um, time_s):
    """Read a JSON S(t[, x]) table, refuse it unless it covers [0, time_s] and the grid, and return
    (s_of_t, file label, sha256)."""
    raw = Path(path).read_bytes()
    table = json.loads(raw)
    if not isinstance(table, dict) or not set(table) <= set(HOOK_FILE_KEYS) or "t_s" not in table \
            or "S" not in table:
        raise ValueError(f"hook file {path}: a JSON object with t_s and S (optional x_um, label) is required; "
                         f"accepted keys: {', '.join(HOOK_FILE_KEYS)}")
    t = np.asarray(table["t_s"], dtype=float)
    sv = np.asarray(table["S"], dtype=float)
    if t.ndim != 1 or t.size < 2 or not np.all(np.isfinite(t)) or not np.all(np.diff(t) > 0.0):
        raise ValueError(f"hook file {path}: t_s must be strictly increasing, at least two values")
    if t[0] > 0.0 or t[-1] < time_s:
        raise ValueError(f"hook file {path}: t_s covers {t[0]:g}..{t[-1]:g} s, not the anneal 0..{time_s:g} s "
                         f"(no extrapolation)")
    if "x_um" in table:
        xt = np.asarray(table["x_um"], dtype=float)
        if xt.ndim != 1 or xt.size < 2 or not np.all(np.diff(xt) > 0.0):
            raise ValueError(f"hook file {path}: x_um must be strictly increasing, at least two values")
        if sv.shape != (t.size, xt.size):
            raise ValueError(f"hook file {path}: S shape {sv.shape} must be (len t_s, len x_um)")
        if xt[0] > float(np.min(x_um)) or xt[-1] < float(np.max(x_um)):
            raise ValueError(f"hook file {path}: x_um covers {xt[0]:g}..{xt[-1]:g} um, not the grid "
                             f"(no extrapolation)")
        _check_s(sv, f"file {path}")
        rows = np.array([np.interp(x_um, xt, row) for row in sv])
    else:
        if sv.shape != t.shape:
            raise ValueError(f"hook file {path}: S shape {sv.shape} must match t_s {t.shape}")
        _check_s(sv, f"file {path}")
        rows = np.repeat(sv[:, None], np.size(x_um), axis=1)

    def s_of_t(tt):
        k = int(np.clip(np.searchsorted(t, tt, side="right") - 1, 0, t.size - 2))
        w = (tt - t[k]) / (t[k + 1] - t[k])
        return (1.0 - w) * rows[k] + w * rows[k + 1]

    return s_of_t, table.get("label"), hashlib.sha256(raw).hexdigest()


def _resolve_hook(hook, x_um, time_s):
    """Validate the hook mapping; return (s_of_t -> S on the grid, provenance dict, n_steps)."""
    if not isinstance(hook, dict):
        raise TypeError("supersaturation is a hook mapping {callable: f, label: text} or {from_file: path}; "
                        "a constant S from outside goes in supersaturation_override")
    unknown = set(hook) - set(HOOK_KEYS)
    if unknown:
        raise ValueError(f"unknown hook keys {sorted(unknown)}; accepted: {', '.join(HOOK_KEYS)}")
    fn, path = hook.get("callable"), hook.get("from_file")
    if (fn is None) == (not path) or (fn is not None and path):
        raise ValueError("no built-in S(t) exists (C-12): supply exactly one of callable or from_file")
    if fn is not None and not callable(fn):
        raise ValueError("no built-in S(t) exists (C-12): hook callable is not callable")
    n_steps = int(hook.get("n_steps", HOOK_N_STEPS_DEFAULT))
    if n_steps < 2:
        raise ValueError("hook n_steps must be at least 2 (giles4 start-up)")
    x = np.asarray(x_um, dtype=float)
    label = hook.get("label")
    if fn is not None:
        prov = {"kind": "callable"}

        def s_of_t(t):
            try:
                s = np.broadcast_to(np.asarray(fn(t, x), dtype=float), x.shape)
            except ValueError as exc:
                raise ValueError(f"hook S at t = {t:g} s has a shape that does not fit the grid {x.shape}") from exc
            _check_s(s, f"t = {t:g} s")
            return s
    else:
        s_of_t, file_label, sha = _load_hook_file(path, x, time_s)
        if label is not None and file_label is not None and label != file_label:
            raise ValueError(f"hook label {label!r} differs from the file's label {file_label!r}")
        label = label if label is not None else file_label
        prov = {"kind": "from_file", "path": str(path), "sha256": sha}
    if not isinstance(label, str) or not label.strip():
        raise ValueError("a hook needs a provenance label (caller-supplied text recorded in the sidecar)")
    prov["label"] = label
    return s_of_t, prov, n_steps


def _anneal_with_hook(x_um, c0_cm3, sp, temp_c, time_s, hook, concentration_dependent, ni_cm3,
                      vacancy_model):
    """Hook mode of anneal_with_ted: eq 7.52 with the caller's S(t, x) as a time-dependent D multiplier."""
    if not float(time_s) > 0.0:
        raise ValueError("hook mode needs a positive anneal time")
    s_of_t, prov, n_steps = _resolve_hook(hook, x_um, float(time_s))
    seen = {"s_min": np.inf, "s_max": -np.inf, "e_max": -np.inf}

    def multiplier(t):
        s = s_of_t(t)
        s_v = 1.0 if vacancy_model == "frozen" else 1.0 / s
        e = defect_enhanced_diffusivity(sp, 1.0, s, s_v)
        seen["s_min"] = min(seen["s_min"], float(np.min(s)))
        seen["s_max"] = max(seen["s_max"], float(np.max(s)))
        seen["e_max"] = max(seen["e_max"], float(np.max(e)))
        return e

    grid = Grid.vertex(x_um)
    info = {"S": None, "tau_s": None, "t_enhanced_s": None, "t_normal_s": None,
            "f_I": F_I_TABLE_7_4[sp], "vacancy_model": vacancy_model, "enhancement": None,
            "dt_enhanced_cm2": None, "dt_normal_cm2": None,
            "model": "caller-supplied S(t, x) hook", "supersaturation_source": "hook",
            "supersaturation_label": prov["label"], "ted_set": None}
    if concentration_dependent:
        ni = float(ni_cm3) if ni_cm3 is not None else ni_intrinsic(temp_c)
        d = concentration_dependent_d(sp, temp_c, ni, field=True)
        info["model"] += " with eqs 7.41 to 7.44 concentration coupling"
        info["ni_cm3"] = ni
    else:
        d = intrinsic_diffusivity(sp, temp_c)
    c, sinfo = diffuse_fvm(grid, np.asarray(c0_cm3, dtype=float), d, float(time_s), n_steps,
                           d_multiplier=multiplier)
    info.update({"S_min": seen["s_min"], "S_max": seen["s_max"], "enhancement_max": seen["e_max"],
                 "solver": f"solvers.diffuse_fvm, vertex grid, {sinfo['startup']}", "n_steps": sinfo["n_steps"],
                 "dt_s": sinfo["dt_s"], "provenance": {"supersaturation": prov}})
    return c, info


def supersaturation_profile(x_um, rp_cm, s_max):
    """
    Interstitial supersaturation against depth, from figure 8.39 and
    eq 8.45.

    Eq 8.45 writes the flux to the surface as d_I C_I_max / R_p, a
    gradient taken over the distance R_p. That fixes the shape of the
    interstitial profile the box model averages over: the surface is a
    sink held at equilibrium, the concentration climbs linearly across
    R_p, and past R_p it sits at the steady-state maximum. Figure 8.39
    draws exactly that, a ramp from the surface up to C_I_max at the
    range with the flux arrows either side.

    In supersaturation terms, with S = C_I / C_I_star,

        S(x) = 1 + (S_max - 1) min(x / R_p, 1)

    S is 1 at the surface, where the sink pins the interstitial
    population at equilibrium, and S_max from the range inward.

    Why it matters. The box model applies S_max everywhere, so it
    overstates diffusion in the region between the surface and the
    range, which is where a shallow junction lives. This is the same
    supersaturation and the same tau, redistributed the way the source
    draws it.
    """
    x_cm = np.asarray(x_um, dtype=float) * 1e-4
    ramp = np.clip(x_cm / float(rp_cm), 0.0, 1.0)
    return 1.0 + (float(s_max) - 1.0) * ramp


# Species -> nuclear stopping at 100 keV (keV/um, Gibbons sheets). Antimony has none carried.
_NSN_100KEV = {"boron": NSN_B_100KEV_GIBBONS, "phosphorus": NSN_P_100KEV_GIBBONS,
               "arsenic": NSN_AS_100KEV_GIBBONS}


class AmorphizingDoseWarning(UserWarning):
    """The dose reaches the eq 8.34 threshold, where the closed-form +1 transient (eq 8.47) does not apply."""


def _amorphization_check(sp, dose_cm2, depth_cm):
    """Return the room-temperature threshold used (cm^-2, None if none carried) and warn if the dose reaches it.

    Phosphorus and arsenic use eq 8.34 (100 keV nuclear stopping). Boron uses Hofker 1975 p.11's room-temperature
    bound, > 1e17 cm^-2: eq 8.34's 1.6e15 is the 77 K value for boron (no dynamic annealing), so warning from it
    at room temperature was wrong (referee audit Dec 12, finding 5)."""
    nsn = _NSN_100KEV.get(sp)
    if nsn is None:
        return None
    if sp == "boron":
        threshold, basis = BORON_AMORPHIZATION_RT_CM2, "Hofker 1975 p.11, room temperature"
    else:
        threshold, basis = amorphization_dose_cm2(nsn), "eq 8.34, 100 keV nuclear stopping"
    if depth_cm is None and float(dose_cm2) >= threshold:
        warnings.warn(f"{sp} dose {float(dose_cm2):.3g} cm^-2 reaches the amorphization dose {threshold:.2g} cm^-2 "
                      f"({basis}). The transient of eq 8.47 assumes a lower dose; treat "
                      f"the TED result as outside the model, or pass the regrowth depth as depth_cm.",
                      AmorphizingDoseWarning, stacklevel=3)
    return threshold


def _anneal_with_external(x_um, c0_cm3, sp, temp_c, time_s, rp_cm, dose_cm2, depth_cm, depth_dependent,
                          concentration_dependent, ni_cm3, vacancy_model, s_ext, t_ext):
    """anneal_with_ted with an external supersaturation s_ext acting from t = 0 for t_ext seconds, as its own
    phase beside the implant's eq 8.43 transient (S_ted for tau). Where they overlap the excesses add."""
    if not np.isfinite(s_ext) or s_ext <= 0.0:
        raise ValueError("supersaturation must be positive")
    d_a = intrinsic_diffusivity(sp, temp_c)
    s_ted = _eq_8_43_supersaturation(temp_c)
    tau = tau_enhanced_s(temp_c, rp_cm, dose_cm2, depth_cm)
    threshold = _amorphization_check(sp, dose_cm2, depth_cm)
    t_end = float(time_s)
    cuts = sorted({0.0, min(tau, t_end), min(t_ext, t_end), t_end})
    c = np.asarray(c0_cm3, dtype=float)
    s_ted_x = (supersaturation_profile(x_um, rp_cm if depth_cm is None else depth_cm, s_ted)
               if depth_dependent else s_ted)
    if concentration_dependent:
        ni = float(ni_cm3) if ni_cm3 is not None else ni_intrinsic(temp_c)
        d_of_c = concentration_dependent_d(sp, temp_c, ni, field=True)
        probe = np.linspace(0.0, float(np.max(c)), 513)
        d_cap = float(np.max(d_of_c(probe)))
    phases = []
    for a, b in zip(cuts[:-1], cuts[1:]):
        dt = b - a
        if dt <= 0.0:
            continue
        mid = 0.5 * (a + b)
        ted_on, ext_on = mid < tau, mid < t_ext
        s_x = 1.0 + (np.asarray(s_ted_x) - 1.0) * ted_on + (s_ext - 1.0) * ext_on
        s_v = 1.0 if vacancy_model == "frozen" else 1.0 / s_x
        mult = defect_enhanced_diffusivity(sp, 1.0, s_x, s_v)
        uniform = np.ndim(mult) == 0
        phases.append({"start_s": a, "end_s": b, "implant_transient": bool(ted_on), "external": bool(ext_on),
                       "S_max": float(np.max(s_x)), "enhancement_max": float(np.max(mult)),
                       "dt_cm2": float(np.max(mult)) * d_a * dt})
        if concentration_dependent:
            m = float(mult) if uniform else np.asarray(mult, dtype=float)
            c, _ = diffuse_variable(x_um, c, lambda cc, m=m: d_of_c(cc) * m, dt,
                                    d_max_hint_cm2s=d_cap * float(np.max(mult)))
        elif uniform:
            c, _ = diffuse(x_um, c, d_a * float(mult), dt)
        else:
            c, _ = diffuse_variable(x_um, c, None, dt, d_fixed_cm2s=d_a * np.asarray(mult, dtype=float))
    t_ext_eff = min(t_ext, t_end)
    e_ext = float(defect_enhanced_diffusivity(sp, 1.0, s_ext, 1.0 if vacancy_model == "frozen" else 1.0 / s_ext))
    parts = ["figure 8.39 depth profile" if depth_dependent else "figure 8.47 box",
             "external supersaturation phase (excesses added where it overlaps the transient)"]
    if concentration_dependent:
        parts.append("eqs 7.41 to 7.44 concentration coupling")
    info = {"S": s_ext, "S_implant": s_ted, "tau_s": tau, "t_enhanced_s": max(min(tau, t_end), t_ext_eff),
            "t_external_s": t_ext_eff, "t_normal_s": t_end - max(min(tau, t_end), t_ext_eff),
            "f_I": F_I_TABLE_7_4[sp], "vacancy_model": vacancy_model, "enhancement": e_ext,
            "dt_enhanced_cm2": sum(p["dt_cm2"] for p in phases if p["implant_transient"] or p["external"]),
            "dt_normal_cm2": d_a * (t_end - max(min(tau, t_end), t_ext_eff)),
            "phases": phases, "model": " with ".join(parts),
            "supersaturation_source": "supersaturation_override", "ted_set": DEFAULT_TED_SET,
            "amorphization_dose_cm2": threshold}
    if concentration_dependent:
        info["d_extrinsic_peak_cm2s"] = d_cap
        info["ni_cm3"] = ni
    return c, info


def _anneal_with_ramp(x_um, c0_cm3, sp, temp_c, time_s, rp_cm, dose_cm2, depth_cm, vacancy_model, ramp):
    """Box model on a heat-up, hold and cool-down history (ted_ramp). D depends on time only, so the profile is
    the constant-D anneal with the history's integral of D dt."""
    check_nonnegative("time_s", time_s)
    check_nonnegative("dose_cm2", dose_cm2)
    check_positive("rp_cm", rp_cm)
    threshold = _amorphization_check(sp, dose_cm2, depth_cm)
    b = ramp_budget(sp, temp_c, time_s, rp_cm, dose_cm2, ramp, depth_cm, vacancy_model)
    c = np.asarray(c0_cm3, dtype=float)
    t_tot = b["t_total_s"]
    if t_tot > 0.0 and b["dt_total_cm2"] > 0.0:
        c, _ = diffuse(x_um, c, b["dt_total_cm2"] / t_tot, t_tot)
    ph = b["phases"]
    t_enh = sum(p["t_enhanced_s"] for p in ph.values())
    dt_enh = sum(p["dt_excess_cm2"] for p in ph.values())
    info = {"S": b["S_hold"], "tau_s": b["tau_hold_s"], "t_enhanced_s": t_enh,
            "t_normal_s": t_tot - t_enh,
            "f_I": F_I_TABLE_7_4[sp], "vacancy_model": vacancy_model,
            "enhancement": b["enhancement_hold"],
            "dt_total_cm2": b["dt_total_cm2"],
            "dt_ted_excess_cm2": dt_enh,
            "dt_isothermal_cm2": b["dt_isothermal_cm2"],
            "model": "figure 8.47 box on a temperature history (heat-up, hold, cool-down)",
            "supersaturation_source": "icf closed form, eq 8.43, at the instantaneous temperature",
            "ted_set": DEFAULT_TED_SET, "amorphization_dose_cm2": threshold,
            "ramp_budget": b}
    return c, info


def anneal_with_ted(x_um, c0_cm3, species, temp_c, time_s, rp_cm,
                    dose_cm2, depth_cm=None, depth_dependent=False,
                    concentration_dependent=False, ni_cm3=None,
                    vacancy_model="frozen", supersaturation_override=None,
                    supersaturation=None, supersaturation_duration_s=None, ramp=None, clusters=None,
                    ted_set=None, charged_interstitials=None):
    """
    Anneal an implanted profile through the transient.

    Phase one applies the eq 8.43 supersaturation for the shorter of
    the anneal time and the eq 8.47 tau. Phase two runs whatever time
    is left at the normal intrinsic D_A. Both phases hold D_A at its
    intrinsic value; see the module docstring.

    With depth_dependent false, the default, the enhancement is uniform
    in depth. That is the figure 8.47 box model, and it is what the
    printed figure 8.35 checks are run against.

    With depth_dependent true, phase one instead uses the figure 8.39
    profile from supersaturation_profile, so the enhancement ramps from
    1 at the surface to S_max at the range. Same S_max, same tau,
    distributed as the source draws it.

    With concentration_dependent true, D_A stops being the intrinsic
    value and becomes the eq 7.43 or 7.44 form with the eq 7.41 field
    factor, evaluated at the local concentration, in both phases. The
    supersaturation multiplies it. Nothing printed says the two combine
    that way, so this is a stated assumption rather than a sourced
    equation, and it is off by default; the printed figure 8.35 checks
    run without it. ni comes from ni_intrinsic unless given, which
    carries the extrapolation described in PROVENANCE.md.

    supersaturation_override is a supersaturation supplied from outside,
    and supersaturation_duration_s is how long it acts, counted from the
    start of this anneal; the two go together and an override without a
    duration is refused. Eq 7.52 does not care where an interstitial excess
    comes from, so the same machinery anneals under a perturbation this
    project does not model, provided somebody else quantifies it. The
    Deal-Grove oxidation project reports the supersaturation a growing
    oxide injects; passing it here with the oxidizing step's length gives
    oxidation-enhanced diffusion. Set vacancy_model to "steady_state" when
    doing so, since an oxidation lasts long enough for the vacancies to
    respond and a transient does not.

    The external supersaturation is its own phase. The implant's eq 8.43
    transient still runs for its eq 8.47 tau, and where the two overlap
    their interstitial excesses add, S = 1 + (S_ted - 1) + (S_ext - 1).
    That superposition is a stated assumption (the excesses come from
    independent sources and recombination is not modelled), not a printed
    equation; when tau is far shorter than the oxidation, as for boron at
    1000 C, the overlap changes little. Before Dec 12 the override replaced
    the eq 8.43 value and so lasted only tau (0.75 s for boron 1e14 30 keV
    at 1000 C), which left oxidation-enhanced diffusion out (referee audit
    finding 1).

    The options compose, so an anneal can carry any combination, except ramp.

    ramp (opt-in, default None: isothermal, unchanged) adds a heat-up before and optionally a cool-down after the
    hold; time_s stays the time at temp_c, excluding the ramps. The box model then runs on the temperature history
    (ted_ramp module docstring; D-49): the {311} store drains at 1/tau(T(t)) and D follows T. In this version it
    works with the box model only and is refused with depth_dependent, concentration_dependent,
    supersaturation_override and the supersaturation hook. info adds "ramp_budget" with each phase's budget.

    supersaturation (I7) is the optional S(t, x) hook described in the
    module docstring: {"callable": f, "label": text} with f(t_s, x_um)
    returning S on the grid, or {"from_file": path}; an optional "n_steps"
    sets the FVM step count. Absent (None), the closed forms run unchanged.
    It cannot be combined with supersaturation_override or with
    depth_dependent (the hook carries its own depth dependence); the
    concentration coupling and the vacancy model apply as above. In hook
    mode tau and the two-phase budgets do not exist and are None; info
    carries S_min, S_max, enhancement_max and provenance instead.

    clusters (boron only, default None = off): a clusters.ClusterOptions, or True for its defaults, runs the
    opt-in boron-interstitial cluster model of clusters.py on the box model instead and returns its (profile, info).

    ted_set (opt-in, default None: the icf eqs 8.43 / 8.47, unchanged): "cowern1999" runs the same box with
    Cowern 1999's S = S0 exp(0.8 eV/kT) and tau = Q L / (D_I C_I* (S - 1)), D_I C_I* = A exp(-4.52 eV/kT), both
    prefactors fitted (ted.py, D-50). It works with depth_dependent and concentration_dependent and is refused
    with ramp, clusters, the hook and the override, which carry the icf set in this version.

    charged_interstitials (opt-in, default None: off, unchanged): True or a dict (weighting "profile" | "peak",
    active_cap_cm3, acceptor_level_ev, donor_level_ev) divides the box duration tau by the implant's own
    Fermi-level factor on total C_I* (ted_charge module docstring; D-51). Boron's p-type region gets more I+ and a
    shorter transient; phosphorus a slightly longer one. Box path only (icf or cowern1999 set, with or without
    depth_dependent or concentration_dependent); refused with ramp, clusters, the hook and the override. info adds
    "ci_charge_ratio".

    Returns (profile, info). info carries supersaturation, tau, time
    spent enhanced, and both diffusion budgets. With an override, "S" is
    the external value and info adds S_implant, t_external_s and a list
    of phases (start, end, S) with each phase's budget. The enhanced budget is
    quoted at S_max in either case, so it describes the deepest part of
    the layer when the profile is used.
    """
    sp = species.lower()
    if ted_set is not None:
        if not isinstance(ted_set, str) or ted_set not in BOX_TED_SETS:
            raise TedSetError(f"ted_set must be one of {BOX_TED_SETS} (a registered name), got {ted_set!r}")
        if ted_set != DEFAULT_TED_SET:
            clash = [n for n, v in (("ramp", ramp), ("clusters", clusters), ("supersaturation", supersaturation),
                                    ("supersaturation_override", supersaturation_override)) if v is not None]
            if clash:
                raise ValueError(f"ted_set {ted_set!r} runs on the box model only in this version; refused with "
                                 f"{clash}, which carry the icf set (D-50)")
    ci_opts = None
    if charged_interstitials is not None and charged_interstitials is not False:
        from .ted_charge import parse_options
        ci_opts = parse_options(charged_interstitials)
        clash = [n for n, v in (("ramp", ramp), ("clusters", clusters), ("supersaturation", supersaturation),
                                ("supersaturation_override", supersaturation_override)) if v is not None]
        if clash:
            raise ValueError(f"charged_interstitials runs on the box model only in this version; refused with "
                             f"{clash} (D-51)")
    if clusters is not None:
        # Opt-in boron-interstitial clusters (clusters.py; off by default, adoption open). Box model only.
        from .clusters import ClusterOptions, anneal_with_clusters
        if sp != "boron":
            raise ValueError("clusters apply to boron only (boron-interstitial clusters)")
        if (depth_dependent or concentration_dependent or supersaturation_override is not None
                or supersaturation is not None or vacancy_model != "frozen"):
            raise ValueError("clusters run on the plain box model; they cannot be combined with depth_dependent, "
                             "concentration_dependent, a supersaturation override or hook, or another vacancy model")
        opts = ClusterOptions() if clusters is True else clusters
        return anneal_with_clusters(x_um, c0_cm3, temp_c, time_s, rp_cm, dose_cm2, depth_cm=depth_cm, options=opts)
    if sp not in F_I_TABLE_7_4:
        raise ValueError(
            f"{species}: no Table 7.4 interstitial fraction, so eq 7.52 "
            f"cannot be evaluated. Available: {sorted(F_I_TABLE_7_4)}.")
    if vacancy_model not in VACANCY_MODELS:
        raise ValueError(f"vacancy_model must be one of {VACANCY_MODELS}")
    if ramp is not None:
        clash = [n for n, v in (("supersaturation", supersaturation),
                                ("supersaturation_override", supersaturation_override),
                                ("supersaturation_duration_s", supersaturation_duration_s)) if v is not None]
        clash += [n for n, v in (("depth_dependent", depth_dependent),
                                 ("concentration_dependent", concentration_dependent)) if v]
        if clash:
            raise ValueError(f"ramp works with the box model only in this version; refused with {clash} "
                             f"(the shape or coupling would need the history stepped on the grid, not built)")
        return _anneal_with_ramp(x_um, c0_cm3, sp, temp_c, time_s, rp_cm, dose_cm2, depth_cm,
                                 vacancy_model, ramp)
    if supersaturation is not None:
        if supersaturation_override is not None:
            raise ValueError("supersaturation hook and supersaturation_override given both; choose one")
        if depth_dependent:
            raise ValueError("depth_dependent applies to the closed forms; a hook supplies its own S(t, x) depth "
                             "dependence")
        return _anneal_with_hook(x_um, c0_cm3, sp, temp_c, time_s, supersaturation,
                                 concentration_dependent, ni_cm3, vacancy_model)

    check_nonnegative("time_s", time_s)
    check_nonnegative("dose_cm2", dose_cm2)
    check_positive("rp_cm", rp_cm)
    if supersaturation_override is not None:
        if supersaturation_duration_s is None:
            raise ValueError(
                "supersaturation_override needs supersaturation_duration_s, the time the external "
                "supersaturation acts (for an oxidation, the oxidizing step's length); without it the "
                "override would last only the implant's tau")
        check_nonnegative("supersaturation_duration_s", supersaturation_duration_s)
        if float(supersaturation_duration_s) > float(time_s) * (1 + 1e-12):
            raise ValueError(f"supersaturation_duration_s {supersaturation_duration_s} s is longer than the "
                             f"anneal, {time_s} s")
        return _anneal_with_external(x_um, c0_cm3, sp, temp_c, time_s, rp_cm, dose_cm2, depth_cm,
                                     depth_dependent, concentration_dependent, ni_cm3, vacancy_model,
                                     float(supersaturation_override), float(supersaturation_duration_s))
    elif supersaturation_duration_s is not None:
        raise ValueError("supersaturation_duration_s goes with supersaturation_override")
    d_a = intrinsic_diffusivity(sp, temp_c)
    # The supersaturation here comes from eq 8.43, the implant's own {311}
    # population. One measured or computed elsewhere (the Deal-Grove
    # project's oxidation value) runs as its own phase in
    # _anneal_with_external above. Nothing about oxidation is computed here.
    if ted_set == "cowern1999":
        s = cowern1999_supersaturation(temp_c)
        tau = cowern1999_tau_s(temp_c, rp_cm, dose_cm2, depth_cm)
        s_source = "cowern1999 set (D-50; prefactors fitted, energies Cowern 1999 p.4462)"
    else:
        s = _eq_8_43_supersaturation(temp_c)
        tau = tau_enhanced_s(temp_c, rp_cm, dose_cm2, depth_cm)
        s_source = "icf closed form, eq 8.43"
    if s <= 0.0:
        raise ValueError("supersaturation must be positive")
    ci_g = None
    if ci_opts is not None:
        # D-51: the store drains at D_I C_I*(n) (S - 1) / L, so tau divides by C_I*(n) / C_I*(n_i).
        from .ted_charge import ci_ratio
        ci_g = ci_ratio(temp_c, x_um, c0_cm3, sp, **ci_opts)
        tau = tau / ci_g
        s_source += f"; charged interstitials (D-51), tau divided by {ci_g:.4g}"
    threshold = _amorphization_check(sp, dose_cm2, depth_cm)
    t_enh = min(time_s, tau)
    t_norm = time_s - t_enh

    # Eq 7.52. The enhanced diffusivity is the whole of what the transient
    # does to this dopant, and for f_I = 1 it reduces to D_A times S, which
    # is the box model as it stood before eq 7.52 was carried.
    s_v = 1.0 if vacancy_model == "frozen" else 1.0 / s
    d_enh = defect_enhanced_diffusivity(sp, d_a, s, s_v)
    enh = d_enh / d_a

    parts = ["figure 8.39 depth profile" if depth_dependent
             else "figure 8.47 box"]
    if concentration_dependent:
        parts.append("eqs 7.41 to 7.44 concentration coupling")

    c = np.asarray(c0_cm3, dtype=float)
    info = {"S": s, "tau_s": tau, "t_enhanced_s": t_enh,
            "t_normal_s": t_norm,
            "f_I": F_I_TABLE_7_4[sp],
            "vacancy_model": vacancy_model,
            "enhancement": enh,
            "dt_enhanced_cm2": d_enh * t_enh,
            "dt_normal_cm2": d_a * t_norm,
            "model": " with ".join(parts),
            "supersaturation_source": s_source,
            "ted_set": ted_set or DEFAULT_TED_SET,
            "amorphization_dose_cm2": threshold}
    if ci_g is not None:
        info["ci_charge_ratio"] = ci_g

    # Depth shape of the enhancement, 1 everywhere for the box. The figure
    # 8.39 ramp applies to the interstitial population, so it scales the
    # interstitial term of eq 7.52 and leaves the vacancy term alone.
    if depth_dependent:
        s_x = supersaturation_profile(
            x_um, rp_cm if depth_cm is None else depth_cm, s)
        shape = defect_enhanced_diffusivity(sp, 1.0, s_x, s_v) / enh
    else:
        shape = 1.0

    if concentration_dependent:
        ni = float(ni_cm3) if ni_cm3 is not None \
            else ni_intrinsic(temp_c)
        d_of_c = concentration_dependent_d(sp, temp_c, ni, field=True)
        # Bound for eq 7.38, taken over the concentrations in play and
        # over the depth shape, which never exceeds 1.
        probe = np.linspace(0.0, float(np.max(c)), 513)
        d_cap = float(np.max(d_of_c(probe)))
        info["d_extrinsic_peak_cm2s"] = d_cap
        info["ni_cm3"] = ni
        if t_enh > 0.0:
            c, _ = diffuse_variable(
                x_um, c, lambda cc: d_of_c(cc) * enh * shape, t_enh,
                d_max_hint_cm2s=d_cap * enh)
        if t_norm > 0.0:
            c, _ = diffuse_variable(x_um, c, d_of_c, t_norm,
                                    d_max_hint_cm2s=d_cap)
        return c, info

    if t_enh > 0.0:
        if depth_dependent:
            c, _ = diffuse_variable(
                x_um, c, None, t_enh,
                d_fixed_cm2s=d_enh * np.asarray(shape, dtype=float))
        else:
            c, _ = diffuse(x_um, c, d_enh, t_enh)
    if t_norm > 0.0:
        c, _ = diffuse(x_um, c, d_a, t_norm)
    return c, info


# Self-tests. Target: the Figure 8.35 phenomenon with the stand-in
# conditions stated in the module docstring, plus the two quantitative
# statements the section text makes about that figure.
def _selftest(check=lambda label: None):
    """Legacy numbered self-test; check(label) is called as each numbered check starts."""
    print(constants.banner())  # I2: every run names its constants mode
    from .diffusivity import set_banner
    print(set_banner())  # I3: and its diffusivity set
    import numpy as np

    from .range_tables import build_implant_profile, range_statistics

    # Stand-in implant for the Figure 8.35 recreation: boron 10 keV,
    # 5e13 cm^-2. The book does not print the implant conditions of the
    # experiment it plots, so these are stated rather than sourced. Peak lands
    # near 8e18, inside the figure's axis window.
    x = np.linspace(0.0, 0.4, 801)
    c0, binfo = build_implant_profile(x, "boron", 10.0, 5e13)
    rp_um, _ = range_statistics("boron", 10.0)
    rp_cm = rp_um * 1e-4

    c_hot, ih = anneal_with_ted(x, c0, "boron", 1000.0, 10.0, rp_cm, 5e13)
    c_cold, ic = anneal_with_ted(x, c0, "boron", 800.0, 120.0, rp_cm, 5e13)

    check("1")
    # Test 1: dose survives both two-phase anneals.
    q0 = np.trapezoid(c0, x)
    for c in (c_hot, c_cold):
        assert abs(np.trapezoid(c, x) - q0) / q0 < 1e-10
    print("(1) dose conserved through both anneals")

    check("2")
    # Test 2: the transient finishes inside the 1000 C anneal, and at
    # 800 C it takes up most of the clock.
    print(f"(2) tau(1000 C) = {ih['tau_s']:.2f} s inside 10 s; "
          f"tau(800 C) = {ic['tau_s']:.0f} s inside 120 s")
    assert ih["tau_s"] < 10.0
    assert ic["tau_s"] < 120.0

    check("3")
    # Test 3: first claim in the text. On normal D alone, the 1000 C
    # anneal carries far more Dt than the 800 C one.
    dtn_hot = intrinsic_diffusivity("boron", 1000.0) * 10.0
    dtn_cold = intrinsic_diffusivity("boron", 800.0) * 120.0
    print(f"(3) normal Dt: 1000 C {dtn_hot:.2e} vs 800 C {dtn_cold:.2e} "
          f"({dtn_hot / dtn_cold:.0f} times larger)")
    assert dtn_hot > 10.0 * dtn_cold

    check("4")
    # Test 4: what figure 8.35 actually shows. Once TED is counted the
    # 800 C profile moves further. Checked two ways, total budget and
    # the 1e17 crossing depth.
    tot_hot = ih["dt_enhanced_cm2"] + ih["dt_normal_cm2"]
    tot_cold = ic["dt_enhanced_cm2"] + ic["dt_normal_cm2"]
    xh = x[np.where(c_hot >= 1e17)[0].max()]
    xc = x[np.where(c_cold >= 1e17)[0].max()]
    print(f"(4) total Dt: 1000 C {tot_hot:.2e} vs 800 C {tot_cold:.2e}; "
          f"1e17 crossing {xh * 1e3:.0f} nm hot vs {xc * 1e3:.0f} nm cold")
    assert tot_cold > 3.0 * tot_hot
    assert xc > xh + 0.03

    check("5")
    # Test 5: the figure 8.39 depth profile. Same S_max and same tau,
    # redistributed as eq 8.45 implies, so it must conserve dose, agree
    # with the box in the bulk, and move the profile less near the
    # surface where the sink pins the interstitials at equilibrium.
    s_prof = supersaturation_profile(x, rp_cm, ih["S"])
    assert abs(s_prof[0] - 1.0) < 1e-12
    assert abs(s_prof[-1] - ih["S"]) / ih["S"] < 1e-12
    assert np.all(np.diff(s_prof) >= 0.0)
    rp_nm = rp_um * 1e3
    print(f"(5) figure 8.39 profile: S runs 1 at the surface to "
          f"{ih['S']:,.0f} beyond R_p = {rp_nm:.0f} nm, reaching S_max "
          f"at the range")

    check("6")
    c_dep, idep = anneal_with_ted(x, c0, "boron", 1000.0, 10.0, rp_cm,
                                  5e13, depth_dependent=True)
    q_dep = np.trapezoid(c_dep, x)
    assert abs(q_dep - q0) / q0 < 1e-10
    assert idep["model"].startswith("figure 8.39")
    # Less motion than the box, since S is below S_max everywhere
    # shallower than the range.
    x17_box = x[np.where(c_hot >= 1e17)[0].max()]
    x17_dep = x[np.where(c_dep >= 1e17)[0].max()]
    surf_box, surf_dep = float(c_hot[0]), float(c_dep[0])
    print(f"(6) depth-dependent against box at 1000 C: 1e17 crossing "
          f"{x17_dep * 1e3:.0f} nm against {x17_box * 1e3:.0f} nm, "
          f"surface concentration {surf_dep:.2e} against "
          f"{surf_box:.2e}; dose conserved to "
          f"{abs(q_dep - q0) / q0:.1e}")
    assert x17_dep <= x17_box
    assert surf_dep < surf_box

    # The two must converge when the range is small against the grid,
    # since the ramp then occupies almost none of the profile. R_p sets
    # tau as well as the ramp, through eqs 8.45 and 8.46 alike, so both
    # runs take the same R_p and only the depth treatment differs.
    tiny_rp = 1e-7                      # cm, 1 nm
    c_box_s, _ = anneal_with_ted(x, c0, "boron", 1000.0, 10.0,
                                 tiny_rp, 5e13)
    c_dep_s, _ = anneal_with_ted(x, c0, "boron", 1000.0, 10.0,
                                 tiny_rp, 5e13, depth_dependent=True)
    worst = (float(np.max(np.abs(c_dep_s - c_box_s)))
           / float(c_box_s.max()))
    print(f"    With R_p driven to 1 nm the ramp vanishes and the two "
          f"models agree to {worst:.1e} of peak")
    assert worst < 0.01

    check("7")
    # Test 7: the concentration coupling. Well below ni it must reduce
    # to the intrinsic run, since every carrier ratio is then 1 and the
    # field factor is 1, which is the regression that says the coupling
    # adds nothing where it should not.
    tiny = c0 * (1e-6)
    c_lo_i, _ = anneal_with_ted(x, tiny, "boron", 1000.0, 10.0,
                                rp_cm, 5e13)
    c_lo_c, i_lo = anneal_with_ted(x, tiny, "boron", 1000.0, 10.0,
                                   rp_cm, 5e13,
                                   concentration_dependent=True)
    gap_lo = float(np.max(np.abs(c_lo_c - c_lo_i))) / float(c_lo_i.max())
    print(f"(7) far below ni = {i_lo['ni_cm3']:.2e}: the coupled run "
          f"matches the intrinsic one to {gap_lo:.1e} of peak")
    assert gap_lo < 2e-3

    check("8")
    # Test 8: at a dose high enough to pass ni it must diffuse faster,
    # and still conserve dose. Eq 7.44 and the eq 7.41 field factor
    # both engage once the peak clears ni.
    #
    # Run on a coarser grid for one second rather than ten. The two
    # enhancements multiply here, so D reaches a few times 10^4 of
    # intrinsic, and an explicit scheme under eq 7.38 needs a step to
    # match. That cost is the honest price of the coupling, and it is
    # the practical argument for an implicit solver if this path is
    # ever used in anger.
    xh = np.linspace(0.0, 0.4, 401)
    dose_hi = 1e15
    c_hi, _ = build_implant_profile(xh, "boron", 10.0, dose_hi)
    q_hi = np.trapezoid(c_hi, xh)
    c_hi_i, _ = anneal_with_ted(xh, c_hi, "boron", 1000.0, 1.0,
                                rp_cm, dose_hi)
    c_hi_c, i_hi = anneal_with_ted(xh, c_hi, "boron", 1000.0, 1.0,
                                   rp_cm, dose_hi,
                                   concentration_dependent=True)
    for cc in (c_hi_i, c_hi_c):
        assert abs(np.trapezoid(cc, xh) - q_hi) / q_hi < 1e-9
    x17_i = xh[np.where(c_hi_i >= 1e17)[0].max()]
    x17_c = xh[np.where(c_hi_c >= 1e17)[0].max()]
    ratio = i_hi["d_extrinsic_peak_cm2s"] / intrinsic_diffusivity(
        "boron", 1000.0)
    print(f"(8) at {dose_hi:.0e} cm^-2 the peak reaches "
          f"{c_hi.max():.1e}, past ni, so eq 7.44 and the eq 7.41 "
          f"field raise D up to {ratio:.0f} times intrinsic: 1e17 "
          f"crossing {x17_c * 1e3:.0f} nm coupled against "
          f"{x17_i * 1e3:.0f} nm intrinsic, dose conserved")
    assert ratio > 2.0
    assert x17_c > x17_i

    check("9")
    # Test 9: the two options compose, and switching either on leaves
    # the printed figure 8.35 inversion intact.
    c_both, i_both = anneal_with_ted(
        x, c0, "boron", 800.0, 120.0, rp_cm, 5e13,
        depth_dependent=True, concentration_dependent=True)
    assert abs(np.trapezoid(c_both, x) - q0) / q0 < 1e-9
    assert "8.39" in i_both["model"] and "7.41" in i_both["model"]
    c_hot_c, _ = anneal_with_ted(x, c0, "boron", 1000.0, 10.0, rp_cm,
                                 5e13, concentration_dependent=True)
    c_cold_c, _ = anneal_with_ted(x, c0, "boron", 800.0, 120.0, rp_cm,
                                  5e13, concentration_dependent=True)
    xh = x[np.where(c_hot_c >= 1e17)[0].max()]
    xc = x[np.where(c_cold_c >= 1e17)[0].max()]
    print(f"(9) both options together conserve dose and name "
          f"themselves: {i_both['model']}. With the coupling on, the "
          f"figure 8.35 inversion still holds: 1e17 at {xc * 1e3:.0f} "
          f"nm for the colder anneal against {xh * 1e3:.0f} nm for the "
          f"hotter")
    assert xc > xh

    check("10")
    # Test 10: eq 7.52 across Table 7.4. Boron has f_V = 0, so its
    # enhancement must be exactly the supersaturation and nothing about the
    # earlier boron-only behaviour can have changed. The others take their
    # share of it.
    S0 = supersaturation(1000.0)
    _, i_b = anneal_with_ted(x, c0, "boron", 1000.0, 10.0, rp_cm, 5e13)
    assert abs(i_b["enhancement"] - S0) / S0 < 1e-12
    rows = []
    for sp in ("boron", "phosphorus", "arsenic", "antimony"):
        _, i_sp = anneal_with_ted(x, c0, sp, 1000.0, 10.0, rp_cm, 5e13)
        rows.append((sp, i_sp["f_I"], i_sp["enhancement"]))
    print(f"(10) eq 7.52 at S = {S0:,.0f}: " + ", ".join(
        f"{sp} (f_I {fi:g}) {e:,.0f}x" for sp, fi, e in rows))
    assert rows[0][2] > rows[2][2] > rows[3][2]
    # Every species is enhanced, antimony included. That is not the
    # oxidation result, where antimony is retarded, and the reason is the
    # size of S: eq 7.52 turns negative for antimony only while S stays
    # under about 49, and TED runs an order of magnitude above that.
    assert all(e > 1.0 for _, _, e in rows)

    check("11")
    # Test 11: the two vacancy models, and how little the choice matters.
    # Eq 7.60 is the long-time limit and the transient never reaches it,
    # which is why "frozen" is the default, but the spread between them is
    # the honest measure of what the unsourced choice costs.
    spread = {}
    for sp in ("boron", "arsenic", "antimony"):
        a = anneal_with_ted(x, c0, sp, 1000.0, 10.0, rp_cm, 5e13,
                            vacancy_model="frozen")[1]["enhancement"]
        b = anneal_with_ted(x, c0, sp, 1000.0, 10.0, rp_cm, 5e13,
                            vacancy_model="steady_state")[1]["enhancement"]
        spread[sp] = abs(a - b) / a
    # The comparison has to use the vacancy response time under the
    # supersaturation, tau_V/S, not the equilibrium tau_V. Linearising AM82
    # eq 14 gives a relaxation rate of S/tau_V, so a large interstitial
    # excess speeds the vacancies up by the same factor it perturbs them.
    tau_v_1000 = 9.0e3       # s, Antoniadis and Moskowitz 1982, Table III
    tau_v_eff = tau_v_1000 / ih["S"]
    ratio = ih["tau_s"] / tau_v_eff
    print(f"(11) tau = {ih['tau_s']:.2f} s against a vacancy response time "
          f"of tau_V/S = {tau_v_eff:.0f} s, a ratio of {ratio:.3f}, so the "
          f"vacancies stay near equilibrium. Using the raw tau_V of "
          f"{tau_v_1000:.0f} s would overstate that margin by the "
          f"supersaturation itself. Choosing the other limit instead moves "
          f"the enhancement by " + ", ".join(
              f"{v:.1%} for {s}" for s, v in spread.items()))
    assert ratio < 0.1
    assert spread["boron"] == 0.0
    assert spread["antimony"] < 0.15

    check("12")
    # Test 12: a non-boron anneal end to end. Arsenic must conserve dose and
    # move less than boron under the same transient, since it takes 0.4 of
    # the supersaturation rather than all of it.
    x_as = np.linspace(0.0, 0.4, 801)
    c_as0, _ = build_implant_profile(x_as, "arsenic", 30.0, 5e13)
    rp_as, _ = range_statistics("arsenic", 30.0)
    q_as = np.trapezoid(c_as0, x_as)
    c_as, i_as = anneal_with_ted(x_as, c_as0, "arsenic", 1000.0, 10.0,
                                 rp_as * 1e-4, 5e13)
    assert abs(np.trapezoid(c_as, x_as) - q_as) / q_as < 1e-10
    print(f"(12) arsenic, 30 keV at 5e13, 10 s at 1000 C: enhancement "
          f"{i_as['enhancement']:,.0f}x against boron's {S0:,.0f}x, dose "
          f"conserved. Table 7.4 f_I of "
          f"{F_I_TABLE_7_4['arsenic']:g} is the whole difference")

    check("13")
    # Test 13: species outside Table 7.4 are refused rather than guessed.
    try:
        anneal_with_ted(x, c0, "indium", 1000.0, 10.0, rp_cm, 5e13)
        raise AssertionError("expected ValueError for a species with no f_I")
    except ValueError:
        pass
    print("(13) a dopant with no Table 7.4 entry is refused rather than assumed")

    check("14")
    # Test 14: the retardation window, and what it says about which process
    # helps which dopant. Eq 7.52 with eq 7.60 is a quadratic in S, so a
    # vacancy diffuser is slowed between its roots and sped up outside them.
    print("(14) supersaturation windows over which each species is slowed:")
    for sp in ("boron", "phosphorus", "arsenic", "antimony"):
        w = retardation_window(sp)
        if w is None:
            print(f"     {sp:<11} none, f_I = 1 so it is only ever enhanced")
        else:
            print(f"     {sp:<11} {w[0]:.2f} < S < {w[1]:.2f}")
    assert retardation_window("boron") is None
    w_sb = retardation_window("antimony")
    assert abs(w_sb[1] - 49.0) < 0.5

    check("15")
    # Test 15: a perturbation from outside, which is the only way anything
    # oxidation-driven enters this project. The supersaturation is quoted
    # from the Deal-Grove project rather than recomputed, and nothing here models
    # oxide growth.
    #
    # The point of the comparison: antimony sits inside its window under an
    # oxidation and far outside it during a transient, so one equation slows
    # it in the first case and speeds it up in the second.
    s_ox = OED_S_QUOTED  # dry, 1000 C, 60 min, from that project's oed.py
    s_ted = supersaturation(1000.0)
    e_ox = defect_enhanced_diffusivity("antimony", 1.0, s_ox, 1.0 / s_ox)
    e_ted = defect_enhanced_diffusivity("antimony", 1.0, s_ted, 1.0)
    print(f"(15) antimony at 1000 C: a quoted oxidation S of {s_ox:.2f} "
          f"gives {e_ox:.2f}x, slowed; the eq 8.43 transient S of "
          f"{s_ted:,.0f} gives {e_ted:.1f}x, enhanced. Its window closes at "
          f"S = {w_sb[1]:.0f}, between the two")
    assert e_ox < 1.0 < e_ted
    assert s_ox < w_sb[1] < s_ted

    c_ox, i_ox = anneal_with_ted(x, c0, "boron", 1000.0, 10.0, rp_cm, 5e13,
                                 supersaturation_override=s_ox, supersaturation_duration_s=10.0,
                                 vacancy_model="steady_state")
    assert abs(np.trapezoid(c_ox, x) - q0) / q0 < 1e-10
    assert abs(i_ox["S"] - s_ox) < 1e-12
    print(f"     the same driver anneals under it: boron takes "
          f"{i_ox['enhancement']:.2f}x, dose conserved. Eq 7.52 does not "
          f"care where the excess came from")

    print("self-test OK: the box model reproduces both Figure 8.35 "
          "statements, inversion included, the figure 8.39 depth "
          "profile conserves dose while holding the surface at "
          "equilibrium, and the concentration coupling reduces to the "
          "intrinsic run below ni")


if __name__ == "__main__":
    _selftest()
