"""
ted_ramp.py

Heat-up and cool-down ramps for the box TED anneal (opt-in, off by default).

anneal_with_ted anneals isothermally: the wafer is at temp_c from t = 0. A real anneal starts with the wafer
heating up and ends with it cooling down, and the transient does not wait for the hold temperature. This module
runs the same figure 8.47 box model on a temperature history T(t):

    heat-up  ->  hold at temp_c for time_s  ->  cool-down

time_s keeps its meaning: the time at the stated temperature, excluding the ramps. That is how Hofker 1975 states
his anneal times ("effective annealing time at the stated temperature (to within 4 C); it does not include the
heating-up and cooling-down periods", hofker1975 p78).

The physics is the module docstring of ted_anneal applied at each instant. The {311} store drains linearly at the
eq 8.45 escape flux d_I C_I_max / R_p, so the fraction left, f, obeys

    df/dt = -1 / tau(T(t))                                  (eq 8.47 tau evaluated at the instantaneous T)

and the dopant diffuses at the eq 7.52 enhanced value D_A(T) [f_I S(T) + f_V s_v(T)] while f > 0, and at the
intrinsic D_A(T) once the store is empty. Reading eq 8.47 at the instantaneous temperature assumes the
supersaturation follows temperature at once (S is the steady-state eq 8.43 value at T); that is the same
quasi-steady assumption the isothermal box makes, now applied along the ramp. It is a stated assumption, not a
printed equation.

Because D depends on time only (no depth or concentration dependence on this path), the profile after the whole
history is the profile after one constant-D anneal with the same integral of D dt. The history is integrated on
its own fine grid and the total budget handed to the existing explicit solver.

ramp is a dict. Heat-up, exactly one of:
    "up_c_per_s"           linear heat-up rate, C/s (> 0)
    "up_time_constant_s"   exponential approach T = T_h - (T_h - T_start) exp(-t / tau_th), the shape of a body
                           heated by a hot wall; the heat-up ends when T is within "within_c" of the hold.
Cool-down, at most one of (none = quenched, cool-down not counted):
    "down_c_per_s", "down_time_constant_s"
Optional:
    "start_c"   temperature the heat-up starts from (default 25 C, a slice pushed in at room temperature). Below
                about 500 C nothing in this model moves (checked in tests), so the default only matters for timing.
    "end_c"     temperature the cool-down heads for (default start_c). An exponential cool-down is followed until
                T is within within_c of end_c, a linear one until it reaches end_c.
    "within_c"  for exponential ramps, how close to the hold counts as "at temperature" (default 4 C, Hofker's
                stated tolerance, hofker1975 p78). The part of the approach inside this band is counted in the hold.

Ramp rates and time constants are inputs, not constants of this project: no printed source held here gives the
heat-up of the anneals the code is checked against. See DECISIONS D-49.
"""
from __future__ import annotations

import math

import numpy as np

from .diffusivity import intrinsic_diffusivity
from .refusals import check_positive, check_temperature
from .ted import (
    F_I_TABLE_7_4,
    defect_enhanced_diffusivity,
    supersaturation,
    tau_enhanced_s,
)

RAMP_KEYS = ("up_c_per_s", "up_time_constant_s", "down_c_per_s", "down_time_constant_s",
             "start_c", "end_c", "within_c")
START_C_DEFAULT = 25.0      # room temperature push; see module docstring
WITHIN_C_DEFAULT = 4.0      # hofker1975 p78: "to within 4 C"
DT_STEP_C = 0.25            # numerical: largest temperature change per integration step
MAX_STEP_FRACTION = 0.02    # numerical: largest step as a fraction of the ramp's time constant (exponential)


def _validate(ramp, temp_c):
    if not isinstance(ramp, dict):
        raise TypeError("ramp must be a dict; see ted_ramp module docstring")
    unknown = set(ramp) - set(RAMP_KEYS)
    if unknown:
        raise ValueError(f"ramp: unknown keys {sorted(unknown)}; accepted {list(RAMP_KEYS)}")
    up = [k for k in ("up_c_per_s", "up_time_constant_s") if k in ramp]
    if len(up) != 1:
        raise ValueError("ramp needs exactly one of up_c_per_s or up_time_constant_s")
    down = [k for k in ("down_c_per_s", "down_time_constant_s") if k in ramp]
    if len(down) > 1:
        raise ValueError("ramp takes at most one of down_c_per_s or down_time_constant_s")
    for k in ("up_c_per_s", "up_time_constant_s", "down_c_per_s", "down_time_constant_s", "within_c"):
        if k in ramp:
            check_positive(f"ramp[{k!r}]", ramp[k])
    t_hold = check_temperature(temp_c)
    t_start = check_temperature(ramp.get("start_c", START_C_DEFAULT))
    t_end = check_temperature(ramp.get("end_c", t_start))
    within = float(ramp.get("within_c", WITHIN_C_DEFAULT))
    if t_start >= t_hold:
        raise ValueError(f"ramp start_c {t_start} C must be below the hold temperature {t_hold} C")
    if t_end >= t_hold:
        raise ValueError(f"ramp end_c {t_end} C must be below the hold temperature {t_hold} C")
    if "up_time_constant_s" in ramp and within >= t_hold - t_start:
        raise ValueError(f"ramp within_c {within} C is not smaller than the heat-up span {t_hold - t_start} C")
    if "down_time_constant_s" in ramp and within >= t_hold - t_end:
        raise ValueError(f"ramp within_c {within} C is not smaller than the cool-down span {t_hold - t_end} C")
    return t_hold, t_start, t_end, within


def ramp_segment(kind, t_from, t_to, value, within):
    """
    Time grid (edges, s) and step mid-point temperatures (C) for one ramp from t_from to t_to.

    kind "rate": linear at |value| C/s. kind "tau": exponential approach to t_to with time constant value, stopped
    within `within` of t_to. Steps are fine enough that T changes by at most DT_STEP_C per step (and, for the
    exponential, by at most MAX_STEP_FRACTION of the time constant).
    """
    span = t_to - t_from
    if kind == "rate":
        duration = abs(span) / value
        n = max(1, int(math.ceil(abs(span) / DT_STEP_C)))
        edges = np.linspace(0.0, duration, n + 1)
        mids = 0.5 * (edges[1:] + edges[:-1])
        temps = t_from + math.copysign(value, span) * mids
        return edges, temps
    # exponential: T(t) = t_to - span exp(-t/tau); stop when |T - t_to| = within
    duration = value * math.log(abs(span) / within)
    # step in u = exp(-t/tau) gives equal temperature steps; cap the time step too
    n_t = int(math.ceil((abs(span) - within) / DT_STEP_C))
    n_tau = int(math.ceil(duration / (MAX_STEP_FRACTION * value)))
    u = np.linspace(1.0, within / abs(span), n_t + 1)
    edges_t = -value * np.log(u)
    edges = np.union1d(edges_t, np.linspace(0.0, duration, n_tau + 1))
    mids = 0.5 * (edges[1:] + edges[:-1])
    temps = t_to - span * np.exp(-mids / value)
    return edges, temps


def _enh(sp, temp_c, vacancy_model):
    s = supersaturation(temp_c)
    s_v = 1.0 if vacancy_model == "frozen" else 1.0 / s
    return defect_enhanced_diffusivity(sp, 1.0, s, s_v), s


def _march(sp, edges, temps, store, rp_cm, dose_cm2, depth_cm, vacancy_model):
    """Drain the store along one ramp. Returns (store_left, store_spent, dt_total, dt_excess, t_enhanced)."""
    dts = np.diff(edges)
    spent = dt_tot = dt_exc = t_enh = 0.0
    for temp, dt in zip(temps, dts):
        temp = float(temp)
        d_a = intrinsic_diffusivity(sp, temp)
        if store > 0.0:
            enh, _ = _enh(sp, temp, vacancy_model)
            tau = tau_enhanced_s(temp, rp_cm, dose_cm2, depth_cm)
            if tau <= 0.0:                        # zero dose: no store to spend
                store = 0.0
                dt_tot += d_a * dt
                continue
            alive = min(dt, store * tau)          # part of the step with clusters left
            dt_tot += d_a * (enh * alive + (dt - alive))
            dt_exc += d_a * (enh - 1.0) * alive
            t_enh += alive
            used = alive / tau
            store -= used
            spent += used
            if store < 1e-15:
                store = 0.0
        else:
            dt_tot += d_a * dt
    return store, spent, dt_tot, dt_exc, t_enh


def ramp_budget(species, temp_c, time_s, rp_cm, dose_cm2, ramp, depth_cm=None, vacancy_model="frozen"):
    """
    Diffusion budget of a heat-up, hold and cool-down history in the box model.

    Returns a dict: total budget dt_total_cm2; per phase ("up", "hold", "down") the budget, its TED excess over the
    intrinsic value, the store fraction spent and the duration; the hold-only isothermal budget for comparison.
    """
    sp = species.lower()
    if sp not in F_I_TABLE_7_4:
        raise ValueError(f"{species}: no Table 7.4 interstitial fraction")
    t_hold, t_start, t_end, within = _validate(ramp, temp_c)
    time_s = float(time_s)
    phases = {}
    store = 1.0

    if "up_c_per_s" in ramp:
        e, T = ramp_segment("rate", t_start, t_hold, float(ramp["up_c_per_s"]), within)
    else:
        e, T = ramp_segment("tau", t_start, t_hold, float(ramp["up_time_constant_s"]), within)
    store, spent, dtt, dte, te = _march(sp, e, T, store, rp_cm, dose_cm2, depth_cm, vacancy_model)
    phases["up"] = {"duration_s": float(e[-1]), "store_spent": spent, "dt_cm2": dtt, "dt_excess_cm2": dte,
                    "t_enhanced_s": te}

    d_a = intrinsic_diffusivity(sp, t_hold)
    enh, s_hold = _enh(sp, t_hold, vacancy_model)
    tau_hold = tau_enhanced_s(t_hold, rp_cm, dose_cm2, depth_cm)
    alive = min(time_s, store * tau_hold)
    used = alive / tau_hold if tau_hold > 0 else 0.0
    phases["hold"] = {"duration_s": time_s, "store_spent": used,
                      "dt_cm2": d_a * (enh * alive + (time_s - alive)),
                      "dt_excess_cm2": d_a * (enh - 1.0) * alive, "t_enhanced_s": alive}
    store = max(0.0, store - used)

    if "down_c_per_s" in ramp or "down_time_constant_s" in ramp:
        if "down_c_per_s" in ramp:
            e, T = ramp_segment("rate", t_hold, t_end, float(ramp["down_c_per_s"]), within)
        else:
            e, T = ramp_segment("tau", t_hold, t_end, float(ramp["down_time_constant_s"]), within)
        store, spent, dtt, dte, te = _march(sp, e, T, store, rp_cm, dose_cm2, depth_cm, vacancy_model)
        phases["down"] = {"duration_s": float(e[-1]), "store_spent": spent, "dt_cm2": dtt, "dt_excess_cm2": dte,
                          "t_enhanced_s": te}

    iso_alive = min(time_s, tau_hold)
    iso = d_a * (enh * iso_alive + (time_s - iso_alive))
    total = sum(p["dt_cm2"] for p in phases.values())
    return {"dt_total_cm2": total,
            "dt_excess_cm2": sum(p["dt_excess_cm2"] for p in phases.values()),
            "dt_isothermal_cm2": iso,
            "t_total_s": sum(p["duration_s"] for p in phases.values()),
            "store_left": store,
            "S_hold": s_hold, "tau_hold_s": tau_hold, "enhancement_hold": enh,
            "phases": phases,
            "ramp": {k: float(v) for k, v in ramp.items()},
            "start_c": t_start, "end_c": t_end, "within_c": within}
