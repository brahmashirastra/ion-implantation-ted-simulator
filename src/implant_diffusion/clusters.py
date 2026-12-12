"""
clusters.py

Boron-interstitial clusters (BICs) on top of the box TED model. OFF BY DEFAULT: nothing else in the package calls this
module unless `anneal_with_ted(..., clusters=ClusterOptions())` is asked for. Whether it becomes the default is open
(LIMITATIONS, high-dose TED; research report research/1212/boron-cluster-module-report.md in tcad-plan).

What it adds to the box model of ted.py (ICF section 8.9):
- Boron above roughly 1e19 cm^-3 forms an immobile cluster, B3I, by the simple neutral model of Chakravarthi and
  Dunham, JAP 89, 3650 (2001), read on the page images of the author copy:
      eq 9   R_B3I = k_eff (C_B2I C_Bi - C_B3I C_I / K_B3I)
      eq 10  K_B3I = exp((-0.1 eV + 1.3 eV) / kT)          (Table I: B2I + Bi -> B3I2 -0.1, B3I + I -> B3I2 -1.3)
      eq 11  k_eff = k1f / (1 + k1f / (k2r K_B3I))
      eq 12  C_B2I = K_B2I C_B C_Bi; eq 2 K = exp(E_B / kT) / C_Si, Table I E_B: B + I -> Bi 0.7, BiB -> B2I 1.3 eV
      eq 13  k1f = 4 pi r_cap D_Bi;  eq 14  k2r = 4 pi r_cap D_I;  Table II r_cap = 0.27 nm; p.3650 C_Si ~ 5e22
  D_Bi follows from D_B C_B = D_Bi C_Bi at equilibrium (p.3651 text). Clustered boron does not diffuse.
- Interstitial trapping, the part that is NOT from C&D: each newly clustered boron removes r_trap interstitials from
  the {311} store of the box model, so a heavy dose empties the store sooner and the transient is shorter. r_trap = 1/3
  is the printed B3I composition; Pelaz et al. APL 74, 3657 (1999) Fig. 1 makes interstitial-rich clusters (BI2,
  B2I3) the low-energy path, r = 1.5 to 2. R_TRAP_FIT = 2 was FITTED to Hofker 1975 Table 6-I (1e15 cm^-2, 900 C);
  it is the model's one free number and it trades off against C_I* (report, sections on degeneracy).
- release (option, default False): when clusters dissolve, their r_trap interstitials go back to the store and turn
  the supersaturation on again. The box store is a lumped quantity, so this is an approximation: it gives the extra
  enhanced time released/drain-rate, not a separate, weaker supersaturation.

The supersaturation S and the store's drain rate are the ICF box model's (ted.supersaturation, ted.tau_enhanced_s) in
both interstitial sets; only D_I and C_I* inside the cluster rates change with `interstitial_set`. Choosing "cd2001"
therefore mixes sources (ICF S and tau with C&D D_I and C_I*); it is a sensitivity set, stated as such.

- concentration_dependent (option, default False): the mobile boron diffuses with the equilibrium extrinsic
  diffusivity of Fahey, Griffin and Plummer, Rev. Mod. Phys. 61, 289 (1989), p.316 eqs 10.17-10.19 (page image read
  2026-12-12), acceptor form D* = h [D0 + D+ (p/ni)], h = 1 + (C/2ni) [(C/2ni)^2 + 1]^(-1/2) (the same h as ICF eq
  7.41), with the icf Table 7.3 terms D0 and D+ (ICF eq 7.44). Carriers come from the mobile boron only, by exact
  charge neutrality p = C/2 + sqrt(C^2/4 + ni^2) (diffusivity.carrier_concentration, Athena eq 3-6); clustered boron
  is inactive, and the eq 10.19 assumption (Fermi level set by the ionized dopant) is the one Fahey states on p.316.
  Under TED the whole of D* is multiplied by S: eq 13.6 (p.338, page image read) with f_I = 1 for boron gives
  D/D* = C_I/C_I*. Joining eq 10.18 (equilibrium, extrinsic) with eq 13.6 (dilute, non-equilibrium) assumes every
  charge state of the interstitial carries the same supersaturation; that is a model assumption, not printed.
  With field=False the h factor is left out (a sensitivity switch; eq 10.17 includes it). Far below ni, D* -> D0 + D+,
  the intrinsic value used without this option.
- ted_set (option, default "icf"): "cowern1999" takes the box S and tau from ted.cowern1999_supersaturation and
  ted.cowern1999_tau_s (D-50) instead of eqs 8.43 / 8.47. The cluster rates keep the interstitial set's D_I and C_I*.

Numerics: uniform grid, reflecting (zero-flux) at both ends, backward Euler for diffusion (Thomas algorithm, numpy
only; with concentration_dependent, a tridiagonal solve with face D = mean of the two node values, as in
extrinsic.py, D taken from a predictor step and re-solved once from the start-of-step profile), backward-Euler Newton
per node for the cluster reaction, operator split. Within a step the enhanced time is
min(dt, store / drain), so the transient ends inside a step instead of at its edge.

Units: depth in um at the interface, cm inside; time in s; C in cm^-3; dose in cm^-2.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from types import MappingProxyType

import numpy as np

from . import ted
from .adapters import kt_ev
from .diffusivity import DEFAULT_DIFFUSIVITY_SET, _component, intrinsic_diffusivity, ni_intrinsic
from .refusals import check_nonnegative, check_positive, check_temperature

# Chakravarthi & Dunham, JAP 89, 3650 (2001), author copy, page images (Table I p.3651, Table II p.3651, p.3650 eq 2).
CD2001_C_SI_CM3 = 5e22                 # p.3650 text under eq 2, "~5 x 10^22 cm^-3"
CD2001_R_CAP_CM = 0.27e-7              # Table II, r_cap 0.27 nm
CD2001_EB_B_I_TO_BI_EV = 0.7           # Table I, B + I -> Bi
CD2001_EB_BI_B_TO_B2I_EV = 1.3         # Table I, BiB -> B2I
CD2001_EB_B2I_BI_TO_B3I2_EV = -0.1     # Table I, B2I + Bi -> B3I2
CD2001_EB_B3I_I_TO_B3I2_EV = -1.3      # Table I, B3I + I -> B3I2
CD2001_DI_PREFACTOR_CM2S = 0.158       # Table II, D_I
CD2001_DI_ENERGY_EV = 1.37             # Table II, D_I
CD2001_DICI_PREFACTOR = 1.5e26         # Table II, D_I C_I*, cm^-1 s^-1
CD2001_DICI_ENERGY_EV = 4.95           # Table II, D_I C_I*

# Fitted (design choice D-44): interstitials removed from the {311} store per clustered boron.
R_TRAP_FIT = 2.0

INTERSTITIAL_SETS = ("icf", "cd2001")


class ClusterError(ValueError):
    """A cluster option or input that the model refuses."""


@dataclass(frozen=True)
class ClusterOptions:
    """Switches for the cluster model. The defaults are the fitted case of the Dec 12 report."""
    interstitial_set: str = "icf"
    r_trap: float = R_TRAP_FIT
    release: bool = False
    n_steps: int = 4000
    concentration_dependent: bool = False
    field: bool = True
    ted_set: str = "icf"

    def __post_init__(self):
        if self.interstitial_set not in INTERSTITIAL_SETS:
            raise ClusterError(f"interstitial_set must be one of {INTERSTITIAL_SETS}; got {self.interstitial_set!r}")
        r = float(self.r_trap)
        if not (math.isfinite(r) and r >= 0.0):
            raise ClusterError(f"r_trap (interstitials per clustered boron) must be finite and not negative; got {r!r}")
        if int(self.n_steps) < 10:
            raise ClusterError("n_steps must be at least 10")
        if self.ted_set not in ted.BOX_TED_SETS:
            raise ClusterError(f"ted_set must be one of {ted.BOX_TED_SETS}; got {self.ted_set!r}")
        for name in ("release", "concentration_dependent", "field"):
            if not isinstance(getattr(self, name), bool):
                raise ClusterError(f"{name} must be True or False")


@dataclass
class ClusterState:
    """What carries over from one anneal to the next (Hofker's repeated 35 min anneals): clustered boron per node and
    the interstitials left in the {311} store (cm^-2). None means fresh from the implant."""
    clustered_cm3: np.ndarray | None = None
    store_cm2: float | None = None
    extra: dict = field(default_factory=dict)


def interstitial_constants(temp_c, interstitial_set="icf"):
    """(D_I cm^2/s, C_I* cm^-3) of the chosen set."""
    t = check_temperature(temp_c)
    if interstitial_set == "icf":
        return ted.interstitial_diffusivity(t), ted.equilibrium_interstitials(t)
    if interstitial_set == "cd2001":
        kt = kt_ev(t)
        d_i = CD2001_DI_PREFACTOR_CM2S * math.exp(-CD2001_DI_ENERGY_EV / kt)
        return d_i, CD2001_DICI_PREFACTOR * math.exp(-CD2001_DICI_ENERGY_EV / kt) / d_i
    raise ClusterError(f"interstitial_set must be one of {INTERSTITIAL_SETS}; got {interstitial_set!r}")


def cluster_constants(temp_c, interstitial_set="icf"):
    """Rate and equilibrium constants of the C&D simple model at temp_c, eqs 2 and 10 to 14."""
    t = check_temperature(temp_c)
    kt = kt_ev(t)
    d_i, ci_star = interstitial_constants(t, interstitial_set)
    k_bi = math.exp(CD2001_EB_B_I_TO_BI_EV / kt) / CD2001_C_SI_CM3
    k_b2i = math.exp(CD2001_EB_BI_B_TO_B2I_EV / kt) / CD2001_C_SI_CM3
    k_b3i = math.exp((CD2001_EB_B2I_BI_TO_B3I2_EV - CD2001_EB_B3I_I_TO_B3I2_EV) / kt)
    d_b = intrinsic_diffusivity("boron", t)
    d_bi = d_b / (k_bi * ci_star)
    k1f = 4.0 * math.pi * CD2001_R_CAP_CM * d_bi
    k2r = 4.0 * math.pi * CD2001_R_CAP_CM * d_i
    k_eff = k1f / (1.0 + k1f / (k2r * k_b3i))
    return MappingProxyType(dict(d_i=d_i, ci_star=ci_star, k_bi=k_bi, k_b2i=k_b2i, k_b3i=k_b3i, d_b=d_b, d_bi=d_bi,
                                 k1f=k1f, k2r=k2r, k_eff=k_eff))


def _rates(k, c_i):
    """dy/dt = 3 a (c_t - y)^3 - b y for clustered boron atoms y (3 per B3I), with C_B = c_t - y (eqs 9, 12)."""
    a = k["k_eff"] * k["k_b2i"] * k["k_bi"] ** 2 * c_i ** 2
    b = k["k_eff"] * c_i / k["k_b3i"]
    return a, b


def equilibrium_clustered(c_total, temp_c, supersaturation=1.0, interstitial_set="icf"):
    """Clustered boron at equilibrium for a total boron c_total (cm^-3) under C_I = S C_I*: the root of
    3 a (c_t - y)^3 = b y, by bisection (monotone in y)."""
    k = cluster_constants(temp_c, interstitial_set)
    a, b = _rates(k, check_positive("supersaturation", supersaturation) * k["ci_star"])
    ct = np.asarray(c_total, dtype=float)
    lo, hi = np.zeros_like(ct), ct.copy()
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        up = 3.0 * a * (ct - mid) ** 3 > b * mid
        lo, hi = np.where(up, mid, lo), np.where(up, hi, mid)
    return 0.5 * (lo + hi)


def mobile_boron_diffusivity(c_mobile_cm3, temp_c, field=True):
    """
    Equilibrium extrinsic boron diffusivity D*(C) per node, cm^2/s (Fahey et al. 1989 eqs 10.18-10.19, acceptor form,
    icf Table 7.3 terms): D* = h [D0 + D+ p/ni], p by exact neutrality from the mobile boron. Multiply by S for TED.
    """
    t = check_temperature(temp_c)
    c = np.asarray(c_mobile_cm3, dtype=float)
    if not np.all(np.isfinite(c)) or np.any(c < 0.0):
        raise ClusterError("concentrations must be finite and not negative")
    ni = ni_intrinsic(t)
    d0 = _component("boron", "D0", t, DEFAULT_DIFFUSIVITY_SET)
    dp = _component("boron", "Dp", t, DEFAULT_DIFFUSIVITY_SET)
    p = 0.5 * c + np.sqrt((0.5 * c) ** 2 + ni * ni)       # carrier_concentration, vectorized
    d = d0 + dp * p / ni
    if field:
        d = d * (1.0 + c / np.sqrt(c * c + 4.0 * ni * ni))
    return d


def _variable_implicit(c, d_node, dt, dx):
    """One backward-Euler step of dC/dt = d/dx (D dC/dx), D at faces = mean of the node values, zero flux at both
    ends (the same face rule as extrinsic.py). Tridiagonal, solved with scipy's banded solver."""
    from scipy.linalg import solve_banded

    n = c.size
    df = 0.5 * (d_node[1:] + d_node[:-1]) * dt / dx ** 2
    ab = np.zeros((3, n))
    ab[1] = 1.0
    ab[1, :-1] += df
    ab[1, 1:] += df
    ab[0, 1:] = -df
    ab[2, :-1] = -df
    return solve_banded((1, 1), ab, c)


class _Implicit:
    """Backward Euler for dC/dt = D d2C/dx2 on a uniform grid, zero flux at both ends; LU factors kept for reuse."""

    def __init__(self, n, r):
        b = np.full(n, 1.0 + 2.0 * r)
        b[0] = b[-1] = 1.0 + r
        self.a = -r
        den, cp = np.empty(n), np.empty(n)
        den[0] = b[0]
        cp[0] = self.a / den[0]
        for i in range(1, n):
            den[i] = b[i] - self.a * cp[i - 1]
            cp[i] = self.a / den[i]
        self.den, self.cp = den, cp

    def solve(self, rhs):
        n = rhs.size
        dp = np.empty(n)
        dp[0] = rhs[0] / self.den[0]
        a, den, cp = self.a, self.den, self.cp
        for i in range(1, n):
            dp[i] = (rhs[i] - a * dp[i - 1]) / den[i]
        x = np.empty(n)
        x[-1] = dp[-1]
        for i in range(n - 2, -1, -1):
            x[i] = dp[i] - cp[i] * x[i + 1]
        return x


def _time_edges(time_s, tau0, n_steps):
    """Fine linear steps over the expected transient, geometric after it."""
    t_fine = min(3.0 * tau0, time_s) if tau0 > 0 else 0.0
    half = max(n_steps // 2, 2)
    parts = [np.linspace(0.0, t_fine, half)] if t_fine > 0 else [np.zeros(1)]
    if time_s > t_fine:
        start = max(t_fine, time_s * 1e-9)
        parts.append(np.geomspace(start, time_s, half))
    edges = np.unique(np.concatenate(parts + [np.array([0.0, time_s])]))
    return edges[(edges >= 0.0) & (edges <= time_s)]


def anneal_with_clusters(x_um, c0_cm3, temp_c, time_s, rp_cm, dose_cm2, depth_cm=None, options=None, state=None):
    """
    Anneal implanted boron through the box TED transient with boron-interstitial clusters.

    x_um: uniform grid from the surface. c0_cm3: boron (mobile + clustered) at the start. rp_cm and dose_cm2 set the
    box store (eq 8.47 tau with depth = rp unless depth_cm). state: a ClusterState from an earlier anneal to continue
    from (the store is then whatever that anneal left, and the clusters carry over).

    Returns (c_total, info). info: clustered (cm^-3 per node), immobile_fraction, tau0_s (box duration without
    clusters), tau_eff_s (when the store emptied; nan if it outlasted the anneal), dt_enhanced_s (total enhanced
    time), trapped_cm2 (net interstitials taken by clusters while counted), state (ClusterState to continue).
    """
    opt = options if options is not None else ClusterOptions()
    if not isinstance(opt, ClusterOptions):
        raise ClusterError("options must be a ClusterOptions")
    t = check_temperature(temp_c)
    time_s = check_nonnegative("time_s", time_s)
    dose = check_nonnegative("dose_cm2", dose_cm2)
    rp = check_positive("rp_cm", rp_cm)
    x = np.asarray(x_um, dtype=float)
    c_tot = np.asarray(c0_cm3, dtype=float).copy()
    if x.ndim != 1 or x.size < 3 or x.shape != c_tot.shape:
        raise ClusterError("x_um and c0_cm3 must be 1-D arrays of the same length (at least 3 nodes)")
    dx_um = x[1] - x[0]
    if not (dx_um > 0 and np.allclose(np.diff(x), dx_um, rtol=1e-9, atol=0.0)):
        raise ClusterError("the cluster solver expects a uniform, increasing grid")
    if not np.all(np.isfinite(c_tot)) or np.any(c_tot < 0.0):
        raise ClusterError("concentrations must be finite and not negative")
    dx = dx_um * 1e-4

    if opt.ted_set == "cowern1999":
        s_box = ted.cowern1999_supersaturation(t)
        tau0 = ted.cowern1999_tau_s(t, rp, dose, depth_cm)
    else:
        s_box = ted.supersaturation(t)
        tau0 = ted.tau_enhanced_s(t, rp, dose, depth_cm)
    drain = dose / tau0 if tau0 > 0 else 0.0
    k = cluster_constants(t, opt.interstitial_set)
    d_b = k["d_b"]

    st = state if state is not None else ClusterState()
    imm = np.zeros_like(c_tot) if st.clustered_cm3 is None else np.minimum(np.asarray(st.clustered_cm3, float), c_tot)
    mob = c_tot - imm
    store = dose if st.store_cm2 is None else float(st.store_cm2)
    r = float(opt.r_trap)

    solvers = {}

    def diffuse(c, d, dt):
        if opt.concentration_dependent:
            # predictor with D*(C) of the start-of-step profile, then one re-solve with D* of the predicted profile;
            # d / d_b is the TED multiplier (S or 1)
            scale = d / d_b
            pred = _variable_implicit(c, scale * mobile_boron_diffusivity(c, t, opt.field), dt, dx)
            mid = np.maximum(0.5 * (c + pred), 0.0)
            return _variable_implicit(c, scale * mobile_boron_diffusivity(mid, t, opt.field), dt, dx)
        key = (round(d * dt / dx ** 2, 12))
        if key not in solvers:
            if len(solvers) > 64:
                solvers.clear()
            solvers[key] = _Implicit(c.size, key)
        return solvers[key].solve(c)

    t_enh, trapped, tau_eff = 0.0, 0.0, float("nan")
    edges = _time_edges(time_s, tau0, int(opt.n_steps))
    t_now = 0.0
    for t1 in edges[1:]:
        dt = t1 - t_now
        if dt <= 0:
            continue
        on = store > 0.0
        s = s_box if on else 1.0
        # cluster reaction at the current interstitial level, backward-Euler Newton per node
        a, b = _rates(k, s * k["ci_star"])
        y = imm.copy()
        ct = mob + imm
        for _ in range(40):
            f = y - imm - dt * (3.0 * a * (ct - y) ** 3 - b * y)
            fp = 1.0 + dt * (9.0 * a * (ct - y) ** 2 + b)
            y_new = np.clip(y - f / fp, 0.0, ct)
            if np.max(np.abs(y_new - y)) <= 1e-9 * max(float(ct.max()), 1.0):
                y = y_new
                break
            y = y_new
        d_cl = float(np.sum(y - imm)) * dx               # clustered boron gained this step, cm^-2
        if on and not opt.release and r > 0.0 and d_cl > 0.0 and r * d_cl > store:
            # the store cannot give more interstitials than it holds: growth in this step stops when it is empty
            # (without this cap the first step of a 1e16 anneal traps up to 1.2x the dose and the clustered amount
            # depends on the step size)
            grow = np.maximum(y - imm, 0.0) * (store / (r * d_cl))
            y = imm + grow + np.minimum(y - imm, 0.0)
            d_cl = float(np.sum(y - imm)) * dx
        imm, mob = y, ct - y
        if on or opt.release:
            store -= r * d_cl
            trapped += r * d_cl
        # diffusion of mobile boron: enhanced while the store lasts, intrinsic after
        if store > 0.0 and drain > 0.0:
            t_on = min(dt, store / drain)
        else:
            t_on = 0.0
        if t_on > 0.0:
            mob = diffuse(mob, d_b * s_box, t_on)
            store -= drain * t_on
            t_enh += t_on
        if dt - t_on > 0.0:
            mob = diffuse(mob, d_b, dt - t_on)
        if store <= 0.0:
            if math.isnan(tau_eff) and t_enh > 0.0:
                tau_eff = t_now + t_on
            store = 0.0
        t_now = t1

    c_out = mob + imm
    total = float(np.sum(c_out))
    info = {
        "model": "box TED + C&D 2001 simple B3I clusters + interstitial trapping"
        + (" + extrinsic D*(C) of mobile boron (Fahey 1989 eqs 10.18-10.19)" if opt.concentration_dependent else ""),
        "interstitial_set": opt.interstitial_set, "ted_set": opt.ted_set,
        "concentration_dependent": opt.concentration_dependent,
        "field": opt.field if opt.concentration_dependent else None, "r_trap": r, "release": bool(opt.release),
        "S": s_box, "tau0_s": tau0, "tau_eff_s": tau_eff, "dt_enhanced_s": t_enh,
        "clustered_cm3": imm, "immobile_fraction": float(np.sum(imm) / total) if total > 0 else 0.0,
        "trapped_cm2": trapped, "store_left_cm2": store,
        "state": ClusterState(clustered_cm3=imm.copy(), store_cm2=store),
    }
    return c_out, info


def effective_diffusivity_hofker(x_um, c_before, c_after, time_s, floor_cm3=1e17):
    """
    D that best maps c_before to c_after by constant-D diffusion with a reflecting surface, the way Hofker extracted
    his Table 6-I values (hofker1975 p.90, eq 6.1). Least squares on log10 C over C >= floor (his plots' floor).
    Returns (D cm^2/s, rms in decades).
    """
    x = np.asarray(x_um, dtype=float) * 1e-4
    c0 = np.asarray(c_before, dtype=float)
    c1 = np.asarray(c_after, dtype=float)
    time_s = check_positive("time_s", time_s)
    dx = x[1] - x[0]
    mask = c1 >= floor_cm3

    def conv(d):
        length = math.sqrt(4.0 * d * time_s)
        ker = np.exp(-((x[:, None] - x[None, :]) / length) ** 2) + np.exp(-((x[:, None] + x[None, :]) / length) ** 2)
        return (ker @ c0) * dx / (math.sqrt(math.pi) * length)

    def err(logd):
        cc = conv(10.0 ** logd)
        m = mask & (cc > 0)
        if m.sum() <= 10:
            return 1e3
        return float(np.mean((np.log10(c1[m]) - np.log10(cc[m])) ** 2))

    grid = np.linspace(-18.0, -11.0, 29)
    i = int(np.argmin([err(v) for v in grid]))
    lo, hi = grid[max(i - 1, 0)], grid[min(i + 1, grid.size - 1)]
    g = (math.sqrt(5.0) - 1.0) / 2.0
    while hi - lo > 1e-4:
        m1, m2 = hi - g * (hi - lo), lo + g * (hi - lo)
        if err(m1) < err(m2):
            hi = m2
        else:
            lo = m1
    best = 0.5 * (lo + hi)
    return 10.0 ** best, math.sqrt(err(best))
