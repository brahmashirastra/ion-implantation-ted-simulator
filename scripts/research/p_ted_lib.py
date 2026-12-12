"""Phosphorus TED research helpers (Dec 12, phosphorus-ted run). Research only; the package default is untouched.

Data: tcad-plan branch claude/measured-data-1211, research/1212/giles (two blind reads of Giles 1991,
J. Electrochem. Soc. 138, 1160, doi 10.1149/1.2085734). Profiles are the log-mean of the two reads.

Thermal schedules are piecewise isothermal: a list of (T_C, dt_s). The "+1" store (dose Q at depth L) drains at
1/tau(T) of its initial size while it lasts (same rule as base_ted_models.ramp_equivalent_time and the package's
ted_ramp, D-49); while it lasts D = S(T) D_A(T), afterwards D = D_A(T). Each segment is run with the package's
anneal_with_ted hook, so the profile is solved, not approximated by an equivalent time."""

import csv
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from implant_diffusion import diffusivity as dv  # noqa: E402
from implant_diffusion import range_tables as rt  # noqa: E402
from implant_diffusion import ted  # noqa: E402
from implant_diffusion import ted_anneal as ta  # noqa: E402
from implant_diffusion.adapters import kt_ev  # noqa: E402

X = np.linspace(0.0, 1.6, 801)
C_SI = 5.0e22  # Si atom density, cm^-3 (Giles' "normalized" D_I C_I* is per lattice site: stated assumption)

# (fig, r1 label, r2 label) for every curve used; conditions from the captions and p2-p3 text (page images read).
CURVES = {
    "F1 as": ("1", "triangle: as implanted", "as implanted"),
    "F1 800C 75min": ("1", "circle: furnace anneal 800C 75 min", "furnace anneal 800C 75 min"),
    "F1 900C 30min": ("1", "square: furnace anneal 900C 30 min", "furnace anneal 900C 30 min"),
    "F3 as": ("3", "triangle: as implanted", "as implanted"),
    "F3 800C 75min": ("3", "square: furnace anneal 800C 75 min", "furnace anneal 800C 75 min"),
    "F3 RTA 1020C 10s": ("3", "circle: RTA 1020C 10 sec", "RTA 1020C 10 sec"),
    "F2 as": ("2", "line a) as implanted", "a) as implanted"),
    "F2 RTA 15s": ("2", "line b) RTA 15 sec", "b) RTA 15 sec"),
    "F2 RTA 60s": ("2", "line c) RTA 1 min", "c) RTA 1 min"),
    "F2 RTA 300s": ("2", "line d) RTA 5 min", "d) RTA 5 min"),
    "F2 furnace": ("2", "line e) furnace anneal (time not stated)", "e) furnace anneal"),
    "F15 as": ("15", "triangle: as implanted", "as implanted"),
    "F15 RTA 60s": ("15", "square: RTA 1 min", "RTA 1 min"),
    "F15 RTA 300s": ("15", "circle: RTA 5 min", "RTA 5 min"),
    "F4 2e13": ("4", "triangle: dose 2e13, rescaled to 7e13", "as implanted dose 2e13 (rescaled to 7e13)"),
    "F4 7e13": ("4", "square: dose 7e13", "as implanted dose 7e13 (square)"),
    "F4 1.2e14": ("4", "circle: dose 1.2e14, rescaled to 7e13", "as implanted dose 1.2e14 (rescaled to 7e13)"),
    "F5 2e13": ("5", "square: dose 2e13, 800C, rescaled to 7e13", "dose 2e13 800C (rescaled to 7e13)"),
    "F5 7e13": ("5", "circle: dose 7e13, 800C", "dose 7e13 800C"),
    "F5 1.2e14": ("5", "asterisk: dose 1.2e14, 800C, rescaled to 7e13", "dose 1.2e14 800C (rescaled to 7e13)"),
    "F6 intrinsic": ("6", "circle: intrinsic background, 800C", "intrinsic background"),
    "F6 boron bg": ("6", "triangle: boron background 1e20, 800C", "boron background"),
    "F6 arsenic bg": ("6", "square: arsenic background 3e20, 800C", "arsenic background"),
}


def _read(path):
    cur = defaultdict(list)
    for r in csv.DictReader(open(path)):
        cur[(r["fig"], r["curve_label"])].append((float(r["depth_um"]), float(r["C_cm3"])))
    return {k: np.array(sorted(v)) for k, v in cur.items()}


def load(data_dir):
    """{curve name: (r1 array, r2 array)}; None for a read that lacks the curve."""
    a = _read(Path(data_dir) / "giles" / "giles-r1.csv")
    b = _read(Path(data_dir) / "giles" / "giles-r2.csv")
    return {n: (a.get((f, l1)), b.get((f, l2))) for n, (f, l1, l2) in CURVES.items()}


def xj(p, c):
    """Deep-side depth where C falls through c (log-linear interpolation); None if it never does."""
    lg = np.log10(p[:, 1])
    i = int(np.argmax(lg))
    t, lt = p[i:], lg[i:]
    j = np.where(lt < math.log10(c))[0]
    if not len(j) or j[0] == 0:
        return None
    j = int(j[0])
    return float(np.interp(math.log10(c), [lt[j], lt[j - 1]], [t[j, 0], t[j - 1, 0]]))


def xj_reads(pair, c):
    """(mean, half-spread) of x_j over the reads that reach c."""
    v = [xj(p, c) for p in pair if p is not None]
    v = [x for x in v if x is not None]
    if not v:
        return None, None
    return float(np.mean(v)), float((max(v) - min(v)) / 2)


def start_profile(pair):
    """Log-mean of the reads on their common depth range, on X, with a log-linear tail below the last point."""
    ps = [p for p in pair if p is not None]
    lo, hi = max(p[0, 0] for p in ps), min(p[-1, 0] for p in ps)
    g = np.linspace(lo, hi, 120)

    def f(p):
        u, i = np.unique(p[:, 0], return_index=True)
        return np.interp(g, u, np.log10(p[i, 1]))

    lg = np.mean([f(p) for p in ps], axis=0)
    s = np.polyfit(g[-8:], lg[-8:], 1)[0]
    c = np.interp(X, g, lg, left=lg[0], right=np.nan)
    tail = X > g[-1]
    c[tail] = np.minimum(lg[-1] + min(s, -1.0) * (X[tail] - g[-1]), lg[-1])
    return 10 ** np.maximum(c, 12.0)


# ---------------------------------------------------------------- TED sets (box model: plateau S and D_I C_I*)
def dic_icf(T):
    return ted.D_I0_CM2S * ted.C_I0_CM3 * math.exp(-(ted.E_M_EV + ted.E_F_EV) / kt_ev(T))


def dic_giles91(T):
    """Giles 1991 p.4 (page image read): best-fit normalized D_I C_I* = 360 exp(-4.8/kT) cm^2/s, times C_SI."""
    return 360.0 * C_SI * math.exp(-4.8 / kt_ev(T))


def dic_cowern99(T):
    return ted.cowern1999_transport_product(T)


class TedSet:
    def __init__(self, name, s_fn, dic_fn, m=1.0):
        self.name, self.s_fn, self.dic_fn, self.m = name, s_fn, dic_fn, m

    def S(self, T):
        return self.s_fn(T)

    def tau(self, T, L, Q):
        """Box duration; m multiplies the budget Q L / D_I C_I* (so tau too, S fixed)."""
        return self.m * Q * L / (self.dic_fn(T) * (self.S(T) - 1.0))

    def scaled(self, m):
        return TedSet(f"{self.name} x{m:.3g}", self.s_fn, self.dic_fn, self.m * m)


SETS = {
    "icf": TedSet("icf", ted.supersaturation, dic_icf),
    "cowern1999": TedSet("cowern1999", ted.cowern1999_supersaturation, dic_cowern99),
    "giles91": TedSet("giles91 (icf S)", ted.supersaturation, dic_giles91),
}


# ---------------------------------------------------------------- thermal schedules
def isothermal(T, t):
    return [(float(T), float(t))]


def ramp(t0, t1, rate_c_s, step_c=10.0):
    """Linear ramp t0 -> t1 at rate (C/s) as piecewise-constant segments (midpoint temperatures)."""
    if rate_c_s <= 0 or t1 == t0:
        return []
    n = max(1, int(abs(t1 - t0) / step_c))
    Ts = np.linspace(t0, t1, n + 1)
    dt = abs(t1 - t0) / rate_c_s / n
    return [(0.5 * (Ts[i] + Ts[i + 1]), dt) for i in range(n)]


def furnace(T, t, stab_c=None, stab_s=0.0, push_c_min=None, cool=True):
    """Optional stabilisation at stab_c for stab_s, push stab_c -> T at push_c_min, hold, pull at the same rate."""
    seg = []
    if stab_c is not None and stab_s > 0:
        seg += [(float(stab_c), float(stab_s))]
    up = ramp(stab_c, T, push_c_min / 60.0) if (stab_c is not None and push_c_min) else []
    seg += up + [(float(T), float(t))]
    if cool:
        seg += list(reversed(up))
    return seg


def rta(T, t, rate_c_s=100.0, start_c=500.0, cool_c_s=None):
    up = ramp(start_c, T, rate_c_s)
    down = ramp(T, start_c, cool_c_s or rate_c_s)
    return up + [(float(T), float(t))] + down


def run(c0, species, schedule, the_set, L, Q, concentration_dependent=False, n_steps=60, min_d_ratio=1e-4):
    """Anneal c0 through the schedule with the box store. Segments whose D_A is below min_d_ratio of the hottest
    segment's and that carry no TED are skipped (no measurable motion). Returns (profile, info)."""
    c = np.asarray(c0, float)
    dmax = max(dv.intrinsic_diffusivity(species, T) for T, _ in schedule)
    f = 1.0
    used = []
    for T, dt in schedule:
        s = the_set.S(T)
        tau = the_set.tau(T, L, Q) if s > 1.0 else math.inf
        t_on = min(dt, f * tau) if f > 0 else 0.0
        if t_on > 0:
            f -= t_on / tau
            c = _seg(c, species, T, t_on, s, L, Q, concentration_dependent, n_steps)
            used.append((T, t_on))
        rest = dt - t_on
        if rest > 1e-9 and dv.intrinsic_diffusivity(species, T) >= min_d_ratio * dmax:
            c = _seg(c, species, T, rest, 1.0, L, Q, concentration_dependent, n_steps)
    return c, {"store_left": max(f, 0.0), "ted_segments": used}


def _seg(c, sp, T, t, s, L, Q, conc, n):
    hook = {"callable": (lambda tt, x, v=s: v), "label": f"S={s:.4g}", "n_steps": n}
    out, _ = ta.anneal_with_ted(X, c, sp, T, t, L, Q, supersaturation=hook, concentration_dependent=conc)
    return np.maximum(np.asarray(out), 1e-30)


def model_xj(c0, species, schedule, the_set, L, Q, thr, **kw):
    c, info = run(c0, species, schedule, the_set, L, Q, **kw)
    return xj(np.c_[X, c], thr), info


def needed_m(c0, species, schedule, base_set, L, Q, thr, target, lo=0.05, hi=60.0, **kw):
    """Budget multiplier m (S fixed, tau x m) that puts x_j(thr) at target; bisection in log m."""

    def err(m):
        x, _ = model_xj(c0, species, schedule, base_set.scaled(m), L, Q, thr, **kw)
        return (x if x is not None else 0.0) - target

    if err(lo) > 0:
        return lo, "<="
    if err(hi) < 0:
        return hi, ">="
    for _ in range(12):
        mid = math.sqrt(lo * hi)
        if err(mid) > 0:
            hi = mid
        else:
            lo = mid
    return math.sqrt(lo * hi), ""


def rp_cm(species, energy):
    return rt.range_statistics(species, energy)[0] * 1e-4
