"""Base TED parameter sets for the Dec 12 base-TED run (research only; the package default is untouched).

Every set is the box model of ICF eqs 8.43-8.47: a constant supersaturation S(T) for a time tau, then S = 1.
Mass conservation fixes the product: integral of (S - 1) dt = Q L / (D_I C_I*) when the surface at depth L is the only
sink for the "+1" excess (Cowern 1999 p.2: flux to the surface D_I C_I* S / L, L ~ r_p; ICF eq 8.45). So a set is
two things: the plateau S(T) and D_I C_I*(T); tau follows as Q L / (D_I C_I* (S - 1)).

  icf        S = 1.22e-2 exp(1.19 eV/kT)  (eq 8.43, section 8.9 constants)
             D_I C_I* = 51 * 33e22 exp(-4.76 eV/kT)   (so tau is eq 8.47 exactly)
  cowern99   S = S0 exp(E_fc/kT), E_fc = 0.8 eV  ({113} edge energy, cowern1999 p.3, page image read Dec 12)
             D_I C_I* = A exp(-Q/kT), Q = 4.52 eV (cowern1999 p.3, page image read Dec 12)
             S0 and A are not printed; both are fitted here to Cowern Fig 2 (fit_cowern), in the code's
             D_B convention (see conv_factor). Two fitted numbers, both from that one figure.
  budget99   S as icf, D_I C_I* as cowern99: the same total budget as cowern99 with the icf plateau, so the
             transient is shorter. Separates "how much" from "how high".

Convention (found in this run): Cowern's S is D_B / D_B^eq with D_B^eq from Fair 1981 [cowern1999 p.2, page image;
ref 13 = Fair in Impurity Doping Processes in Si, p.315, from the text layer of p.4]. The code multiplies its own
icf D_B. The physical quantity is D_B,TED = D_Fair * S_Cowern, so in code terms S_conv = S_Cowern * D_Fair / D_icf,
with the intrinsic Fair value (the paper does not say whether it took Fair's extrinsic form for the markers).
"""

import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from implant_diffusion import diffusivity as dv  # noqa: E402
from implant_diffusion import ted  # noqa: E402
from implant_diffusion.adapters import kt_ev  # noqa: E402

E_FC_EV = 0.8  # cowern1999 p.3: "E_fc = 0.8 eV (E_diss = 3.7 eV)", large-cluster limit
Q_DIC_EV = 4.52  # cowern1999 p.3: "Q = 4.52 +- 0.05 eV", activation of D_I C_I*


def dic_icf(T):
    return ted.D_I0_CM2S * ted.C_I0_CM3 * math.exp(-(ted.E_M_EV + ted.E_F_EV) / kt_ev(T))


def conv_factor(T):
    """D_B intrinsic, Fair 1981 over icf: the factor that puts Cowern's S into the code's D_B convention."""
    return dv.intrinsic_diffusivity("boron", T, set="fair1981") / dv.intrinsic_diffusivity("boron", T, set="icf")


# Cowern Fig 2 points (tcad-plan research/1212/tedS, two reads; here the r1/r2 mean of the plateau points).
# Plateau = the near-constant stretch Cowern names (p.2) before the abrupt end: chosen by eye from the figure, stated.
PLATEAU = {800.0: (5.04, 14.7, 45.4), 700.0: (302.0, 911.0, 2410.0), 600.0: (1.82e4, 3.62e4, 7.24e4)}


class Set:
    def __init__(self, name, s_fn, dic_fn, note=""):
        self.name, self.s_fn, self.dic_fn, self.note = name, s_fn, dic_fn, note

    def S(self, T):
        return self.s_fn(T)

    def tau(self, T, L_cm, Q_cm2):
        s = self.S(T)
        return Q_cm2 * L_cm / (self.dic_fn(T) * (s - 1.0))

    def budget(self, T, L_cm, Q_cm2):
        return Q_cm2 * L_cm / self.dic_fn(T)


def load_cowern(tcad_research_1212):
    """{T: (t_s array, S array in the code's convention)} from the two reads (mean in log)."""
    import csv

    out = {}
    reads = []
    for r in ("r1", "r2"):
        rows = [
            x
            for x in csv.DictReader(open(Path(tcad_research_1212) / "tedS" / f"tedS-{r}.csv"))
            if x["paper"] == "cowern1999" and x["fig"] == "2" and x["kind"] == "point"
        ]
        reads.append(rows)
    for T in (600.0, 700.0, 800.0):
        ser = []
        for rows in reads:
            p = sorted((float(x["x"]), float(x["y"])) for x in rows if x["series"] == f"{T:.0f}C")
            ser.append(np.array(p))
        n = min(len(s) for s in ser)
        t = np.exp(np.mean([np.log(s[:n, 0]) for s in ser], axis=0))
        s = np.exp(np.mean([np.log(s[:n, 1]) for s in ser], axis=0))
        out[T] = (t, s * conv_factor(T))
    return out


def fit_cowern(cow, L_cm, Q_cm2=2e13):
    """S0 from the plateau points (log least squares, E_fc fixed); A from the complete 800 C budget (Q fixed)."""
    ln = []
    for T, ts in PLATEAU.items():
        t, s = cow[T]
        for tp in ts:
            i = int(np.argmin(abs(np.log(t / tp))))
            ln.append(math.log(s[i]) - E_FC_EV / kt_ev(T))
    s0 = math.exp(float(np.mean(ln)))
    t, s = cow[800.0]
    t0 = np.concatenate([[0.0], t[:-1]])
    budget = float(np.sum((s - 1.0) * (t - t0)))  # Cowern: each S is the average over t_{i-1}..t_i (p.2)
    dic800 = Q_cm2 * L_cm / budget
    a = dic800 * math.exp(Q_DIC_EV / kt_ev(800.0))
    return s0, a, budget, float(np.std(ln))


def make_sets(s0, a):
    icf = Set("icf", ted.supersaturation, dic_icf, "ICF eqs 8.43/8.47 (default)")
    c99 = Set(
        "cowern99",
        lambda T: s0 * math.exp(E_FC_EV / kt_ev(T)),
        lambda T: a * math.exp(-Q_DIC_EV / kt_ev(T)),
        f"E_fc 0.8 eV, Q 4.52 eV printed; S0 {s0:.3g}, A {a:.3g} cm^-1 s^-1 fitted to Cowern Fig 2",
    )
    b99 = Set("budget99", ted.supersaturation, c99.dic_fn, "icf plateau, cowern99 D_I C_I*")
    return {s.name: s for s in (icf, c99, b99)}


def anneal_set(
    x_um,
    c0,
    species,
    T,
    time_s,
    the_set,
    L_cm,
    Q_cm2,
    concentration_dependent=False,
    depth_ramp=False,
    n_steps=600,
    immobile_above=None,
):
    """Box anneal with this set: phase 1 at S for min(tau, time), phase 2 at S = 1 for the rest (two hook runs, so the
    step at tau is exact). immobile_above: boron above this concentration held fixed from t = 0 (cluster-peaks run).
    Returns (profile, info)."""
    from implant_diffusion import ted_anneal as ta

    c0 = np.asarray(c0, dtype=float)
    fixed = np.zeros_like(c0)
    if immobile_above is not None:
        fixed = np.clip(c0 - immobile_above, 0.0, None)
        c0 = c0 - fixed
    s = the_set.S(T)
    tau = the_set.tau(T, L_cm, Q_cm2) if s > 1.0 else 0.0
    t1 = min(tau, time_s)
    kw = {"concentration_dependent": concentration_dependent}

    def hook(val, label):
        def f(t, x):
            if not depth_ramp or val == 1.0:
                return val
            return 1.0 + (val - 1.0) * np.clip(np.asarray(x) * 1e-4 / L_cm, 0.0, 1.0)

        return {"callable": f, "label": label, "n_steps": n_steps}

    c = c0
    if t1 > 0:
        c, _ = ta.anneal_with_ted(
            x_um, c, species, T, t1, L_cm, Q_cm2, supersaturation=hook(s, f"{the_set.name} S"), **kw
        )
    if time_s - t1 > 1e-9:
        c, _ = ta.anneal_with_ted(x_um, c, species, T, time_s - t1, L_cm, Q_cm2, supersaturation=hook(1.0, "S=1"), **kw)
    return np.asarray(c) + fixed, {"S": s, "tau_s": tau, "t_enh_s": t1}


def ramp_equivalent_time(species, T_hold, time_s, the_set, L_cm, Q_cm2, rate_c_min, start_c, cool=True, dset="icf"):
    """Box TED on a linear heat-up (start_c -> T_hold at rate_c_min), hold time_s, optional cool-down at the same rate.
    The +1 store drains at 1/tau(T(t)) (as the package's ted_ramp, D-49); D(t) = D_A(T) [1 + (S(T) - 1) while the store
    lasts]. Intrinsic D is uniform in depth, so the profile equals a hold-temperature anneal with S = 1 for
    t_eq = integral D dt / D_A(T_hold). Returns (t_eq_s, fraction of the store used before the hold)."""
    from implant_diffusion import diffusivity as dv

    def dA(T):
        return dv.intrinsic_diffusivity(species, T, set=dset)

    seg = []
    if rate_c_min and start_c < T_hold:
        n = max(2, int((T_hold - start_c) / 0.5))
        Ts = np.linspace(start_c, T_hold, n + 1)
        dt = (T_hold - start_c) / rate_c_min * 60.0 / n
        seg += [(0.5 * (Ts[i] + Ts[i + 1]), dt) for i in range(n)]
    n_up = len(seg)
    # hold in pieces so the store can run out inside it
    nh = 400
    seg += [(T_hold, time_s / nh)] * nh
    if cool and rate_c_min and start_c < T_hold:
        seg += list(reversed(seg[:n_up]))
    f, dt_tot, f_pre = 1.0, 0.0, None
    for i, (T, dt) in enumerate(seg):
        if i == n_up:
            f_pre = 1.0 - f
        tau = the_set.tau(T, L_cm, Q_cm2)
        s = the_set.S(T)
        if f > 0:
            t_on = min(dt, f * tau)
            f -= t_on / tau
            dt_tot += dA(T) * ((s - 1.0) * t_on + dt)
        else:
            dt_tot += dA(T) * dt
    return dt_tot / dA(T_hold), (f_pre if f_pre is not None else 0.0)
