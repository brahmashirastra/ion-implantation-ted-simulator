"""Research prototype (not wired into the package): boron-interstitial clusters (BIC) on top of the ICF box TED model.

Question: does a published BIC model remove the 11.5x overshoot of the +1 box model against Hofker 1975 Table 6-I
(1e15 B, 70 keV, 900 C, 35 min) without breaking the 1e14 rows?

Model pieces and where they come from
- Box TED (ICF sec 8.9, repo ted.py): S = S_icf(T) while the {311} interstitial store Q_311 > 0, else S = 1.
  The store drains at the box rate Q0/tau0 (eq 8.45/8.47 in repo terms) and, new here, by interstitials locked into BICs.
- Boron: mobile B diffuses with D_B(T) * S (eq 7.52 with f_I = 1). Clustered B is immobile.
- Clusters, variant "cd": Chakravarthi & Dunham, JAP 89, 3650 (2001), simple neutral model, read on the page images:
    eq 9  R_B3I = k_eff (C_B2I C_Bi - C_B3I C_I / K_B3I)
    eq 10 K_B3I = exp((-0.1 + 1.3) eV / kT)
    eq 11 k_eff = k1f / (1 + k1f / (k2r K_B3I)); eq 13 k1f = 4 pi r_cap D_Bi; eq 14 k2r = 4 pi r_cap D_I
    eq 12 C_B2I = K_B2I C_B C_Bi, with eq 2 K = exp(E_B/kT) / C_Si and Table I E_B: B+I->Bi 0.7, BiB->B2I 1.3
    Table II: D_I = 0.158 exp(-1.37/kT), D_I C_I* = 1.5e26 exp(-4.95/kT), r_cap = 0.27 nm. C_Si = 5e22.
    D_Bi from D_B C_B = D_Bi C_Bi at equilibrium (p.3651 text).
  C_I = S * C_I*. The ICF S times the C&D C_I* mixes parameter sets: stated, and scanned (ci_scale).
- Clusters, variant "stolk": Stolk et al. JAP 81, 6031 (1997) eq 6b, d[Bc]/dt = 4 pi a_c D_Bs [Bs]^2, a_c = 0.5 A (p.6040),
  plus B_I-B_c pairing with the same a_c; no dissolution (as printed, for 670 C).
- Variant "cap": static cap, B above c_cap immobile (the afternoon run's test, redone).
- r_trap: interstitials locked per clustered B (1/3 for B3I; Pelaz 1999 Fig 1 I-rich path B_nI_n gives ~1). Scanned.

D_eff is extracted the way Hofker did (thesis p.90, eq 6.1): constant-D convolution of the unannealed profile with a
reflecting surface, D chosen for the best fit to the annealed profile. Fit metric: least squares on log10 C over
C >= 1e17 (the floor of his plots, Figs 6.1-6.2). Run: python3 -I scripts/research/bic_prototype.py
"""  # noqa: E501

import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from implant_diffusion import diffusivity as df  # noqa: E402
from implant_diffusion import range_tables as rt  # noqa: E402
from implant_diffusion import ted  # noqa: E402

K_B = 8.617333e-5
C_SI = 5e22
HOFKER = {
    (1e14, 900): 1.7e-14,
    (1e14, 1000): 4.8e-14,
    (1e14, 1100): 1.9e-13,
    (1e15, 900): 1.4e-14,
    (1e15, 1000): 5.2e-14,
    (1e15, 1100): 1.5e-13,
}
T_ANNEAL = 35 * 60.0
X = np.linspace(0.0, 1.6e-4, 801)  # cm, 2 nm cells
DX = X[1] - X[0]


INIT = "gaussian"


def initial_profile(dose):
    """gaussian: ICF Table 8.1 moments (repo default). hofker: Pearson IV with Hofker Table 4-II moments (Rp 2330 A,
    sigma 680 A, skew -1.0, /1.04 density factor; beta from Gibbons 2.8 + 2.4 gamma^2) plus the exponential channeling
    tail read off the unannealed curve of Fig 6.2 (1e18 at 0.463 um, decay length 0.084 um; points 5.4e17 @ 0.531,
    3.4e17 @ 0.574, 1.84e17 @ 0.621, 1.17e17 @ 0.643 um). Scaled by dose/1e15 for other doses (shape assumption)."""
    if INIT == "gaussian":
        c, _ = rt.build_implant_profile(X * 1e4, "boron", 70.0, dose)
    else:
        from implant_diffusion import profiles as pf

        xu = X * 1e4
        c, _ = pf.build_profile(xu, 1e15, 0.2330 / 1.04, 0.0680 / 1.04, -1.0, rt.gibbons_beta(-1.0), model="pearson")
        tail = np.where(xu > 0.30, 1e18 * np.exp(-(xu - 0.463) / 0.084), 0.0)
        c = np.maximum(c, tail)
    return c * dose / (np.sum(c) * DX)


def cd_constants(temp_c, ci_scale=1.0):
    kt = K_B * (temp_c + 273.15)
    d_i = 0.158 * math.exp(-1.37 / kt)
    ci_star = 1.5e26 * math.exp(-4.95 / kt) / d_i * ci_scale
    k_bi = math.exp(0.7 / kt) / C_SI
    k_b2i = math.exp(1.3 / kt) / C_SI
    k_b3i = math.exp(1.2 / kt)
    d_b = df.intrinsic_diffusivity("boron", temp_c)
    d_bi = d_b / (k_bi * ci_star)
    r_cap = 0.27e-7
    k1f, k2r = 4 * math.pi * r_cap * d_bi, 4 * math.pi * r_cap * d_i
    return dict(ci_star=ci_star, k_bi=k_bi, k_b2i=k_b2i, k_b3i=k_b3i, k1f=k1f, k2r=k2r)


class diffusion_matrix:
    """Backward Euler, reflecting at x = 0 and at the far end; Thomas algorithm (numpy only)."""

    def __init__(self, d, dt):
        n = X.size
        r = d * dt / DX**2
        self.b = np.full(n, 1 + 2 * r)
        self.b[0] = self.b[-1] = 1 + r
        self.a = -r
        cp = np.zeros(n)
        den = np.zeros(n)
        den[0] = self.b[0]
        cp[0] = self.a / den[0]
        for i in range(1, n):
            den[i] = self.b[i] - self.a * cp[i - 1]
            cp[i] = self.a / den[i]
        self.cp, self.den = cp, den

    def solve(self, rhs):
        n = rhs.size
        dp = np.empty(n)
        dp[0] = rhs[0] / self.den[0]
        for i in range(1, n):
            dp[i] = (rhs[i] - self.a * dp[i - 1]) / self.den[i]
        x = np.empty(n)
        x[-1] = dp[-1]
        for i in range(n - 2, -1, -1):
            x[i] = dp[i] - self.cp[i] * x[i + 1]
        return x


def anneal(dose, temp_c, model="none", c_cap=None, r_trap=1 / 3, ci_scale=1.0, a_c=0.5e-8, n_steps=4000):
    rp = rt.range_statistics("boron", 70.0)[0] * 1e-4
    s_icf = ted.supersaturation(temp_c)
    tau0 = ted.tau_enhanced_s(temp_c, rp, dose)
    d_b = df.intrinsic_diffusivity("boron", temp_c)
    c0 = initial_profile(dose)
    if model == "cap":
        mob, imm = np.minimum(c0, c_cap), np.maximum(c0 - c_cap, 0.0)
    else:
        mob, imm = c0.copy(), np.zeros_like(c0)
    ncl = np.zeros_like(c0)  # cluster number density (stolk variant)
    q311, drain = dose, dose / tau0  # box store and its escape rate
    k = cd_constants(temp_c, ci_scale)
    # time grid: fine during the transient, geometric after
    t_edges = np.unique(
        np.concatenate(
            [
                np.linspace(0, min(3 * tau0, T_ANNEAL), n_steps // 2),
                np.geomspace(min(3 * tau0, T_ANNEAL) + 1e-3, T_ANNEAL, n_steps // 2),
            ]
        )
    )
    t_edges[-1] = T_ANNEAL
    lu_cache = {}
    tau_eff = None
    for t0, t1 in zip(t_edges[:-1], t_edges[1:]):
        dt = t1 - t0
        s = s_icf if q311 > 0 else 1.0
        if q311 <= 0 and tau_eff is None:
            tau_eff = t0
        key = (round(dt, 9), s)
        if key not in lu_cache:
            lu_cache = {key: diffusion_matrix(d_b * s, dt)}
        mob = lu_cache[key].solve(mob)
        locked_before = r_trap * np.sum(imm) * DX
        if model == "cd":
            c_i = s * k["ci_star"]
            keff = k["k1f"] / (1 + k["k1f"] / (k["k2r"] * k["k_b3i"]))
            a = keff * k["k_b2i"] * k["k_bi"] ** 2 * c_i**2  # C_B2I C_Bi = a/keff C_B^3
            b = keff * c_i / k["k_b3i"]  # per B3I
            # local ODE for clustered boron atoms y = 3 C_B3I, total ct = mob + imm fixed: dy/dt = 3a(ct-y)^3 - b y
            ct = mob + imm
            y = imm.copy()
            for _ in range(30):  # backward Euler, Newton
                f = y - imm - dt * (3 * a * (ct - y) ** 3 - b * y)
                fp = 1 + dt * (9 * a * (ct - y) ** 2 + b)
                y_new = np.clip(y - f / fp, 0.0, ct)
                if np.max(np.abs(y_new - y)) < 1e-6 * max(ct.max(), 1.0):
                    y = y_new
                    break
                y = y_new
            imm, mob = y, ct - y
        elif model == "stolk":
            dbs = d_b * s
            nuc = 4 * math.pi * a_c * dbs * mob**2 * dt  # new clusters, each 2 B
            grow = 4 * math.pi * a_c * dbs * mob * ncl * dt  # B joining clusters
            take = np.minimum(2 * nuc + grow, mob)
            frac = np.divide(take, 2 * nuc + grow, out=np.zeros_like(take), where=(2 * nuc + grow) > 0)
            ncl += nuc * frac
            imm += take
            mob -= take
        locked = r_trap * np.sum(imm) * DX - locked_before
        if s > 1:
            q311 -= drain * dt + locked
    total = mob + imm
    return dict(
        c0=c0,
        c=total,
        imm=imm,
        tau0=tau0,
        tau_eff=tau_eff if tau_eff is not None else float("nan"),
        imm_fraction=float(np.sum(imm) / np.sum(total)),
    )


def hofker_fit(c0, c1, floor=1e17):
    """Thesis eq 6.1: reflecting-surface Gaussian convolution of the unannealed profile, best D by log least squares."""
    xi = X

    def conv(d):
        L = math.sqrt(4 * d * T_ANNEAL)
        k = np.exp(-(((X[:, None] - xi[None, :]) / L) ** 2)) + np.exp(-(((X[:, None] + xi[None, :]) / L) ** 2))
        return (k @ c0) * DX / (math.sqrt(math.pi) * L)

    mask = c1 >= floor

    def err(logd):
        cc = conv(10**logd)
        m = mask & (cc > 0)
        return np.mean((np.log10(c1[m]) - np.log10(cc[m])) ** 2) + (0 if m.sum() > 10 else 1e3)

    lo, hi, g = -17.5, -11.0, (math.sqrt(5) - 1) / 2  # coarse scan, then golden section
    grid = np.linspace(lo, hi, 27)
    i = int(np.argmin([err(v) for v in grid]))
    lo, hi = grid[max(i - 1, 0)], grid[min(i + 1, grid.size - 1)]
    while hi - lo > 1e-4:
        m1, m2 = hi - g * (hi - lo), lo + g * (hi - lo)
        if err(m1) < err(m2):
            hi = m2
        else:
            lo = m1
    x = (lo + hi) / 2
    return 10**x, math.sqrt(err(x))


def table(model, **kw):
    rows = []
    for (dose, temp), meas in HOFKER.items():
        out = anneal(dose, temp, model=model, **kw)
        d_fit, rms = hofker_fit(out["c0"], out["c"])
        rows.append(
            dict(
                dose=dose,
                T=temp,
                D_fit=d_fit,
                measured=meas,
                ratio=d_fit / meas,
                imm_frac=round(out["imm_fraction"], 3),
                tau0=round(out["tau0"], 2),
                tau_eff=out["tau_eff"],
                rms_log=round(rms, 3),
            )
        )
    return rows


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser()
    p.add_argument("model", choices=["none", "cap", "cd", "stolk"])
    p.add_argument("--c_cap", type=float)
    p.add_argument("--r_trap", type=float, default=1 / 3)
    p.add_argument("--ci_scale", type=float, default=1.0)
    p.add_argument("--a_c", type=float, default=0.5e-8)
    p.add_argument("--json", action="store_true")
    p.add_argument("--init", choices=["gaussian", "hofker"], default="gaussian")
    a = p.parse_args()
    INIT = a.init
    rows = table(a.model, c_cap=a.c_cap, r_trap=a.r_trap, ci_scale=a.ci_scale, a_c=a.a_c)
    if a.json:
        print(json.dumps(rows))
    else:
        for r in rows:
            print(
                f"{r['dose']:.0e} {r['T']} D_fit {r['D_fit']:.2e} meas {r['measured']:.1e} ratio {r['ratio']:6.2f} "
                f"imm {r['imm_frac']:.2f} tau0 {r['tau0']} tau_eff {r['tau_eff']:.3g} rms {r['rms_log']}"
            )
