"""Prototype: does C&D 2001's charged (B2I)0 term hold the boron peak?

C&D Section IV eq 17 (PDF p.4, read on the page image 2026-12-12): C_(B2I)0 = K_(B2I)0 * C_B- * C_(Bi)- * (p/n_i)^2,
fast equilibrium, immobile. (Bi)- forms by B- + I0 <-> (Bi)-, K_(Bi)-/B-,I0. Table III (PDF p.5, read on the page
image): K_(Bi)-/B-,I0 = 2e-23 exp(0.93 eV/kT), K_(B2I)0 = 2e-23 exp(1.2 eV/kT) (cm^3).

HYBRID, not C&D's model: interstitial level is the box model's S*C_I* (ICF set) scaled by --ci0 (C&D's Table II
charge split of interstitials is not read yet, so C_I0 = ci0 * S * C_I*; ci0 = 1 is an upper bound), B3I kinetics are
the module's neutral ones, p from charge neutrality with B- and (B3I)- as acceptors, n_i from the repo
(diffusivity.ni_intrinsic). --extrinsic multiplies the mobile boron D by p/n_i (C&D: D_B ~ p/n_i when extrinsic).
Run: python3 -I scripts/research/bic_charged_b2i.py [--ci0 1 0.1] [--extrinsic] [--calib tau]"""

import argparse
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "src"))
sys.path.insert(0, str(HERE))
import bic_cd2001_check as cd  # noqa: E402
import bic_prototype as proto  # noqa: E402
import yaml  # noqa: E402

from implant_diffusion import clusters as cl  # noqa: E402
from implant_diffusion import diffusivity as dv  # noqa: E402
from implant_diffusion import range_tables as rt  # noqa: E402
from implant_diffusion import ted  # noqa: E402

K_BOLTZ_EV = 8.617333e-5
TABLE3_PREF = 2e-23  # cm^3, both constants below (C&D Table III)
E_BI_MINUS_EV = 0.93  # K_(Bi)-/B-,I0
E_B2I0_EV = 1.2  # K_(B2I)0, eq 15/17
# De Salvador et al., APL 87, 221902 (2005), doi 10.1063/1.2126128, Fig 3 (PDF p.2, read on the page image
# 2026-12-12, open copy at iris.unict.it): Arrhenius fits r = 10^A exp(-E/kT) of B-cluster dissolution, fast A = 13.2
# +-1.1, E = 3.58 +-0.25 eV; slow A = 17.2 +-0.9, E = 4.83 +-0.20 eV; data 815-1000 C. An O2 anneal (10-20x more
# interstitials) dissolves at the N2 rate, so neither path is interstitial limited.
DESALVADOR = {"fast": (10**13.2, 3.58), "slow": (10**17.2, 4.83)}
HOFKER_M_TAU = {700: 0.026, 800: 0.39, 900: 0.78, 1000: 5.3}  # section 5 of the report, fitted on Hofker 1e14


def vardiff(c, d_face, dt, dx):
    """Backward Euler, dC/dt = d/dx(D dC/dx), D given on the n-1 faces, zero flux ends."""
    n = c.size
    r = d_face * dt / dx**2
    lo = np.zeros(n)
    up = np.zeros(n)
    lo[1:] = -r
    up[:-1] = -r
    di = 1.0 - lo - up
    cp = np.empty(n)
    dp = np.empty(n)
    cp[0] = up[0] / di[0]
    dp[0] = c[0] / di[0]
    for i in range(1, n):
        m = di[i] - lo[i] * cp[i - 1]
        cp[i] = up[i] / m
        dp[i] = (c[i] - lo[i] * dp[i - 1]) / m
    x = np.empty(n)
    x[-1] = dp[-1]
    for i in range(n - 2, -1, -1):
        x[i] = dp[i] - cp[i] * x[i + 1]
    return x


def partition(mob, imm, a_coef, ni):
    """Split non-B3I boron mob into substitutional C_s and boron held in (B2I)0 (2 B each): C_s + 2 A C_s^2 (p/ni)^2 = mob."""  # noqa: E501
    lo, hi = np.zeros_like(mob), mob.copy()
    for _ in range(60):
        cs = 0.5 * (lo + hi)
        acc = cs + imm / 3.0
        p = 0.5 * acc + np.sqrt(0.25 * acc**2 + ni**2)
        g = cs + 2.0 * a_coef * cs**2 * (p / ni) ** 2 - mob
        lo, hi = np.where(g < 0, cs, lo), np.where(g < 0, hi, cs)
    cs = 0.5 * (lo + hi)
    acc = cs + imm / 3.0
    p = 0.5 * acc + np.sqrt(0.25 * acc**2 + ni**2)
    return cs, p


def anneal(
    x_um,
    c0,
    temp_c,
    time_s,
    rp_cm,
    dose,
    r=2.0,
    ci0=1.0,
    extrinsic=False,
    m_tau=1.0,
    b2i=True,
    n_steps=2000,
    diss=None,
    release=False,
    burst_s=0.0,
    burst_frac=1.0,
    burst_r=None,
):
    t_k = temp_c + 273.15
    kt = K_BOLTZ_EV * t_k
    dx = (x_um[1] - x_um[0]) * 1e-4
    s_box = ted.supersaturation(temp_c)
    tau0 = ted.tau_enhanced_s(temp_c, rp_cm, dose) * m_tau
    drain = dose / tau0
    k = cl.cluster_constants(temp_c, "icf")
    ni = dv.ni_intrinsic(temp_c)
    k1 = TABLE3_PREF * math.exp(E_BI_MINUS_EV / kt)
    k2 = TABLE3_PREF * math.exp(E_B2I0_EV / kt)
    imm = np.zeros_like(c0)
    mob = c0.copy()
    store = dose
    ipk = int(np.argmax(c0))
    held_pk = 0.0
    if burst_s > 0.0:
        # initial burst: before {311} form, free interstitials ~ burst_frac * the implanted profile ("+1"), no diffusion
        ci_x = burst_frac * c0
        a, b = cl._rates(k, ci_x)
        y = imm.copy()
        for _ in range(50):
            dtb = burst_s / 50
            prev = y.copy()
            for _ in range(60):
                f = y - prev - dtb * (3.0 * a * (c0 - y) ** 3 - b * y)
                fp = 1.0 + dtb * (9.0 * a * (c0 - y) ** 2 + b)
                y = np.clip(y - f / fp, 0.0, c0)
        imm, mob = y, c0 - y
        store -= (r if burst_r is None else burst_r) * float(np.sum(imm)) * dx
        store = max(store, 0.0)
    t_now = 0.0
    for t1 in cl._time_edges(time_s, tau0, n_steps)[1:]:
        dt = t1 - t_now
        if dt <= 0:
            continue
        on = store > 0.0
        s = s_box if on else 1.0
        a, b = cl._rates(k, s * k["ci_star"])
        if diss:
            nu0, ea = DESALVADOR[diss]
            b = b + nu0 * math.exp(-ea / kt)
        y = imm.copy()
        ct = mob + imm
        for _ in range(40):
            f = y - imm - dt * (3.0 * a * (ct - y) ** 3 - b * y)
            fp = 1.0 + dt * (9.0 * a * (ct - y) ** 2 + b)
            y_new = np.clip(y - f / fp, 0.0, ct)
            done = np.max(np.abs(y_new - y)) <= 1e-9 * max(float(ct.max()), 1.0)
            y = y_new
            if done:
                break
        d_cl = float(np.sum(y - imm)) * dx
        imm, mob = y, ct - y
        if on or release:
            store -= r * d_cl
        a_coef = k1 * k2 * ci0 * s * k["ci_star"] if b2i else 0.0
        cs, p = partition(mob, imm, a_coef, ni)
        held = mob - cs
        held_pk = max(held_pk, float(held[ipk] / max(mob[ipk] + imm[ipk], 1.0)))
        t_on = min(dt, store / drain) if store > 0.0 else 0.0
        store = max(store, 0.0)
        for d_scale, tt in ((s_box, t_on), (1.0, dt - t_on)):
            if tt <= 0:
                continue
            dfac = p / ni if extrinsic else np.ones_like(p)
            dface = k["d_b"] * d_scale * 0.5 * (dfac[1:] + dfac[:-1])
            cs = vardiff(cs, dface, tt, dx)
        store = max(store - drain * t_on, 0.0)
        mob = cs + held
        t_now = t1
    c1 = mob + imm
    return c1, {"immobile_b3i": float(imm.sum() / c1.sum()), "b2i_held_last": held_pk}


def run_cd(args):
    print(f"== C&D replotted SIMS, ci0 {args.ci0} extrinsic {args.extrinsic} calib {args.calib} b2i {not args.no_b2i}")
    errs, perr = [], []
    for name, case in cd.D.items():
        c0 = cd.start_profile(case["as_impl"])
        rp = rt.range_statistics("boron", float(case["energy_kev"]))[0] * 1e-4
        m = HOFKER_M_TAU[case["temp_c"]] if args.calib == "tau" else 1.0
        c1, info = anneal(
            cd.XU,
            c0,
            case["temp_c"],
            float(case["time_s"]),
            rp,
            float(case["dose_cm2"]),
            r=args.r,
            ci0=args.ci0,
            extrinsic=args.extrinsic,
            m_tau=m,
            b2i=not args.no_b2i,
            diss=args.diss,
            release=args.release,
            burst_s=args.burst,
            burst_frac=args.burst_frac,
            burst_r=args.burst_r,
        )
        meas = case["annealed"]
        d = {lv: cd.depth_at(c1, v) for lv, v in cd.LEVELS.items()}
        pk = c1.max() / c0.max()
        for lv in ("d1e18", "d1e17"):
            errs.append(d[lv] - meas[lv])
        perr.append(pk - meas["peak"])
        print(
            f"{name:6s} 1e18 {d['d1e18']:.3f}/{meas['d1e18']:.3f}  1e17 {d['d1e17']:.3f}/{meas['d1e17']:.3f}  "
            f"peak {pk:.2f}/{meas['peak']:.2f}  B3I {info['immobile_b3i']:.2f}  B2I {info['b2i_held_last']:.2f}"
        )
    e, pe = np.array(errs), np.array(perr)
    print(
        f"   tail error mean {e.mean():+.3f} rms {np.sqrt((e**2).mean()):.3f} um;  peak error mean {pe.mean():+.2f} "
        f"rms {np.sqrt((pe**2).mean()):.2f}"
    )


def run_hofker(args):
    feats = yaml.safe_load((HERE / "hofker_features.yaml").read_text())
    print(f"== Hofker 1e15 35 min, ci0 {args.ci0} extrinsic {args.extrinsic} calib {args.calib}")
    proto.INIT = "hofker"
    xu = proto.X * 1e4
    rp = rt.range_statistics("boron", 70.0)[0] * 1e-4
    for dose, fig in ((1e14, "fig6_1_dose_1e14"), (1e15, "fig6_2_dose_1e15")):
        c0 = proto.initial_profile(dose)
        base = feats[fig]["none"]
        for temp in (700, 800, 900, 1000):
            meas = feats[fig][temp]
            m = HOFKER_M_TAU[temp] if args.calib == "tau" else 1.0
            c1, info = anneal(
                xu,
                c0,
                temp,
                2100.0,
                rp,
                dose,
                r=args.r,
                ci0=args.ci0,
                extrinsic=args.extrinsic,
                m_tau=m,
                b2i=not args.no_b2i,
                diss=args.diss,
                release=args.release,
                burst_s=args.burst,
                burst_frac=args.burst_frac,
                burst_r=args.burst_r,
            )
            sh = [cd_depth(xu, c1, v) - cd_depth(xu, c0, v) for v in (1e18, 3e17, 1.2e17)]
            ms = [meas[k] - base[k] for k in ("d1e18", "d3e17", "d1_2e17")]
            pk = f" peak {c1.max() / c0.max():.2f}/{meas['peak']:.2f}" if "peak" in meas else ""
            print(
                f"{dose:.0e} {temp} 35min shifts {sh[0]:.3f}/{ms[0]:.3f} {sh[1]:.3f}/{ms[1]:.3f} {sh[2]:.3f}/{ms[2]:.3f}"  # noqa: E501
                f"{pk}  B3I {info['immobile_b3i']:.2f} B2I {info['b2i_held_last']:.2f}"
            )


def run_long(args):
    feats = yaml.safe_load((HERE / "hofker_features.yaml").read_text())["fig6_8_dose_1e15_800C"]
    proto.INIT = "hofker"
    xu = proto.X * 1e4
    rp = rt.range_statistics("boron", 70.0)[0] * 1e-4
    c0 = proto.initial_profile(1e15)
    m = HOFKER_M_TAU[800] if args.calib == "tau" else 1.0
    for ts in (2100.0, 75600.0):
        c1, info = anneal(
            xu,
            c0,
            800,
            ts,
            rp,
            1e15,
            r=args.r,
            ci0=args.ci0,
            extrinsic=args.extrinsic,
            m_tau=m,
            b2i=not args.no_b2i,
            diss=args.diss,
            release=args.release,
            n_steps=3000,
        )
        meas, base = feats[ts], feats["none"]
        sh = [cd_depth(xu, c1, v) - cd_depth(xu, c0, v) for v in (1e18, 3e17, 1.2e17)]
        ms = [meas[k] - base[k] for k in ("d1e18", "d3e17", "d1_2e17")]
        print(
            f"1e15 800 {ts / 3600:5.2f} h shifts {sh[0]:.3f}/{ms[0]:.3f} {sh[1]:.3f}/{ms[1]:.3f} {sh[2]:.3f}/{ms[2]:.3f}"  # noqa: E501
            f" peak {c1.max() / c0.max():.2f}/{meas['peak']:.2f}  B3I {info['immobile_b3i']:.2f}"
        )


def cd_depth(xu, c, level):
    i = np.where(c >= level)[0]
    if i.size == 0:
        return float("nan")
    j = i[-1]
    if j + 1 >= c.size:
        return float(xu[j])
    f = (np.log10(c[j]) - np.log10(level)) / (np.log10(c[j]) - np.log10(c[j + 1]))
    return float(xu[j] + f * (xu[j + 1] - xu[j]))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ci0", type=float, default=1.0)
    ap.add_argument("--r", type=float, default=2.0)
    ap.add_argument("--extrinsic", action="store_true")
    ap.add_argument("--calib", choices=["tau"])
    ap.add_argument("--no-b2i", action="store_true")
    ap.add_argument("--hofker", action="store_true")
    ap.add_argument("--diss", choices=["fast", "slow"])
    ap.add_argument("--release", action="store_true")
    ap.add_argument("--burst", type=float, default=0.0, help="initial burst duration, s")
    ap.add_argument("--burst-frac", type=float, default=1.0)
    ap.add_argument("--burst-r", type=float)
    a = ap.parse_args()
    (run_hofker if a.hofker else run_cd)(a)
    if a.hofker:
        run_long(a)
