"""Why the cluster module's peaks fail: published cluster forms tested together on peaks, tails, 700 C and 21 h.

Research script (Dec 12, thread lt6yh3), not the module. Builds on bic_charged_b2i.anneal (same box TED, same C&D B3I
kinetics, same optional (B2I)0 and De Salvador dissolution) and adds one published form it lacks:

INITIAL CLUSTERING AT IMPLANT ("ic"). Mirabella et al., JAP 113, 031101 (2013), Sec. III.D (text extraction of the open
copy, not a page image; unverified wording): B-interstitial clusters "form only in the region of high B concentration
and high I supersaturation during implantation" and "nucleate starting from an immobile precursor (BI2) during
implantation or at the very early stages of annealing"; Fig. 14 caption: "an immobile, non-active part, and a
diffusing part, with a concentration threshold at 3 x 10^18 B/cm3" (25 keV, 2e14, 800 C). Stolk et al., JAP 81, 6031
(1997), PDF p.19 eq 22 (page image read): a quasisolubility [B_s] = 1/(tau k_f [I]) during TED.
Here: at t = 0 the boron above a threshold c_th (cm^-3) becomes an immobile pool P, P = max(c0 - c_th, 0) * ic_frac;
r_ic interstitials per boron in P come out of the {311} store (BI2 precursor: 2). P dissolves first order with a De
Salvador path (ic_diss fast/slow/none); dissolved boron becomes mobile; with ic_release its r_ic interstitials return
to the store (which turns the box supersaturation back on: an upper bound, see the cluster module report).

Cases: the 8 C&D replotted SIMS cases (tails at 1e18 and 1e17, peak) and Hofker 1e15 (700-1000 C, 35 min; 800 C 21 h).
Base TED calibrated on Hofker 1e14 (tau multiplier), as in the module report.
Run: python3 -I scripts/research/bic_peaks.py --cth 3e18 [--ric 2] [--ic-diss slow] [--no-b3i] [--no-b2i]
"""

import argparse
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "src"))
sys.path.insert(0, str(HERE))
import bic_cd2001_check as cd  # noqa: E402
import bic_charged_b2i as cb  # noqa: E402
import bic_prototype as proto  # noqa: E402
import yaml  # noqa: E402

from implant_diffusion import clusters as cl  # noqa: E402
from implant_diffusion import diffusivity as dv  # noqa: E402
from implant_diffusion import range_tables as rt  # noqa: E402
from implant_diffusion import ted  # noqa: E402

# Boron solid solubility, cm^-3. 800, 900 C: tcad-plan constants.csv imp.sol.athena.B.800C / .900C (VERIFIED, Athena
# default table, tool default not a primary measurement); 1000 C: log-Arrhenius interpolation between the 900 and 1100 C
# rows (1.19e20); 700 C: log-Arrhenius extrapolation of 800-900 C (1.5e19). De Salvador 2005 p.1 (page image read):
# "about 4e19 at 815 C", consistent.
B_SOL = {700: 1.5e19, 800: 3.45e19, 900: 6.76e19, 1000: 1.19e20}


def anneal(
    x_um,
    c0,
    temp_c,
    time_s,
    rp_cm,
    dose,
    r=2.0,
    m_tau=1.0,
    b2i=True,
    b3i=True,
    diss="slow",
    n_steps=2000,
    cth=None,
    ic_frac=1.0,
    r_ic=2.0,
    ic_diss=None,
    ic_release=False,
    ic_loga=None,
    ic_ea=None,
    r_rel=0.0,
    split=False,
):
    t_k = temp_c + 273.15
    kt = cb.K_BOLTZ_EV * t_k
    dx = (x_um[1] - x_um[0]) * 1e-4
    s_box = ted.supersaturation(temp_c)
    tau0 = ted.tau_enhanced_s(temp_c, rp_cm, dose) * m_tau
    drain = dose / tau0
    k = cl.cluster_constants(temp_c, "icf")
    ni = dv.ni_intrinsic(temp_c)
    k1 = cb.TABLE3_PREF * math.exp(cb.E_BI_MINUS_EV / kt)
    k2 = cb.TABLE3_PREF * math.exp(cb.E_B2I0_EV / kt)
    imm = np.zeros_like(c0)
    store = dose
    pool = np.zeros_like(c0)
    if cth is not None:
        pool = np.maximum(c0 - cth, 0.0) * ic_frac
        store = max(store - r_ic * float(pool.sum()) * dx, 0.0)
    mob = c0 - pool
    # De Salvador 2005 p.2 (page image read): the slow component is the clustered boron above the solubility limit
    # (20 % and 80 % in their samples 2, 3); p.3: the fast path emits B and I ("moderate supersaturation (10 at
    # maximum)"), the slow path shows no supersaturation. split=True: pool above B_SOL dissolves slow and releases
    # nothing; pool below it dissolves fast and releases r_rel interstitials per boron.
    pool_slow = np.zeros_like(c0)
    if split and cth is not None:
        pool_slow = np.minimum(pool, np.maximum(c0 - B_SOL[temp_c], 0.0))
        pool = pool - pool_slow
        k_fast = cb.DESALVADOR["fast"][0] * math.exp(-cb.DESALVADOR["fast"][1] / kt)
        k_slow = cb.DESALVADOR["slow"][0] * math.exp(-cb.DESALVADOR["slow"][1] / kt)
    k_ic = 0.0
    if ic_diss:
        nu0, ea = cb.DESALVADOR[ic_diss]
        if ic_loga is not None:
            nu0 = 10.0**ic_loga
        if ic_ea is not None:
            ea = ic_ea
        k_ic = nu0 * math.exp(-ea / kt)
    if split and cth is not None:
        k_ic = k_fast
    dici = ted.interstitial_diffusivity(temp_c) * ted.equilibrium_interstitials(temp_c)
    x_cm = x_um * 1e-4
    s_rel_log = []
    t_now = 0.0
    edges = cl._time_edges(time_s, tau0, n_steps)[1:]
    for t1 in edges:
        dt = t1 - t_now
        if dt <= 0:
            continue
        s_rel = 1.0
        if split and cth is not None:
            rs = pool_slow * (1.0 - math.exp(-k_slow * dt))
            pool_slow = pool_slow - rs
            mob = mob + rs
        if k_ic > 0.0:
            rel = pool * (1.0 - math.exp(-k_ic * dt))
            pool = pool - rel
            mob = mob + rel
            if ic_release:
                store += r_ic * float(rel.sum()) * dx
            if r_rel > 0.0 and rel.sum() > 0.0:
                # released interstitials leave through the surface sink: steady state with a source at the pool's mean
                # depth L gives D_I C_I* (S - 1) / L = R (derivation, not a fit), constant S between source and bulk
                l_cm = float((rel * x_cm).sum() / rel.sum())
                rate = r_rel * float(rel.sum()) * dx / dt
                s_rel = 1.0 + rate * l_cm / dici
                s_rel_log.append((dt, s_rel))
        on = store > 0.0
        s = s_box if on else 1.0
        if b3i:
            a, b = cl._rates(k, s * k["ci_star"])
            if diss:
                nu0, ea = cb.DESALVADOR[diss]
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
            if on:
                store -= r * d_cl
        a_coef = k1 * k2 * s * k["ci_star"] if b2i else 0.0
        cs, p = cb.partition(mob, imm + pool, a_coef, ni)
        held = mob - cs
        t_on = min(dt, store / drain) if store > 0.0 else 0.0
        store = max(store, 0.0)
        for d_scale, tt in ((s_box, t_on), (s_rel, dt - t_on)):
            if tt <= 0:
                continue
            dface = np.full(cs.size - 1, k["d_b"] * d_scale)
            cs = cb.vardiff(cs, dface, tt, dx)
        store = max(store - drain * t_on, 0.0)
        mob = cs + held
        t_now = t1
    pool = pool + pool_slow
    c1 = mob + imm + pool
    tw = sum(d for d, _ in s_rel_log)
    s_avg = (sum(d * v for d, v in s_rel_log) / tw) if tw else 1.0
    return c1, {
        "b3i": float(imm.sum() / c1.sum()),
        "pool": float(pool.sum() / c1.sum()),
        "store_left": store / dose,
        "s_rel_avg": s_avg,
        "s_rel_max": max([v for _, v in s_rel_log], default=1.0),
    }


def kw_from(args):
    return dict(
        r=args.r,
        b2i=not args.no_b2i,
        b3i=not args.no_b3i,
        diss=args.diss,
        cth=args.cth,
        ic_frac=args.ic_frac,
        r_ic=args.ric,
        ic_diss=args.ic_diss,
        ic_release=args.ic_release,
        ic_loga=args.ic_loga,
        ic_ea=args.ic_ea,
        r_rel=args.rrel,
        split=args.split,
    )


M_TAU = dict(cb.HOFKER_M_TAU)


def refit_m(args):
    """Recalibrate the base TED duration multiplier per temperature on Hofker 1e14 with THIS variant switched on, so the
    base-model correction and the cluster variant are consistent (same rule as bic_r_by_temperature.py: the mean
    shift over 1e18 / 3e17 / 1.2e17 equals the measured one)."""
    feats = yaml.safe_load((HERE / "hofker_features.yaml").read_text())["fig6_1_dose_1e14"]
    proto.INIT = "hofker"
    xu = proto.X * 1e4
    rp = rt.range_statistics("boron", 70.0)[0] * 1e-4
    c0 = proto.initial_profile(1e14)
    d0 = [cb.cd_depth(xu, c0, v) for v in (1e18, 3e17, 1.2e17)]
    for temp in (700, 800, 900, 1000):
        target = np.mean([feats[temp][k] - feats["none"][k] for k in ("d1e18", "d3e17", "d1_2e17")])

        def g(logm):
            c1, _ = anneal(xu, c0, temp, 2100.0, rp, 1e14, m_tau=10**logm, n_steps=1500, **kw_from(args))
            return np.mean([cb.cd_depth(xu, c1, v) - d for v, d in zip((1e18, 3e17, 1.2e17), d0)]) - target

        lo, hi = -3.0, 2.0
        if g(hi) < 0:
            M_TAU[temp] = 10**hi
            continue
        if g(lo) > 0:
            M_TAU[temp] = 10**lo
            continue
        for _ in range(14):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if g(mid) < 0 else (lo, mid)
        M_TAU[temp] = 10 ** (0.5 * (lo + hi))
    print("refit m_tau on Hofker 1e14: " + ", ".join(f"{t} C {m:.3g}" for t, m in M_TAU.items()))


def run_cd(args, quiet=False):
    errs, perr, rows = [], [], []
    for name, case in cd.D.items():
        c0 = cd.start_profile(case["as_impl"])
        rp = rt.range_statistics("boron", float(case["energy_kev"]))[0] * 1e-4
        m = M_TAU[case["temp_c"]]
        c1, info = anneal(
            cd.XU, c0, case["temp_c"], float(case["time_s"]), rp, float(case["dose_cm2"]), m_tau=m, **kw_from(args)
        )
        meas = case["annealed"]
        d = {lv: cd.depth_at(c1, v) for lv, v in cd.LEVELS.items()}
        pk = c1.max() / c0.max()
        for lv in ("d1e18", "d1e17"):
            errs.append(d[lv] - meas[lv])
        perr.append(pk - meas["peak"])
        rows.append(
            f"{name:6s} 1e18 {d['d1e18']:.3f}/{meas['d1e18']:.3f}  1e17 {d['d1e17']:.3f}/{meas['d1e17']:.3f}  "
            f"peak {pk:.2f}/{meas.get('peak', float('nan')):.2f}  B3I {info['b3i']:.2f} pool {info['pool']:.2f} "
            f"store {info['store_left']:.2f} S_rel max {info['s_rel_max']:.3g}"
        )
    e, pe = np.array(errs), np.array(perr)
    summ = (
        f"C&D 8 cases: tail mean {e.mean():+.3f} rms {np.sqrt((e**2).mean()):.3f} um; peak mean {pe.mean():+.2f} "
        f"rms {np.sqrt((pe**2).mean()):.2f}"
    )
    if not quiet:
        print("\n".join(rows))
    print(summ)
    return float(np.sqrt((e**2).mean())), float(np.sqrt((pe**2).mean()))


def run_hofker(args, quiet=False):
    feats = yaml.safe_load((HERE / "hofker_features.yaml").read_text())
    proto.INIT = "hofker"
    xu = proto.X * 1e4
    rp = rt.range_statistics("boron", 70.0)[0] * 1e-4
    out = []
    c0s = {1e14: proto.initial_profile(1e14), 1e15: proto.initial_profile(1e15)}
    for temp, ts, fig, key in (
        (700, 2100.0, "fig6_1_dose_1e14", 700),
        (800, 2100.0, "fig6_1_dose_1e14", 800),
        (900, 2100.0, "fig6_1_dose_1e14", 900),
        (1000, 2100.0, "fig6_1_dose_1e14", 1000),
        (700, 2100.0, "fig6_2_dose_1e15", 700),
        (800, 2100.0, "fig6_2_dose_1e15", 800),
        (900, 2100.0, "fig6_2_dose_1e15", 900),
        (1000, 2100.0, "fig6_2_dose_1e15", 1000),
        (800, 75600.0, "fig6_8_dose_1e15_800C", 75600),
    ):
        meas, base = feats[fig][key], feats[fig]["none"]
        dose = 1e14 if "1e14" in fig else 1e15
        c0 = c0s[dose]
        c1, info = anneal(xu, c0, temp, ts, rp, dose, m_tau=M_TAU[temp], n_steps=3000, **kw_from(args))
        sh = [cb.cd_depth(xu, c1, v) - cb.cd_depth(xu, c0, v) for v in (1e18, 3e17, 1.2e17)]
        ms = [meas[kk] - base[kk] for kk in ("d1e18", "d3e17", "d1_2e17")]
        pk = c1.max() / c0.max()
        tag = f"{dose:.0e} {temp} {ts / 3600:5.2f} h"
        out.append((tag, sh, ms, pk, meas.get("peak")))
        if not quiet:
            print(
                f"Hofker {tag}: shifts {sh[0]:.3f}/{ms[0]:.3f} {sh[1]:.3f}/{ms[1]:.3f} {sh[2]:.3f}/{ms[2]:.3f} "
                f"peak {pk:.2f}/{meas.get('peak', float('nan')):.2f}  B3I {info['b3i']:.2f} pool {info['pool']:.2f} S_rel avg {info['s_rel_avg']:.3g} max {info['s_rel_max']:.3g}"  # noqa: E501
            )
    return out


def parser():
    ap = argparse.ArgumentParser()
    ap.add_argument("--r", type=float, default=2.0, help="interstitials per B3I-clustered boron (module fit)")
    ap.add_argument("--no-b2i", action="store_true")
    ap.add_argument("--no-b3i", action="store_true")
    ap.add_argument("--diss", choices=["fast", "slow"], default="slow", help="B3I dissolution path added")
    ap.add_argument("--cth", type=float, help="initial clustering threshold, cm^-3 (off if absent)")
    ap.add_argument("--ic-frac", type=float, default=1.0)
    ap.add_argument("--ric", type=float, default=2.0, help="interstitials per boron in the initial pool")
    ap.add_argument("--ic-diss", choices=["fast", "slow"])
    ap.add_argument("--ic-release", action="store_true")
    ap.add_argument("--ic-loga", type=float, help="log10 prefactor (s^-1) of pool dissolution, overrides the path's")
    ap.add_argument("--ic-ea", type=float, help="activation energy (eV) of pool dissolution, overrides the path's")
    ap.add_argument(
        "--rrel", type=float, default=0.0, help="interstitials per dissolved pool boron, steady-state carrier"
    )
    ap.add_argument("--split", action="store_true", help="pool above solubility slow, below it fast (De Salvador)")
    ap.add_argument("--refit", action="store_true", help="recalibrate the base TED multiplier with this variant on")
    ap.add_argument("--quiet", action="store_true")
    return ap


if __name__ == "__main__":
    a = parser().parse_args()
    print("== " + " ".join(sys.argv[1:]))
    if a.refit:
        refit_m(a)
    run_cd(a, a.quiet)
    run_hofker(a)
