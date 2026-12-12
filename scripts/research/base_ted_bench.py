"""Base TED scorecard (Dec 12): every measured dataset the project holds, run with each base TED set.
usage: python3 -I scripts/research/base_ted_bench.py <tcad-plan>/research/1212 [--sets icf,cowern99,budget99]
       [--only hofker1e14,giles,stolk,cowern,hofkerhi,cd,arsenic] [--dset icf|fair1981]
Data: tcad-plan branch claude/measured-data-1211 (research/1212: hofker/, giles/, tedS/, readagree.py, improf.py) and
this repo's scripts/research/cd2001_features.yaml (Chakravarthi-Dunham 2001 replots).
Metrics: Hofker/Giles x_j deviation (%) and shift ratio (model/measured shift, 1 = right); C&D mean tail error at
1e18 and 1e17 (um); Stolk Fig 6 code 1/tau over measured K311; Cowern budget model/measured (convention-corrected)."""

import argparse
import csv
import sys
import warnings
from pathlib import Path

import numpy as np

warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import base_ted_models as M  # noqa: E402

from implant_diffusion import range_tables as rt  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("data")
ap.add_argument("--sets", default="icf,cowern99,budget99")
ap.add_argument("--only", default="cowern,stolk,hofker1e14,giles,hofkerhi,cd,arsenic")
ap.add_argument("--cth", type=float, default=3e18, help="boron held immobile above this (hofkerhi, cd)")
ap.add_argument("--rp-proxy-um", type=float, default=None, help="L for Cowern/Stolk (default P 40 keV R_p)")
ap.add_argument("--ramp", default=None, help="rate_C_per_min,start_C: heat-up (and cool-down) on furnace anneals")
ap.add_argument("--out", default=None, help="csv of every row")
a = ap.parse_args()
sys.path.insert(0, a.data)
import improf as I  # noqa: E402
from readagree import load, xj  # noqa: E402

only = set(a.only.split(","))
L40 = (a.rp_proxy_um or rt.range_statistics("phosphorus", 40.0)[0]) * 1e-4
cow = M.load_cowern(a.data)
s0, A, b800, sd = M.fit_cowern(cow, L40)
SETS = M.make_sets(s0, A)
use = [SETS[k] for k in a.sets.split(",")]
ROWS = []


def row(*r):
    ROWS.append(r)
    print(" | ".join(str(x) for x in r), flush=True)


print(
    f"cowern99 fit: S0 {s0:.4g}, A {A:.4g} cm^-1 s^-1 (sd of ln S0 over plateau points {sd:.2f}); "
    f"L proxy {L40 * 1e4:.4f} um"
)
if "cowern" in only:
    for T, (t, s) in cow.items():
        t0 = np.r_[0.0, t[:-1]]
        meas = float(np.sum((s - 1) * (t - t0)))
        for st in use:
            tau = st.tau(T, L40, 2e13)
            on = np.clip(np.minimum(t, tau) - t0, 0, None)
            row(
                "cowern",
                f"{T:.0f}C",
                st.name,
                f"window 0-{t[-1]:.3g} s",
                f"budget model/meas {np.sum((st.S(T) - 1) * on) / meas:.2f}",
                f"S {st.S(T):.3g} tau {tau:.3g} s",
            )

if "stolk" in only:
    pts = [
        x
        for x in csv.DictReader(open(Path(a.data) / "tedS" / "tedS-r1.csv"))
        if x["paper"] == "stolk1997" and x["fig"] == "6" and x["kind"] == "point"
    ]
    xs = np.array([float(x["x"]) for x in pts])
    ks = np.array([float(x["y"]) for x in pts])
    ea = -np.polyfit(xs * 1e-4, np.log(ks), 1)[0] * 8.617e-5
    for st in use:
        r = [1.0 / st.tau(1e4 / x - 273.15, L40, 5e13) / k for x, k in zip(xs, ks)]
        ts = [1e4 / x - 273.15 for x in xs]
        eam = -np.polyfit(xs * 1e-4, np.log([1.0 / st.tau(T, L40, 5e13) for T in ts]), 1)[0] * 8.617e-5
        row(
            "stolk",
            "Fig 6 K311",
            st.name,
            "1/tau over measured " + " ".join(f"{T:.0f}C:{v:.2f}" for T, v in zip(ts, r)),
            f"Ea model {eam:.2f} eV, points {ea:.2f} (printed 3.8+-0.2); K311 is an exponential rate, a linear-drain "
            "box matches it at (1/tau)/K = 0.50 (same mean store) to 0.63 (same 1/e time)",
        )


def hcase(tag, A_, B_, k0, k, species, energy, dose, Tc, t_s, thr, conc=False, cth=None):
    p0, p1 = I.merged(A_, B_, k0), I.merged(A_, B_, k)
    c0 = I.extend(p0)
    x0 = xj(np.c_[I.X, c0], thr)
    x1 = xj(p1, thr)
    if not x0 or not x1:
        return
    L = rt.range_statistics(species, energy)[0] * 1e-4
    for st in use:
        try:
            if a.ramp and t_s > 600:
                r_, s_ = (float(v) for v in a.ramp.split(","))
                teq, fpre = M.ramp_equivalent_time(species, Tc, t_s, st, L, dose, r_, s_)
                c, info = M.anneal_set(
                    I.X, c0, species, Tc, teq, M.Set("none", lambda T: 1.0, M.dic_icf), L, dose, immobile_above=cth
                )
                info["tau_s"] = st.tau(Tc, L, dose)
                info["teq"] = teq
            else:
                c, info = M.anneal_set(
                    I.X, c0, species, Tc, t_s, st, L, dose, concentration_dependent=conc, immobile_above=cth
                )
            xm = xj(np.c_[I.X, np.maximum(c, 1e-30)], thr)
            sr = f"{(xm - x0) / (x1 - x0):.2f}" if x1 - x0 > 0.005 else "n/a"
            row(
                tag,
                "|".join(k),
                st.name,
                f"xj dev {100 * (xm / x1 - 1):+.1f} %",
                f"shift ratio {sr}",
                f"tau {info['tau_s']:.3g} s, t(eq) {info.get('teq', t_s):.3g} s",
            )
        except Exception as e:  # noqa: BLE001
            row(tag, "|".join(k), st.name, f"refused {type(e).__name__}: {str(e)[:80]}")


if "hofker1e14" in only or "hofkerhi" in only:
    H = [load(f"{a.data}/hofker/hofkerA-r1.csv", "h"), load(f"{a.data}/hofker/hofkerA-r2.csv", "h")]
    HB = [load(f"{a.data}/hofker/hofkerB-r1.csv", "h"), load(f"{a.data}/hofker/hofkerB-r2.csv", "h")]
    D = {"6.1": 1e14, "6.2": 1e15, "6.3": 1e16, "6.4": 1e14, "6.5": 1e14}
    for k in sorted(H[0]):
        if k[2] == "none" or k[0] not in D:
            continue
        lo = D[k[0]] == 1e14
        if (lo and "hofker1e14" not in only) or (not lo and "hofkerhi" not in only):
            continue
        n = int(k[2][0])
        hcase(
            "hofker" if lo else f"hofkerhi cth {a.cth:.0e}",
            *H,
            (k[0], "", "none"),
            k,
            "boron",
            70,
            D[k[0]],
            float(k[1]),
            n * 35 * 60,
            3e17,
            cth=None if lo else a.cth,
        )
    if "hofkerhi" in only:
        for k in sorted(HB[0]):
            if k[0] not in ("6.7", "6.8") or k[2] == "none":
                continue
            k0 = (k[0], "", "none")
            dose = 1e16 if k[0] == "6.7" else 1e15
            t = 21 * 3600 if k[2] == "21h" else int(k[2][0]) * 35 * 60
            if k0 in HB[0]:
                hcase(f"hofkerhi cth {a.cth:.0e}", *HB, k0, k, "boron", 70, dose, float(k[1]), t, 3e17, cth=a.cth)

if "giles" in only:
    G = [load(f"{a.data}/giles/giles-r1.csv", "g"), load(f"{a.data}/giles/giles-r2.csv", "g")]
    for conc in (False, True):
        for k in G[0]:
            if k[4] == "none" or not k[3]:
                continue
            k0 = next((j for j in G[0] if j[0] == k[0] and j[4] == "none" and j[1] == k[1]), None)
            if not k0 or k not in G[1] or k0 not in G[1]:
                continue
            e = 100 if k[0] == "2" else 150
            hcase(
                "giles" + (" D(C)" if conc else ""),
                *G,
                k0,
                k,
                "phosphorus",
                e,
                float(k[1]),
                float(k[2]),
                float(k[3]),
                1e17,
                conc=conc,
            )

if "cd" in only:
    import bic_cd2001_check as cd  # noqa: E402

    for name, case in cd.D.items():
        c0 = cd.start_profile(case["as_impl"])
        L = rt.range_statistics("boron", float(case["energy_kev"]))[0] * 1e-4
        for st in use:
            c, info = M.anneal_set(
                cd.XU,
                c0,
                "boron",
                float(case["temp_c"]),
                float(case["time_s"]),
                st,
                L,
                float(case["dose_cm2"]),
                immobile_above=a.cth,
            )
            errs = {
                k: cd.depth_at(c, cd.LEVELS[k]) - case["annealed"][k]
                for k in ("d1e18", "d1e17")
                if case["annealed"].get(k)
            }
            row(
                "cd",
                f"{name} {case['label']}",
                st.name,
                f"tail err 1e18 {errs.get('d1e18', float('nan')):+.3f} 1e17 {errs.get('d1e17', float('nan')):+.3f} um",
                f"mean {np.mean(list(errs.values())):+.3f}",
                f"peak {c.max() / c0.max():.2f}/{case['annealed']['peak']:.2f}, tau {info['tau_s']:.3g} s",
            )

if "arsenic" in only:
    from implant_diffusion import profiles as PR  # noqa: E402

    T, t, Q, E = 1000.0, 3600.0, 5e15, 50.0
    rp, drp = rt.range_statistics("arsenic", E)[:2]
    x = np.linspace(0, 0.8, 801)
    c0 = PR.gaussian_profile(x, Q, rp, drp)
    meas = {1e20: 0.254, 5e19: 0.3005, 2e19: 0.325, 1e19: 0.336}  # measured-data-report 5e (two reads)
    for st in use:
        # Amorphizing implant: the "+1" store is not the whole dose. a/c depth from a Gaussian damage proxy (local
        # dose Q g(x)/g(R_p) reaches the eq 8.34 threshold), store = ions beyond it, or a 1e14 EOR order (assumed).
        from implant_diffusion.damage import amorphization_dose_cm2
        from implant_diffusion.ted_anneal import _NSN_100KEV

        qth = amorphization_dose_cm2(_NSN_100KEV["arsenic"])
        xac = rp + drp * np.sqrt(2 * np.log(Q / qth))
        beyond = Q * 0.5 * __import__("math").erfc((xac - rp) / (drp * np.sqrt(2)))
        variants = (
            ("R_p, dose", {"L_cm": rp * 1e-4, "Q_cm2": Q}),
            (f"a/c {xac:.3f} um, ions beyond {beyond:.2g}", {"L_cm": xac * 1e-4, "Q_cm2": beyond}),
            (f"a/c {xac:.3f} um, EOR 1e14 (assumed)", {"L_cm": xac * 1e-4, "Q_cm2": 1e14}),
        )
        for label, kw in variants:
            c, info = M.anneal_set(x, c0, "arsenic", T, t, st, concentration_dependent=True, **kw)
            dev = []
            for lev, xm in meas.items():
                i = np.where(c < lev)[0]
                i = i[i > np.argmax(c)][0]
                dev.append(100 * (x[i] / xm - 1))
            row(
                "arsenic",
                "Fair 7.23 1000C 60min",
                st.name,
                label,
                "depth dev % " + " ".join(f"{d:+.0f}" for d in dev),
                f"tau {info['tau_s']:.3g} s",
            )

if a.out:
    with open(a.out, "w", newline="") as f:
        csv.writer(f).writerows(ROWS)
