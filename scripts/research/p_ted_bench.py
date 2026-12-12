"""Phosphorus TED bench (Dec 12): what each candidate cause does to every Giles 1991 phosphorus case.
usage: python3 -I scripts/research/p_ted_bench.py <tcad-plan>/research/1212 [--only history,series,dose,boron]
Metric: budget multiplier m (S fixed, budget Q L / D_I C_I* times m) that puts the model x_j on the measured one;
m = 1 means the set is right for that case. Profiles start from the measured as-implanted curve of the same figure."""

import argparse
import math
import sys
import warnings
from pathlib import Path

import numpy as np

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
import p_ted_lib as P  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("data")
ap.add_argument("--only", default="history,series,dose")
ap.add_argument("--sets", default="icf,cowern1999,giles91")
a = ap.parse_args()
D = P.load(a.data)
only = set(a.only.split(","))
L150, L100 = P.rp_cm("phosphorus", 150), P.rp_cm("phosphorus", 100)


def target(name, thr, reads=(0, 1)):
    pair = tuple(D[name][i] if i in reads else None for i in (0, 1))
    return P.xj_reads(pair, thr)


def fmt_m(mm):
    m, note = mm
    return f"{note}{m:.3g}"


if "history" in only:
    print("## Thermal history: needed m per schedule (x_j at 1e17; furnace cases 150 keV 7e13)")
    cases = [
        ("F1 as", "F1 800C 75min", 800, 4500, "furnace"),
        ("F3 as", "F3 800C 75min", 800, 4500, "furnace"),
        ("F1 as", "F1 900C 30min", 900, 1800, "furnace"),
        ("F3 as", "F3 RTA 1020C 10s", 1020, 10, "rta"),
    ]
    for c0n, c1n, T, t, kind in cases:
        c0 = P.start_profile(D[c0n])
        x0 = P.xj(np.c_[P.X, c0], 1e17)
        x1, sp = target(c1n, 1e17)
        print(f"\n{c1n}: x_j as-implanted {x0:.3f} um, annealed {x1:.3f} +- {sp:.3f} um (two reads)")
        if kind == "furnace":
            scheds = [("isothermal", P.isothermal(T, t))]
            for st in (10, 20, 30):
                for push in (10, 5):
                    scheds.append((f"750 C {st} min + push {push} C/min", P.furnace(T, t, 750, st * 60, push)))
        else:
            scheds = [("isothermal", P.isothermal(T, t))]
            for r in (200, 100, 50):
                scheds.append((f"ramp {r} C/s from 500 C, cool same", P.rta(T, t, r, 500)))
        for label, sc in scheds:
            out = []
            for sn in a.sets.split(","):
                out.append(f"{sn} {fmt_m(P.needed_m(c0, 'phosphorus', sc, P.SETS[sn], L150, 7e13, 1e17, x1))}")
            print(f"  {label:38s} " + " | ".join(out), flush=True)


def needed_E(c0, T, t, thr, tgt, L, Q, lo=1.0, hi=3e5):
    """Constant S over the whole time t (no store limit) that puts x_j(thr) at tgt; returns E = (S - 1) t."""

    def err(s):
        st = P.TedSet("const", lambda T_, v=s: v, P.dic_icf)
        st.tau = lambda *_: math.inf
        x, _ = P.model_xj(c0, "phosphorus", P.isothermal(T, t), st, L, Q, thr)
        return (x or 0.0) - tgt

    if err(lo) > 0:
        return 0.0
    for _ in range(30):
        mid = math.sqrt(lo * hi)
        if err(mid) > 0:
            hi = mid
        else:
            lo = mid
    s = math.sqrt(lo * hi)
    return (s - 1.0) * t


if "series" in only:
    print("\n## 800 C time series, 100 keV 5e13 (Fig 2 b/e from read 2; Fig 15 markers from both reads)")
    print("E(t) = integral of (S - 1) dt the data need; S_avg over each interval; model columns for comparison")
    c0 = P.start_profile((None, D["F2 as"][1]))
    c15 = P.start_profile(D["F15 as"])
    for thr in (3e17, 5e17):
        rows = [
            ("15 s (F2 b, r2)", c0, 15, target("F2 RTA 15s", thr, (1,))[0]),
            ("60 s (F15, both)", c15, 60, target("F15 RTA 60s", thr)[0]),
            ("300 s (F15, both)", c15, 300, target("F15 RTA 300s", thr)[0]),
            ("furnace (F2 e, r2; complete per p.3)", c0, 4500, target("F2 furnace", thr, (1,))[0]),
        ]
        print(f"\nthreshold {thr:.0e}")
        prevE, prevt = 0.0, 0.0
        for lab, cc, t, tg in rows:
            E = needed_E(cc, 800, t, thr, tg, L100, 5e13)
            sa = (E - prevE) / (t - prevt) + 1 if t > prevt else float("nan")
            print(f"  {lab:38s} x_j {tg:.3f} um  E {E:.3g} s  S_avg since last {sa:.3g}")
            prevE, prevt = E, t
        for sn in a.sets.split(","):
            s = P.SETS[sn]
            tau = s.tau(800, L100, 5e13)
            print(f"  model {sn}: S {s.S(800):.3g}, tau {tau:.3g} s, E_total {(s.S(800) - 1) * tau:.3g} s")

if "dose" in only:
    print("\n## Dose series at 800 C (Fig 4 as-implanted, Fig 5 annealed; all rescaled to 7e13 in the paper)")
    print("Run on the rescaled curves with intrinsic D (linear), the store from the real dose; x_j at 1e17 rescaled")
    for d, Q in (("2e13", 2e13), ("7e13", 7e13), ("1.2e14", 1.2e14)):
        c0 = P.start_profile(D[f"F4 {d}"])
        x0 = P.xj(np.c_[P.X, c0], 1e17)
        x1, sp = target(f"F5 {d}", 1e17)
        out = [
            f"{sn} {fmt_m(P.needed_m(c0, 'phosphorus', P.isothermal(800, 4500), P.SETS[sn], L150, Q, 1e17, x1))}"
            for sn in a.sets.split(",")
        ]
        print(f"  dose {d:7s} x_j {x0:.3f} -> {x1:.3f} +- {sp:.3f} um  needs " + " | ".join(out), flush=True)
