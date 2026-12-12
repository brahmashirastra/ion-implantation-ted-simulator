"""Budget multiplier m each case needs (icf plateau S, tau x m), bisected so the case's metric is zero.
Hofker/Giles: x_j at threshold; C&D: mean tail error at 1e18/1e17 with boron above 3e18 immobile (cluster-peaks).
usage: python3 -I scripts/research/base_ted_needed.py <tcad-plan>/research/1212"""

import math
import sys
import warnings
from pathlib import Path

import numpy as np

warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import base_ted_models as M  # noqa: E402

from implant_diffusion import range_tables as rt  # noqa: E402
from implant_diffusion import ted  # noqa: E402

data = sys.argv[1]
sys.path.insert(0, data)
import bic_cd2001_check as cd  # noqa: E402
import improf as I  # noqa: E402
from readagree import load, xj  # noqa: E402


class Scaled(M.Set):
    def __init__(s, m):
        super().__init__(f"icf x{m:.3g}", ted.supersaturation, lambda T: M.dic_icf(T) / s.m)
        s.m = m


def bisect(err, lo=0.02, hi=50.0):
    el, eh = err(lo), err(hi)
    if el > 0:
        return lo, "<="
    if eh < 0:
        return hi, ">="
    for _ in range(14):
        mid = math.sqrt(lo * hi)
        if err(mid) > 0:
            hi = mid
        else:
            lo = mid
    return math.sqrt(lo * hi), ""


def hof(A_, B_, k0, k, sp, e, dose, T, t, thr, conc=False):
    p0, p1 = I.merged(A_, B_, k0), I.merged(A_, B_, k)
    c0 = I.extend(p0)
    x1 = xj(p1, thr)
    if not x1 or not xj(np.c_[I.X, c0], thr):
        return
    L = rt.range_statistics(sp, e)[0] * 1e-4

    def err(m):
        c, _ = M.anneal_set(I.X, c0, sp, T, t, Scaled(m), L, dose, concentration_dependent=conc, n_steps=300)
        x = xj(np.c_[I.X, np.maximum(c, 1e-30)], thr)
        return 1.0 if x is None else x - x1

    m, note = bisect(err)
    print(
        f"{sp:10s} {e:4.0f} keV {dose:.0e} {T:5.0f} C {t:7.0f} s  R_p {L * 1e4:.3f} um  needs m = {note}{m:.3g}",
        flush=True,
    )


H = [load(f"{data}/hofker/hofkerA-r1.csv", "h"), load(f"{data}/hofker/hofkerA-r2.csv", "h")]
for k in sorted(H[0]):
    if k[0] in ("6.1", "6.4") and k[2] == "1x35" and float(k[1]) <= 900:
        hof(*H, (k[0], "", "none"), k, "boron", 70, 1e14, float(k[1]), 2100, 3e17)
G = [load(f"{data}/giles/giles-r1.csv", "g"), load(f"{data}/giles/giles-r2.csv", "g")]
for k in G[0]:
    if k[4] == "none" or not k[3]:
        continue
    k0 = next((j for j in G[0] if j[0] == k[0] and j[4] == "none" and j[1] == k[1]), None)
    if not k0 or k not in G[1] or k0 not in G[1]:
        continue
    hof(*G, k0, k, "phosphorus", 100 if k[0] == "2" else 150, float(k[1]), float(k[2]), float(k[3]), 1e17, conc=True)
for name, case in cd.D.items():
    c0 = cd.start_profile(case["as_impl"])
    L = rt.range_statistics("boron", float(case["energy_kev"]))[0] * 1e-4

    def err(m):
        c, _ = M.anneal_set(
            cd.XU,
            c0,
            "boron",
            float(case["temp_c"]),
            float(case["time_s"]),
            Scaled(m),
            L,
            float(case["dose_cm2"]),
            immobile_above=3e18,
            n_steps=300,
        )
        return np.mean([cd.depth_at(c, cd.LEVELS[q]) - case["annealed"][q] for q in ("d1e18", "d1e17")])

    m, note = bisect(err)
    print(f"cd {name:6s} {case['label'][:34]:34s} R_p {L * 1e4:.3f} um  needs m = {note}{m:.3g}", flush=True)
