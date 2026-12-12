"""Cluster model with and without concentration-dependent diffusion (D-52) on every Hofker 1975 boron curve held.

Research script (Dec 12, thread wyr1ec). Data: the two blind reads of Hofker's thesis Figs 6.1-6.8 and 6.12-6.13
(tcad-plan branch claude/measured-data-1211, research/1212/hofker/hofker{A,B}-r{1,2}.csv), merged in log space
exactly as that run's improf.py does. Start profile = the measured as-implanted curve of the same figure, extended
below the plotted floor by a log-linear tail. n x 35 min anneals are run as n chained anneals (ClusterState carries
the clusters and the {311} store over), the box reference as one anneal of the total time.

Metrics: x_j at 3e17 cm^-3 (deviation from the measured curve, %) and peak retention (annealed peak / as-implanted
peak), model vs measured. Pass bands: |x_j dev| <= 3 % (Hofker depth 2 %, read 90th pct 1.4 %, numerics ~1 %) and
|peak error| <= 0.10 (the cluster-peaks run's bar for a read peak).

Run:  python3 -I scripts/research/bic_cdd_bench.py <tcad-plan research/1212 folder> [--variants a,b] [--csv out.csv]
"""
import argparse
import csv
import math
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "src"))

from implant_diffusion import clusters as cl  # noqa: E402
from implant_diffusion import range_tables as rt  # noqa: E402
from implant_diffusion import ted_anneal as ta  # noqa: E402

X = np.linspace(0.0, 2.5, 1251)
RP_CM = rt.range_statistics("boron", 70.0)[0] * 1e-4
DOSE = {"6.1": 1e14, "6.2": 1e15, "6.3": 1e16, "6.4": 1e14, "6.5": 1e14, "6.6": 1e16, "6.7": 1e16, "6.8": 1e15,
        "6.12": 1e15, "6.13": 1e15}
# Boron solid solubility, cm^-3, as in bic_peaks.py (Athena default table via tcad-plan constants.csv, VERIFIED rows
# at 800 and 900 C; 1000 C interpolated, 700 C extrapolated; 1100 C: constants.csv imp.sol.athena.B.1100C, 1.9356e20,
# VERIFIED, same table).
B_SOL = {700: 1.5e19, 800: 3.45e19, 900: 6.76e19, 1000: 1.19e20, 1100: 1.9356e20}

VARIANTS = {
    "box": None,
    "cl": dict(),
    "cl+cdd": dict(concentration_dependent=True),
    "cl+cdd r6": dict(concentration_dependent=True, r_trap=6.0),
    "cl+cdd cow": dict(concentration_dependent=True, ted_set="cowern1999"),
    "cl+cdd ic3e18": dict(concentration_dependent=True, _cth=3e18),
    "cl+cdd icsol": dict(concentration_dependent=True, _cth="sol"),
}


def load(path):
    cur = {}
    for r in csv.DictReader(open(path)):
        k = (r["fig"], r["T_C"], r["anneal"].replace(" ", ""))
        cur.setdefault(k, []).append((float(r["depth_um"]), float(r["C_cm3"])))
    return {k: np.array(sorted(v)) for k, v in cur.items()}


def merged(a, b):
    lo, hi = max(a[0, 0], b[0, 0]), min(a[-1, 0], b[-1, 0])
    g = np.linspace(lo, hi, 80)

    def f(p):
        u, i = np.unique(p[:, 0], return_index=True)
        return np.interp(g, u, np.log10(p[i, 1]))

    return np.c_[g, 10 ** (0.5 * (f(a) + f(b)))]


def extend(p):
    lg = np.log10(p[:, 1])
    s = np.polyfit(p[-6:, 0], lg[-6:], 1)
    c = np.interp(X, p[:, 0], lg, left=lg[0], right=np.nan)
    tail = X > p[-1, 0]
    c[tail] = np.minimum(lg[-1] + s[0] * (X[tail] - p[-1, 0]), lg[-1]) if s[0] < 0 else lg[-1]
    return 10 ** np.maximum(c, 12)


def xj(x, c, level=3e17):
    i0 = int(np.argmax(c))
    j = np.where(c[i0:] < level)[0]
    if not len(j) or j[0] == 0:
        return None
    j = i0 + j[0]
    return float(np.interp(math.log10(level), [math.log10(c[j]), math.log10(c[j - 1])], [x[j], x[j - 1]]))


def run(variant, c0, temp, n_periods, dose):
    kw = VARIANTS[variant]
    if kw is None:
        prof, _ = ta.anneal_with_ted(X, c0, "boron", float(temp), n_periods * 2100.0, RP_CM, dose)
        return prof, float("nan")
    kw = dict(kw)
    cth = kw.pop("_cth", None)
    opts = cl.ClusterOptions(**kw)
    state = None
    if cth is not None:
        # initial clustering at implant (Mirabella 2013 3e18 threshold, or the solubility): boron above the threshold
        # starts clustered, with r_trap interstitials per clustered boron taken from the {311} store
        th = B_SOL[int(temp)] if cth == "sol" else float(cth)
        pool = np.maximum(c0 - th, 0.0)
        store = max(dose - opts.r_trap * float(pool.sum()) * (X[1] - X[0]) * 1e-4, 0.0)
        state = cl.ClusterState(clustered_cm3=pool, store_cm2=store)
    c = c0
    info = {}
    for _ in range(n_periods):
        c, info = cl.anneal_with_clusters(X, c, float(temp), 2100.0, RP_CM, dose, options=opts, state=state)
        state = info["state"]
    return c, info["immobile_fraction"]


def cases(folder):
    A = [load(folder / "hofker" / f"hofkerA-r{i}.csv") for i in (1, 2)]
    B = [load(folder / "hofker" / f"hofkerB-r{i}.csv") for i in (1, 2)]
    for S in (A, B):
        for k in S[0]:
            if k[2] == "none" or k not in S[1]:
                continue
            fig = k[0]
            if fig not in DOSE:
                continue
            k0 = ("6.8" if fig == "6.13" else fig, "", "none")
            if k0 not in S[0] or k0 not in S[1]:
                continue
            m = re.match(r"(\d+)x35min", k[2])
            if k[2] == "21h":
                n, note = 36, "21 h as 36 x 35 min"
            elif m:
                n, note = int(m.group(1)), ""
            elif k[2] in ("35min", "timenotincaption"):
                n, note = 1, ""
            else:
                continue
            if fig == "6.12":
                note = "6.12 time not printed: 35 min assumed"
            if fig == "6.7" and n == 1:
                note = "6.7 35 min: the two reads disagree (measured-data run)"
            yield fig, int(float(k[1])), n, DOSE[fig], merged(S[0][k0], S[1][k0]), merged(S[0][k], S[1][k]), note


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("folder", type=Path)
    ap.add_argument("--variants", default=",".join(VARIANTS))
    ap.add_argument("--csv", default=None)
    a = ap.parse_args()
    names = a.variants.split(",")
    rows = []
    print("fig T n dose | meas x_j, peak | " + " | ".join(names) + "   (each: x_j dev %, peak retention)")
    for fig, temp, n, dose, p0, p1, note in cases(a.folder):
        c0 = extend(p0)
        x1 = xj(p1[:, 0], p1[:, 1])
        ret = p1[:, 1].max() / p0[:, 1].max()
        cells = []
        for v in names:
            c, imm = run(v, c0, temp, n, dose)
            xm = xj(X, c)
            dev = 100.0 * (xm / x1 - 1.0) if (xm and x1) else float("nan")
            r = c.max() / c0.max()
            cells.append(f"{dev:+6.1f}, {r:.2f}")
            rows.append(dict(fig=fig, T=temp, n=n, dose=dose, variant=v, xj_meas=x1, xj_model=xm, xj_dev_pct=dev,
                             peak_meas=ret, peak_model=r, immobile=imm, note=note))
        xs = f"{x1:.3f}" if x1 else "n/a"
        print(f"{fig} {temp} {n} {dose:.0e} | {xs}, {ret:.2f} | " + " | ".join(cells) + (f"  [{note}]" if note else ""),
              flush=True)
    print("\nper variant and dose: cases with x_j within 3 % / with x_j; peak within 0.10 / all; median |x_j dev| %")
    for v in names:
        out = []
        for d in (1e14, 1e15, 1e16):
            rr = [r for r in rows if r["variant"] == v and r["dose"] == d]
            xx = [abs(r["xj_dev_pct"]) for r in rr if not math.isnan(r["xj_dev_pct"])]
            px = sum(abs(r["peak_model"] - r["peak_meas"]) <= 0.10 for r in rr)
            out.append(f"{d:.0e}: x {sum(x <= 3.0 for x in xx)}/{len(xx)}, peak {px}/{len(rr)}, "
                       f"med {np.median(xx) if xx else float('nan'):.0f} %")
        print(f"{v:14s} " + "; ".join(out))
    if a.csv:
        with open(a.csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)


if __name__ == "__main__":
    main()
