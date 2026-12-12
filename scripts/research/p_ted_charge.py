"""Charged-interstitial budget test (Dec 12, phosphorus-ted run): does the implant's own Fermi level, through the
interstitial charge states, separate boron from phosphorus TED?
usage: python3 -I scripts/research/p_ted_charge.py <tcad-plan>/research/1212 [--weight profile|peak] [--ip 0.34]

Physics (printed numbers only): total C_I*(n) / C_I*(n_i) = (1 + b- n/n_i + b+ n_i/n) / (1 + b- + b+), with
b- = exp(-(Eg/2 - 0.09)/kT), b+ = exp((E_I+ - Eg/2)/kT), E_C - E_I- = 0.09 eV and E_I+ - E_V = 0.34 eV (Giles 1991
JES p.6, page image read; the APL 58, 2399 abstract-level read gives 0.39 for the donor level: --ip). Eg(T) Thurmond,
E_i at midgap, degeneracy 1 (assumptions). The box loss flux D_I C_I* S / L then scales with that ratio, so the budget
Q L / (D_I C_I*) divides by it. The ratio is taken at the carrier level of the as-implanted profile, weighted by the
profile (where the +1 interstitials start) or at the peak. Boron makes the region p-type (more I+, larger C_I*, less
TED); phosphorus n-type (fewer I+, smaller C_I*, more TED)."""

import argparse
import math
import sys
import warnings
from pathlib import Path

import numpy as np

warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import base_ted_models as M  # noqa: E402
import p_ted_lib as P  # noqa: E402

from implant_diffusion import diffusivity as dv  # noqa: E402
from implant_diffusion import range_tables as rt  # noqa: E402
from implant_diffusion.adapters import kt_ev  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("data")
ap.add_argument("--weight", default="profile")
ap.add_argument("--ip", type=float, default=0.34, help="E_I+ - E_V (eV)")
ap.add_argument("--cap", type=float, default=None, help="carriers from min(C, cap): inactive dopant above cap")
ap.add_argument("--im", type=float, default=0.09, help="E_C - E_I- (eV)")
ap.add_argument("--conc", action="store_true", help="Hofker rows with concentration-dependent diffusion on")
ap.add_argument("--hofker-only", action="store_true")
a = ap.parse_args()
sys.path.insert(0, a.data)
import improf as I  # noqa: E402
from readagree import load, xj  # noqa: E402

sys.path.insert(0, str(HERE))
import bic_cd2001_check as cd  # noqa: E402


def ci_ratio_T(T, conc, x, species, weight):
    kT = kt_ev(T)
    Tk = T + 273.15
    eg = 1.17 - 4.73e-4 * Tk**2 / (Tk + 636.0)
    ni = dv.ni_intrinsic(T)
    bm = math.exp(-(eg / 2 - a.im) / kT)
    bp = math.exp((a.ip - eg / 2) / kT)
    c = np.asarray(conc, float)
    if a.cap:
        c = np.minimum(c, a.cap)
    half = c / 2
    maj = half + np.sqrt(half**2 + ni**2)
    n = maj if species == "phosphorus" else ni**2 / maj
    r = (1 + bm * n / ni + bp * ni / n) / (1 + bm + bp)
    if weight == "peak":
        return float(r[np.argmax(c)])
    return float(np.trapezoid(r * c, x) / np.trapezoid(c, x))


def charged(base, T, c0, x, sp):
    g = ci_ratio_T(T, c0, x, sp, a.weight)
    return M.Set(base.name + "+q", base.s_fn, lambda TT, g=g: base.dic_fn(TT) * g), g


cow = M.load_cowern(a.data)
s0, A, *_ = M.fit_cowern(cow, rt.range_statistics("phosphorus", 40.0)[0] * 1e-4)
SETS = M.make_sets(s0, A)
use = [SETS["icf"], SETS["cowern99"]]
print(f"levels E_C-E_I- {a.im} eV, E_I+-E_V {a.ip} eV, ratio weighted by {a.weight}")

print("\n## Hofker boron 70 keV 1e14 (x_j at 3e17, deviation %)")
H = [load(f"{a.data}/hofker/hofkerA-r1.csv", "h"), load(f"{a.data}/hofker/hofkerA-r2.csv", "h")]
res = {}
for k in sorted(H[0]):
    if k[0] not in ("6.1", "6.4", "6.5") or k[2] == "none":
        continue
    n = int(k[2][0])
    T, t = float(k[1]), n * 35 * 60
    p0, p1 = I.merged(*H, (k[0], "", "none")), I.merged(*H, k)
    c0 = I.extend(p0)
    x0, x1 = xj(np.c_[I.X, c0], 3e17), xj(p1, 3e17)
    if not x0 or not x1:
        continue
    L = rt.range_statistics("boron", 70.0)[0] * 1e-4
    out = []
    for st in use:
        for s2, g in ((st, 1.0), charged(st, T, c0, I.X, "boron")):
            c, _ = M.anneal_set(I.X, c0, "boron", T, t, s2, L, 1e14, concentration_dependent=a.conc)
            dev = 100 * (xj(np.c_[I.X, np.maximum(c, 1e-30)], 3e17) / x1 - 1)
            res.setdefault(s2.name, []).append((T, dev))
            out.append(f"{s2.name} {dev:+.1f}" + (f" (C_I* x{g:.2f})" if g != 1.0 else ""))
    print(f"  Fig {k[0]} {T:.0f} C {k[2]:5s} " + " | ".join(out), flush=True)
for nm, v in res.items():
    lo = [d for T, d in v if T <= 900]
    hi = [d for T, d in v if T > 900]
    print(f"  rms {nm:12s} 700-900 C {math.sqrt(np.mean(np.square(lo))):.1f} %  1000-1100 C "
          f"{math.sqrt(np.mean(np.square(hi))):.1f} %")

if a.hofker_only:
    sys.exit(0)
print("\n## Chakravarthi-Dunham replots, Intel/Solmi boron (mean tail error at 1e18/1e17, um; B > 3e18 immobile)")
for name, case in cd.D.items():
    c0 = cd.start_profile(case["as_impl"])
    T = float(case["temp_c"])
    L = rt.range_statistics("boron", float(case["energy_kev"]))[0] * 1e-4
    out = []
    for st in use:
        for s2, g in ((st, 1.0), charged(st, T, c0, cd.XU, "boron")):
            c, _ = M.anneal_set(cd.XU, c0, "boron", T, float(case["time_s"]), s2, L, float(case["dose_cm2"]),
                                immobile_above=3e18)
            e = np.nanmean([cd.depth_at(c, cd.LEVELS[q]) - case["annealed"][q] for q in ("d1e18", "d1e17")
                            if case["annealed"].get(q)])
            out.append(f"{s2.name} {e:+.3f}" + (f" (x{g:.2f})" if g != 1.0 else ""))
    print(f"  {name:6s} {case['label'][:40]:40s} " + " | ".join(out), flush=True)

print("\n## Giles phosphorus (needed budget multiplier m; 1 = right)")
D = P.load(a.data)
L150 = P.rp_cm("phosphorus", 150)
for c0n, c1n, T, t, sched_lab, sched in (
    ("F1 as", "F1 800C 75min", 800, 4500, "isothermal", P.isothermal(800, 4500)),
    ("F1 as", "F1 800C 75min", 800, 4500, "750 C 10 min + 10 C/min", P.furnace(800, 4500, 750, 600, 10)),
    ("F3 as", "F3 800C 75min", 800, 4500, "isothermal", P.isothermal(800, 4500)),
    ("F1 as", "F1 900C 30min", 900, 1800, "750 C 10 min + 10 C/min", P.furnace(900, 1800, 750, 600, 10)),
    ("F3 as", "F3 RTA 1020C 10s", 1020, 10, "isothermal", P.isothermal(1020, 10)),
):
    c0 = P.start_profile(D[c0n])
    x1, _ = P.xj_reads(D[c1n], 1e17)
    out = []
    for base in (P.SETS["icf"], P.SETS["cowern1999"]):
        g = ci_ratio_T(T, c0, P.X, "phosphorus", a.weight)
        q = P.TedSet(base.name + "+q", base.s_fn, lambda TT, b=base, g=g: b.dic_fn(TT) * g)
        for s2 in (base, q):
            m, note = P.needed_m(c0, "phosphorus", sched, s2, L150, 7e13, 1e17, x1)
            out.append(f"{s2.name} {note}{m:.3g}" + (f" (x{g:.2f})" if s2 is q else ""))
    print(f"  {c1n:18s} {sched_lab:26s} " + " | ".join(out), flush=True)
