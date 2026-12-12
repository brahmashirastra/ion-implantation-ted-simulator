"""Giles 1991 Fig 6: phosphorus TED in intrinsic, 1e20 boron and 3e20 arsenic backgrounds (800 C).
usage: python3 -I scripts/research/p_ted_background.py <tcad-plan>/research/1212
Test of the charged-interstitial picture with printed numbers only:
  levels E_C - E_I- = 0.09 eV, E_I+ - E_V = 0.34 eV (Giles 1991 JES p.6, page image read; degeneracy factors 1, E_i at
  midgap, Eg(T) = 1.17 - 4.73e-4 T^2/(T + 636): stated assumptions);
  total C_I*(n) / C_I*(n_i) = (1 + b- n/n_i + b+ n_i/n) / (1 + b- + b+)  -> the budget Q L / (D_I C_I*) divides by it;
  D_P^eq(n) = the code's Fair 1981 eq 7.43 terms at the background n (P itself is far below the background);
  E (integral of (S - 1) dt) for the intrinsic case is fitted to that case, then carried to the backgrounds unchanged
  apart from the C_I* ratio. Anneal 75 min (not printed for Fig 6; p.4 says the intrinsic sample gives the Fig 1
  profile, whose anneal is 800 C 75 min)."""

import math
import sys
import warnings
from pathlib import Path

import numpy as np

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
import p_ted_lib as P  # noqa: E402

from implant_diffusion import diffusivity as dv  # noqa: E402
from implant_diffusion.adapters import kt_ev  # noqa: E402

P.X = np.linspace(0.0, 3.0, 1501)  # the arsenic-background profile runs past 1.6 um
D = P.load(sys.argv[1])
T, t = 800.0, 4500.0
kT = kt_ev(T)
Tk = T + 273.15
eg = 1.17 - 4.73e-4 * Tk**2 / (Tk + 636.0)
ni = dv.ni_intrinsic(T)
bm = math.exp(-(eg / 2 - 0.09) / kT)
bp = math.exp((0.34 - eg / 2) / kT)


def ci_ratio(n):
    return (1 + bm * n / ni + bp * ni / n) / (1 + bm + bp)


def dP(n):
    r = n / ni
    return (
        dv._component("phosphorus", "D0", T)
        + dv._component("phosphorus", "Dm", T) * r
        + dv._component("phosphorus", "Dmm", T) * r * r
    )


def x_for(c0, Dmult, E, thr):
    """Uniform D = Dmult * D_A(intrinsic) for t, plus (S - 1) for E: one isothermal run with S_eff = 1 + E / t."""
    sched = [(T, t * Dmult)]  # D scaling by Dmult equals stretching time with D fixed (uniform D)
    st2 = P.TedSet("bg", lambda T_, v=1.0 + E / t: v, P.dic_icf)
    st2.tau = lambda *_: math.inf
    x, _ = P.model_xj(c0, "phosphorus", sched, st2, 0.0, 0.0, thr)
    return x


print(f"800 C: n_i {ni:.3g} cm^-3, Eg {eg:.3f} eV, [I-]/[I0] at n_i {bm:.3g}, [I+]/[I0] at n_i {bp:.3g}")
c0 = P.start_profile(D["F1 as"])
for thr in (1e17, 3e17):
    xi, si = P.xj_reads(D["F6 intrinsic"], thr)
    lo, hi = 1.0, 3e5
    for _ in range(30):
        mid = math.sqrt(lo * hi)
        x = x_for(c0, 1.0, (mid - 1) * t, thr)
        if (x or 0) > xi:
            hi = mid
        else:
            lo = mid
    E = (math.sqrt(lo * hi) - 1) * t
    print(f"\nthreshold {thr:.0e}: intrinsic x_j {xi:.3f} +- {si:.3f} um -> fitted E {E:.3g} s")
    for name, n in (("F6 boron bg", ni**2 / 1e20), ("F6 arsenic bg", 3e20)):
        xm, sm = P.xj_reads(D[name], thr)
        r = dP(n) / dP(ni)
        cr = ci_ratio(n)
        x_ted = x_for(c0, r, E / cr, thr)
        x_noted = x_for(c0, r, 0.0, thr)
        x_nocharge = x_for(c0, r, E, thr)
        print(
            f"  {name:14s} n {n:.2g}: D_P^eq(n)/D_P^eq(n_i) {r:.3g}, C_I*(n)/C_I*(n_i) {cr:.3g} | "
            f"measured x_j {xm:.3f} +- {sm:.3f} | charged-I model {x_ted:.3f} | same E, no C_I* change "
            f"{x_nocharge:.3f} | no TED {x_noted:.3f}"
        )
x_as0 = P.xj(np.c_[P.X, c0], 1e17)
print(f"\nas-implanted x_j(1e17) {x_as0:.3f} um")
