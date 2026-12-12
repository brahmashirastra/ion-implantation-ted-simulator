"""Dose series with the dopant's own doping effects (Dec 12). Giles Figs 4/5 are rescaled to 7e13 in print; this
un-rescales each curve to its real dose (times Q / 7e13), runs it with concentration_dependent on, and reads x_j at
1e17 x Q / 7e13 (the rescaled 1e17). The charged-interstitial factor g (D-51, profile weight) is applied after the
fit: m_q = m x g (the budget divides by g). Fit store = a + b Q to m_q x Q.
usage: python3 -I scripts/research/p_ted_dose2.py <tcad-plan>/research/1212"""

import sys
import warnings
from pathlib import Path

import numpy as np

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
import p_ted_lib as P  # noqa: E402

from implant_diffusion.ted_charge import ci_ratio  # noqa: E402

D = P.load(sys.argv[1])
L150 = P.rp_cm("phosphorus", 150)
rows = {"icf": [], "cowern1999": []}
for d, Q in (("2e13", 2e13), ("7e13", 7e13), ("1.2e14", 1.2e14)):
    k = Q / 7e13
    c0 = P.start_profile(D[f"F4 {d}"]) * k
    x1, sp = P.xj_reads(D[f"F5 {d}"], 1e17)
    g = ci_ratio(800.0, P.X, c0, "phosphorus")
    out = []
    for sn in rows:
        m, note = P.needed_m(c0, "phosphorus", P.isothermal(800, 4500), P.SETS[sn], L150, Q, 1e17 * k, x1,
                             concentration_dependent=True)
        rows[sn].append((Q, m * g))
        out.append(f"{sn} m {note}{m:.3g}, x g -> {m * g:.3g}")
    print(f"dose {d:7s} peak {c0.max():.2g}  g {g:.3f}  x_j {x1:.3f} +- {sp:.3f}  " + " | ".join(out), flush=True)
for sn, r in rows.items():
    q = np.array([a for a, _ in r])
    s = np.array([a * b for a, b in r])
    b, a = np.polyfit(q, s, 1)
    print(f"{sn}: effective store = {a:.3g} + {b:.3g} Q  (cm^-2)")
