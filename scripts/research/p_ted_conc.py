"""Phosphorus TED with the dopant's own concentration dependence (Dec 12): does the extrinsic peak of the P implant
(peak above n_i at 800 C) explain part of the shortfall? Needed budget multiplier m with concentration_dependent off
and on (eqs 7.41-7.44, Fair 1981 terms as carried by the package), icf and cowern1999 sets, isothermal.
usage: python3 -I scripts/research/p_ted_conc.py <tcad-plan>/research/1212"""

import sys
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
import p_ted_lib as P  # noqa: E402

from implant_diffusion import diffusivity as dv  # noqa: E402

D = P.load(sys.argv[1])
L150 = P.rp_cm("phosphorus", 150)
for c0n, c1n, T, t in [("F1 as", "F1 800C 75min", 800, 4500), ("F3 as", "F3 800C 75min", 800, 4500),
                       ("F3 as", "F3 RTA 1020C 10s", 1020, 10)]:
    c0 = P.start_profile(D[c0n])
    x1, sp = P.xj_reads(D[c1n], 1e17)
    print(f"{c1n}: peak {c0.max():.2g} cm-3, n_i {dv.ni_intrinsic(T):.2g}; measured x_j {x1:.3f} +- {sp:.3f}")
    for sn in ("icf", "cowern1999"):
        out = []
        for cd in (False, True):
            m, note = P.needed_m(c0, "phosphorus", P.isothermal(T, t), P.SETS[sn], L150, 7e13, 1e17, x1,
                                 concentration_dependent=cd)
            out.append(f"conc {'on ' if cd else 'off'} {note}{m:.3g}")
        print(f"  {sn:11s} " + " | ".join(out), flush=True)
