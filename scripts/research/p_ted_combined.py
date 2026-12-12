"""All three phosphorus corrections at once (Dec 12): Giles' stated furnace stabilisation and push (p.2), the
dopant's own concentration-dependent diffusion (package option, eqs 7.41-7.44), and the charged-interstitial factor
g (D-51, applied as m x g). Needed budget multiplier m per Giles case; m = 1 means the set is right.
usage: python3 -I scripts/research/p_ted_combined.py <tcad-plan>/research/1212"""

import sys
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
import p_ted_lib as P  # noqa: E402

from implant_diffusion.ted_charge import ci_ratio  # noqa: E402

D = P.load(sys.argv[1])
L150 = P.rp_cm("phosphorus", 150)
cases = [("F1 as", "F1 800C 75min", 800, 4500), ("F3 as", "F3 800C 75min", 800, 4500),
         ("F1 as", "F1 900C 30min", 900, 1800)]
for c0n, c1n, T, t in cases:
    c0 = P.start_profile(D[c0n])
    x1, sp = P.xj_reads(D[c1n], 1e17)
    g = ci_ratio(float(T), P.X, c0, "phosphorus")
    print(f"{c1n}: measured x_j {x1:.3f} +- {sp:.3f}; g({T} C) {g:.3f}")
    for lab, sc in [("isothermal", P.isothermal(T, t)),
                    ("750 C 10 min + push 10 C/min", P.furnace(T, t, 750, 600, 10)),
                    ("750 C 30 min + push 5 C/min", P.furnace(T, t, 750, 1800, 5))]:
        out = []
        for sn in ("icf", "cowern1999"):
            m, note = P.needed_m(c0, "phosphorus", sc, P.SETS[sn], L150, 7e13, 1e17, x1, concentration_dependent=True)
            out.append(f"{sn} {note}{m * g:.3g}")
        print(f"  {lab:30s} conc on + charge: " + " | ".join(out), flush=True)
