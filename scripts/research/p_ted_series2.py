"""800 C time series (100 keV 5e13) with the dopant's own doping effects (Dec 12): needed E(t) = integral (S - 1) dt
with concentration_dependent on, compared with the model budget divided by the charged-interstitial factor g (D-51).
usage: python3 -I scripts/research/p_ted_series2.py <tcad-plan>/research/1212"""

import math
import sys
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
import p_ted_lib as P  # noqa: E402

from implant_diffusion.ted_charge import ci_ratio  # noqa: E402

D = P.load(sys.argv[1])
L100 = P.rp_cm("phosphorus", 100)


def needed_E(c0, t, thr, tgt, conc, lo=1.0, hi=3e5):
    def err(s):
        st = P.TedSet("const", lambda T_, v=s: v, P.dic_icf)
        st.tau = lambda *_: math.inf
        x, _ = P.model_xj(c0, "phosphorus", P.isothermal(800, t), st, L100, 5e13, thr, concentration_dependent=conc)
        return (x or 0.0) - tgt

    if err(lo) > 0:
        return 0.0
    for _ in range(30):
        mid = math.sqrt(lo * hi)
        lo, hi = (lo, mid) if err(mid) > 0 else (mid, hi)
    return (math.sqrt(lo * hi) - 1.0) * t


def tgt(name, thr, reads=(0, 1)):
    pair = tuple(D[name][i] if i in reads else None for i in (0, 1))
    return P.xj_reads(pair, thr)[0]


c0 = P.start_profile((None, D["F2 as"][1]))
c15 = P.start_profile(D["F15 as"])
g = ci_ratio(800.0, P.X, c15, "phosphorus")
print(f"peak {c15.max():.2g} cm-3; g = {g:.3f}")
for sn in ("icf", "cowern1999"):
    s = P.SETS[sn]
    e = (s.S(800) - 1) * s.tau(800, L100, 5e13)
    print(f"model {sn}: E_total {e:.3g} s; with charged interstitials {e / g:.3g} s")
thr = 3e17
for lab, cc, t, tg in [("15 s", c0, 15, tgt("F2 RTA 15s", thr, (1,))), ("60 s", c15, 60, tgt("F15 RTA 60s", thr)),
                       ("300 s", c15, 300, tgt("F15 RTA 300s", thr)),
                       ("furnace", c0, 4500, tgt("F2 furnace", thr, (1,)))]:
    e0, e1 = needed_E(cc, t, thr, tg, False), needed_E(cc, t, thr, tg, True)
    print(f"{lab:8s} x_j(3e17) {tg:.3f}  needed E: conc off {e0:.3g} s, conc on {e1:.3g} s", flush=True)
