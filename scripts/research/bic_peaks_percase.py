"""Per-case diagnostic (Dec 12): with initial clustering above c_th (bic_peaks.py), which r_ic (interstitials removed
per clustered boron) makes each C&D case's mean tail error (1e18, 1e17) zero? If one number fits all, the trapping is a
cluster property; if it climbs with dose, the dose dependence lives elsewhere (base TED store).
Run: python3 -I scripts/research/bic_peaks_percase.py --cth 3e18 [--split] [case ...]"""

import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import bic_peaks as bp  # noqa: E402
from bic_peaks import cd, rt  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--cth", type=float, default=3e18)
ap.add_argument("--split", action="store_true")
ap.add_argument("cases", nargs="*")
a = ap.parse_args()
for name in a.cases or list(cd.D):
    case = cd.D[name]
    c0 = cd.start_profile(case["as_impl"])
    rp = rt.range_statistics("boron", float(case["energy_kev"]))[0] * 1e-4
    m = bp.M_TAU[case["temp_c"]]

    def err(r):
        c1, info = bp.anneal(
            cd.XU,
            c0,
            case["temp_c"],
            float(case["time_s"]),
            rp,
            float(case["dose_cm2"]),
            m_tau=m,
            cth=a.cth,
            r_ic=r,
            split=a.split,
            n_steps=1200,
        )
        e = np.mean(
            [cd.depth_at(c1, case["annealed"][k] and cd.LEVELS[k]) - case["annealed"][k] for k in ("d1e18", "d1e17")]
        )
        return e, c1.max() / c0.max(), info

    lo, hi = 0.0, 4.0
    elo, ehi = err(lo)[0], err(hi)[0]
    if elo < 0 or ehi > 0:
        r = lo if elo < 0 else hi
        note = "bound"
    else:
        for _ in range(11):
            mid = 0.5 * (lo + hi)
            if err(mid)[0] > 0:
                lo = mid
            else:
                hi = mid
        r = 0.5 * (lo + hi)
        note = ""
    e, pk, info = err(r)
    print(
        f"{name:6s} {case['label']:40s} r_ic {r:5.2f}{note:6s} tail err {e:+.3f}  peak {pk:.2f}/{case['annealed']['peak']:.2f}"  # noqa: E501
        f"  pool {info['pool']:.2f}",
        flush=True,
    )
