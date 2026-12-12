"""Does the one fitted number hold? Per temperature: (1) calibrate the box model on the 1e14 curve (no clustering)
by a multiplier m on tau (variant tau) or on S (variant S) so the model's mean tail shift equals Hofker's Fig 6.1
shift; (2) with that m, fit r_trap so the 1e15 mean shift equals Fig 6.2. If r comes out the same at every
temperature, r is physics; if it wanders, it absorbs base-model error.
Run: python3 -I scripts/research/bic_r_by_temperature.py <temp_C> <tau|S> [--set icf]"""

import argparse
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "src"))
sys.path.insert(0, str(HERE))
import bic_outoffit as oof  # noqa: E402

from implant_diffusion import clusters as cl  # noqa: E402
from implant_diffusion import ted  # noqa: E402

ORIG_TAU, ORIG_S = ted.tau_enhanced_s, ted.supersaturation


def set_m(m, variant):
    ted.tau_enhanced_s = (lambda *a, **k: ORIG_TAU(*a, **k) * m) if variant == "tau" else ORIG_TAU
    ted.supersaturation = (lambda *a, **k: ORIG_S(*a, **k) * m) if variant == "S" else ORIG_S


def mean_shift(dose, temp, opts):
    c0, c1, info = oof.model(dose, temp, 2100.0, opts)
    return np.mean([oof.depth_at(c1, v) - oof.depth_at(c0, v) for v in oof.LEVELS.values()]), c1.max() / c0.max(), info


def meas_shift(fig, temp):
    m, b = oof.F[fig][temp], oof.F[fig]["none"]
    return np.mean([m[k] - b[k] for k in oof.LEVELS])


def bisect(f, lo, hi, n=14, log=True):
    flo = f(lo)
    for _ in range(n):
        mid = math.sqrt(lo * hi) if log else 0.5 * (lo + hi)
        fm = f(mid)
        if (fm > 0) == (flo > 0):
            lo, flo = mid, fm
        else:
            hi = mid
    return math.sqrt(lo * hi) if log else 0.5 * (lo + hi)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("temp", type=int)
    p.add_argument("variant", choices=["tau", "S"])
    p.add_argument("--set", default="icf")
    a = p.parse_args()
    off = cl.ClusterOptions(interstitial_set=a.set, r_trap=0.0)
    t14 = meas_shift("fig6_1_dose_1e14", a.temp)
    t15 = meas_shift("fig6_2_dose_1e15", a.temp)

    def g(m):
        set_m(m, a.variant)
        return mean_shift(1e14, a.temp, off)[0] - t14

    m = bisect(g, 0.01, 30.0)
    set_m(m, a.variant)

    def h(r):
        return mean_shift(1e15, a.temp, cl.ClusterOptions(interstitial_set=a.set, r_trap=r))[0] - t15

    r0 = h(0.0)
    if r0 < 0:
        print(f"T {a.temp} {a.variant} m {m:.3g}: even r=0 undershoots 1e15 ({r0 + t15:.3f} vs {t15:.3f}); r = 0")
        r = 0.0
    elif h(20.0) > 0:
        print(f"T {a.temp} {a.variant} m {m:.3g}: r=20 still overshoots; r > 20")
        r = 20.0
    else:
        r = bisect(h, 0.0, 20.0, n=12, log=False)
    s, pk, info = mean_shift(1e15, a.temp, cl.ClusterOptions(interstitial_set=a.set, r_trap=r))
    print(
        f"T {a.temp} variant {a.variant} set {a.set}: m {m:.3g} (1e14 shift {t14:.3f}); r_fit {r:.2f} "
        f"(1e15 shift model {s:.3f} meas {t15:.3f}); peak model {pk:.2f} meas {oof.F['fig6_2_dose_1e15'][a.temp]['peak']}; "  # noqa: E501
        f"imm {info['immobile_fraction']:.2f}"
    )
