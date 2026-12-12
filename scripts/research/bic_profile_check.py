"""Profile features vs Hofker 1975 Fig 6.2 (PDF p.79), 1e15 B 70 keV, 900 C 35 min, digitized by hand on 2026-12-11
from a 300 dpi render with a calibrated grid (x: 1050.8 px/um, y: 294.3 px/decade); reading error about +/-0.01 um and
+/-5 % in C. Measured: peak 7.2e19 -> 4.9e19 (ratio 0.68); tail shift +0.08 um at 6.6e17, +0.08 at 2e17, +0.10 at 1.2e17.
Run: python3 -I scripts/research/bic_profile_check.py
"""  # noqa: E501

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import bic_prototype as bp  # noqa: E402

MEAS = {"peak_ratio": 0.68, "shift_6.6e17": 0.08, "shift_2e17": 0.08, "shift_1.2e17": 0.10}


def depth_at(c, level):
    i = int(np.argmax(c))
    tail = c[i:]
    j = int(np.argmax(tail < level))
    x = bp.X[i:] * 1e4
    return float(np.interp(level, [tail[j], tail[j - 1]], [x[j], x[j - 1]]))


def features(out):
    c0, c = out["c0"], out["c"]
    f = {"peak_ratio": c.max() / c0.max()}
    for lab, lv in (("6.6e17", 6.6e17), ("2e17", 2e17), ("1.2e17", 1.2e17)):
        f["shift_" + lab] = depth_at(c, lv) - depth_at(c0, lv)
    return f


if __name__ == "__main__":
    import sys

    # usage: bic_profile_check.py [gaussian|hofker]  (initial profile; default gaussian)
    bp.INIT = sys.argv[1] if len(sys.argv) > 1 else "gaussian"
    cases = [
        ("none", {}),
        ("cap 1e19", dict(model="cap", c_cap=1e19)),
        ("cd r=1/3", dict(model="cd")),
        ("cd r=1", dict(model="cd", r_trap=1.0)),
        ("cd r=1 ci x4", dict(model="cd", r_trap=1.0, ci_scale=4.0)),
        ("cd r=1.5 ci.4", dict(model="cd", r_trap=1.5, ci_scale=0.4)),
        ("cd r=2 ci.16", dict(model="cd", r_trap=2.0, ci_scale=0.16)),
    ]
    print(f"init {bp.INIT}; 1e15 cm-2, 900 C, 35 min")
    print("measured       " + "  ".join(f"{k} {v:.2f}" for k, v in MEAS.items()))
    for name, kw in cases:
        f = features(bp.anneal(1e15, 900, **kw))
        print(f"{name:14s} " + "  ".join(f"{k} {v:.2f}" for k, v in f.items()))
