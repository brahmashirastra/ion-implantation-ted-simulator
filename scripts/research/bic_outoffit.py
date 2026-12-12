"""Out-of-fit check: Hofker 1975 Figs 6.1, 6.2 (700/800 C) and 6.8 (800 C, 35 min and 21 h) against the box model
and the cluster module. Shifts = annealed depth - unannealed depth at a level, model vs measured (each against its own
unannealed curve). Run: python3 -I scripts/research/bic_outoffit.py [--set icf] [--r 2] [--release]"""

import argparse
import sys
from pathlib import Path

import numpy as np
import yaml

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "src"))
sys.path.insert(0, str(HERE))
import bic_prototype as proto  # noqa: E402

from implant_diffusion import clusters as cl  # noqa: E402
from implant_diffusion import range_tables as rt  # noqa: E402

F = yaml.safe_load((HERE / "hofker_features.yaml").read_text())
LEVELS = {"d1e18": 1e18, "d3e17": 3e17, "d1_2e17": 1.2e17}
XU = proto.X * 1e4


def depth_at(c, level):
    i = np.where(c >= level)[0]
    if i.size == 0:
        return float("nan")
    j = i[-1]
    if j + 1 >= c.size:
        return float(XU[j])
    f = (np.log10(c[j]) - np.log10(level)) / (np.log10(c[j]) - np.log10(c[j + 1]))
    return float(XU[j] + f * (XU[j + 1] - XU[j]))


def model(dose, temp, time_s, opts):
    proto.INIT = "hofker"
    c0 = proto.initial_profile(dose)
    rp = rt.range_statistics("boron", 70.0)[0] * 1e-4
    if opts is None:  # box model, no clusters: the module with clustering switched off by zero boron binding? no:
        out = proto.anneal(dose, temp, model="none") if time_s == 35 * 60.0 else None
        if out is None:
            proto.T_ANNEAL = time_s
            out = proto.anneal(dose, temp, model="none")
            proto.T_ANNEAL = 35 * 60.0
        return c0, out["c"], {"immobile_fraction": 0.0}
    c1, info = cl.anneal_with_clusters(XU, c0, temp, time_s, rp, dose, options=opts)
    return c0, c1, info


def compare(opts, label):
    cases = [("fig6_1_dose_1e14", 1e14, t, 2100.0, t) for t in (700, 800, 900, 1000)]
    cases += [("fig6_2_dose_1e15", 1e15, t, 2100.0, t) for t in (700, 800, 900, 1000)]
    cases += [("fig6_8_dose_1e15_800C", 1e15, 800, tt, tt) for tt in (2100.0, 75600.0)]
    print(f"== {label}")
    errs = []
    for fig, dose, temp, time_s, key in cases:
        meas, base = F[fig][key], F[fig]["none"]
        c0, c1, info = model(dose, temp, time_s, opts)
        parts = []
        for lv, cval in LEVELS.items():
            ms = meas[lv] - base[lv]
            mo = depth_at(c1, cval) - depth_at(c0, cval)
            parts.append(f"{lv[1:]} {mo:5.3f}/{ms:5.3f}")
            errs.append(mo - ms)
        pk = ""
        if "peak" in meas:
            pk = f" peak {c1.max() / c0.max():4.2f}/{meas['peak']:4.2f}"
        print(
            f"{dose:.0e} {temp} {time_s / 60:6.0f}min  "
            + "  ".join(parts)
            + pk
            + f"  imm {info['immobile_fraction']:.2f}"
        )
    e = np.array(errs)
    print(
        f"   shift error model-meas: mean {e.mean():+.3f} um, rms {np.sqrt((e**2).mean()):.3f} um, max {np.abs(e).max():.3f}"  # noqa: E501
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--set", default="icf")
    p.add_argument("--r", type=float, default=cl.R_TRAP_FIT)
    p.add_argument("--release", action="store_true")
    p.add_argument("--box", action="store_true")
    a = p.parse_args()
    if a.box:
        compare(None, "box model, no clusters")
    else:
        compare(
            cl.ClusterOptions(interstitial_set=a.set, r_trap=a.r, release=a.release),
            f"clusters set={a.set} r={a.r} release={a.release}",
        )
