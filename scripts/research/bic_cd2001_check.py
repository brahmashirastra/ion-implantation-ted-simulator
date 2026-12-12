"""Out-of-fit check on the SIMS cases that Chakravarthi & Dunham 2001 replot (Figs 6-9): 20/40/80 keV, 2e14-2e15,
800 C 30 min-2 h and 900 C 30 s. The as-implanted curve read off each figure is the starting profile, so model and
measurement share one start and depths compare directly. Box = same module with the cluster reaction switched off.
Run: python3 -I scripts/research/bic_cd2001_check.py [--set icf] [--r 2] [--json out.json]"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import yaml

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "src"))
from implant_diffusion import clusters as cl  # noqa: E402
from implant_diffusion import range_tables as rt  # noqa: E402
from implant_diffusion import ted  # noqa: E402

# Base-model multipliers fitted on Hofker 1e14 (scripts/research/bic_r_by_temperature.py, report table "r by
# temperature"): m on tau or on S at 800 and 900 C. Used only with --calib.
HOFKER_M = {"tau": {800: 0.39, 900: 0.78}, "S": {800: 0.39, 900: 0.78}}
ORIG_TAU, ORIG_S = ted.tau_enhanced_s, ted.supersaturation
CALIB = None

D = yaml.safe_load((HERE / "cd2001_features.yaml").read_text())["cases"]
XU = np.linspace(0.0, 1.4, 701)
LEVELS = {"d1e18": 1e18, "d1e17": 1e17, "d1e16": 1e16}


def start_profile(points):
    p = np.array(points, dtype=float)
    lg = np.interp(XU, p[:, 0], np.log10(p[:, 1]))
    slope = (np.log10(p[-1, 1]) - np.log10(p[-2, 1])) / (p[-1, 0] - p[-2, 0])
    beyond = XU > p[-1, 0]
    lg[beyond] = np.log10(p[-1, 1]) + slope * (XU[beyond] - p[-1, 0])
    return 10.0 ** np.maximum(lg, 10.0)


def depth_at(c, level):
    i = np.where(c >= level)[0]
    if i.size == 0:
        return float("nan")
    j = i[-1]
    if j + 1 >= c.size:
        return float(XU[j])
    f = (np.log10(c[j]) - np.log10(level)) / (np.log10(c[j]) - np.log10(c[j + 1]))
    return float(XU[j] + f * (XU[j + 1] - XU[j]))


def run(case, opts, box=False):
    c0 = start_profile(case["as_impl"])
    rp = rt.range_statistics("boron", float(case["energy_kev"]))[0] * 1e-4
    saved = cl._rates
    m = HOFKER_M[CALIB][case["temp_c"]] if CALIB else 1.0
    ted.tau_enhanced_s = (lambda *q, **k: ORIG_TAU(*q, **k) * m) if CALIB == "tau" else ORIG_TAU
    ted.supersaturation = (lambda *q, **k: ORIG_S(*q, **k) * m) if CALIB == "S" else ORIG_S
    if box:
        cl._rates = lambda k, c_i: (0.0, 0.0)
    try:
        c1, info = cl.anneal_with_clusters(
            XU, c0, case["temp_c"], float(case["time_s"]), rp, case["dose_cm2"], options=opts
        )
    finally:
        cl._rates = saved
        ted.tau_enhanced_s, ted.supersaturation = ORIG_TAU, ORIG_S
    out = {lv: depth_at(c1, v) for lv, v in LEVELS.items()}
    out["start"] = {lv: depth_at(c0, v) for lv, v in LEVELS.items()}
    out["peak"] = float(c1.max() / c0.max())
    out["immobile"] = float(info["immobile_fraction"])
    out["dose_read_cm2"] = float(np.sum(c0) * (XU[1] - XU[0]) * 1e-4)
    out["tau0_s"] = float(info["tau0_s"])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--set", default="icf")
    ap.add_argument("--r", type=float, nargs="*", default=[cl.R_TRAP_FIT])
    ap.add_argument("--json")
    ap.add_argument("--calib", choices=["tau", "S"])
    a = ap.parse_args()
    global CALIB
    CALIB = a.calib
    res = {}
    for name, case in D.items():
        m = case["annealed"]
        rows = {"box": run(case, cl.ClusterOptions(interstitial_set=a.set), box=True)}
        for r in a.r:
            rows[f"r{r:g}"] = run(case, cl.ClusterOptions(interstitial_set=a.set, r_trap=r))
        print(
            f"{name}: {case['label']}  (start 1e18/1e17 {rows['box']['start']['d1e18']:.3f}/"
            f"{rows['box']['start']['d1e17']:.3f}, read dose {rows['box']['dose_read_cm2']:.2e}, "
            f"tau0 {rows['box']['tau0_s']:.0f} s)"
        )
        print(
            f"   measured     1e18 {m['d1e18']:.3f}  1e17 {m['d1e17']:.3f}  1e16 {m['d1e16']:.3f}  peak {m['peak']:.2f}"
        )
        for k, o in rows.items():
            print(
                f"   {k:<12} 1e18 {o['d1e18']:.3f}  1e17 {o['d1e17']:.3f}  1e16 {o['d1e16']:.3f}  "
                f"peak {o['peak']:.2f}  imm {o['immobile']:.2f}"
            )
        res[name] = {"measured": m, "model": rows}
    for k in res[next(iter(res))]["model"]:
        e = []
        for name in res:
            m, o = res[name]["measured"], res[name]["model"][k]
            st = o["start"]
            for lv in ("d1e18", "d1e17"):
                e.append((o[lv] - st[lv]) - (m[lv] - st[lv]))
        e = np.array(e)
        print(f"{k:<12} shift error (1e18, 1e17, all cases): mean {e.mean():+.3f} um  rms {np.sqrt((e**2).mean()):.3f}")
    if a.json:
        Path(a.json).write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
