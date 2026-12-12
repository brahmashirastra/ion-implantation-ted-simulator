"""Driver for the cluster module (src/implant_diffusion/clusters.py): Hofker Table 6-I rows with the module, either
initial profile, any interstitial set / r_trap. Run: python3 -I scripts/research/bic_module_check.py [--set icf]
[--r 2] [--init hofker|gaussian] [--off] [--json] [--cdd] [--no-field] [--ted-set cowern1999]"""
import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import bic_prototype as proto  # noqa: E402  (initial profiles, Hofker table)

from implant_diffusion import clusters as cl  # noqa: E402
from implant_diffusion import range_tables as rt  # noqa: E402

T_ANNEAL = 35 * 60.0


def run(dose, temp, opts, init="hofker", off=False, time_s=T_ANNEAL, state=None, c0=None):
    proto.INIT = init
    x_um = proto.X * 1e4
    if c0 is None:
        c0 = proto.initial_profile(dose)
    rp = rt.range_statistics("boron", 70.0)[0] * 1e-4
    o = opts if not off else cl.ClusterOptions(r_trap=0.0)
    if off:   # no clusters at all: make the reaction inert by a zero-boron trick is wrong; use prototype "none"
        out = proto.anneal(dose, temp, model="none")
        return out["c0"], out["c"], {"immobile_fraction": 0.0, "tau_eff_s": out["tau0"], "tau0_s": out["tau0"]}
    c1, info = cl.anneal_with_clusters(x_um, c0, temp, time_s, rp, dose, options=o, state=state)
    return c0, c1, info


def table(opts, init="hofker", off=False):
    rows = []
    for (dose, temp), meas in proto.HOFKER.items():
        c0, c1, info = run(dose, temp, opts, init, off)
        d, rms = cl.effective_diffusivity_hofker(proto.X * 1e4, c0, c1, T_ANNEAL)
        rows.append(dict(dose=dose, T=temp, D=d, meas=meas, ratio=d / meas, imm=round(info["immobile_fraction"], 3),
                         tau0=round(info["tau0_s"], 1), tau_eff=round(info["tau_eff_s"], 1), rms=round(rms, 3)))
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--set", default="icf", choices=cl.INTERSTITIAL_SETS)
    p.add_argument("--r", type=float, default=cl.R_TRAP_FIT)
    p.add_argument("--init", default="hofker", choices=["hofker", "gaussian"])
    p.add_argument("--release", action="store_true")
    p.add_argument("--off", action="store_true")
    p.add_argument("--json", action="store_true")
    p.add_argument("--cdd", action="store_true", help="concentration-dependent diffusion of mobile boron (D-51)")
    p.add_argument("--no-field", action="store_true")
    p.add_argument("--ted-set", default="icf", choices=["icf", "cowern1999"])
    a = p.parse_args()
    opts = cl.ClusterOptions(interstitial_set=a.set, r_trap=a.r, release=a.release, concentration_dependent=a.cdd,
                             field=not a.no_field, ted_set=a.ted_set)
    rows = table(opts, a.init, a.off)
    if a.json:
        print(json.dumps(rows))
    else:
        for r in rows:
            print(f"{r['dose']:.0e} {r['T']} ratio {r['ratio']:6.2f} imm {r['imm']:.2f} tau0 {r['tau0']} "
                  f"tau_eff {r['tau_eff']} rms {r['rms']}")
