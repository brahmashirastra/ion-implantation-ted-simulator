"""Run SUPREM-IV.GS 1993 (1-D, default sup4gs.imp and modelrc) for the comparison figures; write its profiles.

Needs a compiled cogenda/Suprem4 tree (commit eb25a07, Stanford 1993 public source; build notes in README.md) and,
for the OED row only, the oxidation package of the suite (pip install the oxidation repo):

    SUPREM4_HOME=/path/to/Suprem4 python validation/suprem4gs/run_suprem4.py

Writes, in src/implant_diffusion/data/reference/:
- suprem4gs_moments.csv: Rp, dRp, skewness and kurtosis of SUPREM-IV's as-implanted Pearson profile (bare Si,
  1e14 cm^-2) for B, P and As at 10-200 keV, measured with implant_diffusion.moments.measure_moments.
- suprem4gs_profiles.csv: SUPREM-IV depth profiles: the NIST SRM 2137 case (B 50 keV 1e15), and boron 30 keV 1e14
  into 1e15 phosphorus before and after 1000 C anneals (inert 30 min: method fermi, two.dim, two.dim + damage,
  full.cpl + damage; dry O2 60 min: method fermi, two.dim), the decks of the 2026-12-18 TED/OED comparison.
- oed_handoff_1000C_60min.json: the oxidation package's mean interstitial supersaturation for dry 1000 C, 60 min
  (thin set icf_massoud), the number the OED comparison passes to anneal_with_ted.
Code-against-code data: model-form spread, not measurements, never used as parameters by the package.
"""
from __future__ import annotations

import csv
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from implant_diffusion.moments import measure_moments  # noqa: E402

OUT = ROOT / "src" / "implant_diffusion" / "data" / "reference"
HEADER = ("# SUPREM-IV.GS B.9305 (cogenda/Suprem4 eb25a07, Stanford 1993), 1-D, default sup4gs.imp and modelrc.\n"
          "# Written by validation/suprem4gs/run_suprem4.py. Code-against-code data: not measurements, not used as\n"
          "# parameters.\n")

IMPLANT_MESH = """option quiet
mode one.dim
line x loc=0 spacing=0.002 tag=top
line x loc=0.6 spacing=0.004
line x loc=2.0 spacing=0.05 tag=bottom
region silicon xlo=top xhi=bottom
bound exposed xlo=top xhi=top
init boron conc=1e10 orient=100
"""
ANNEAL_MESH = """option quiet
mode one.dim
line x loc=0 spacing=0.002 tag=top
line x loc=0.6 spacing=0.004
line x loc=3.0 spacing=0.05
line x loc=20.0 spacing=1.0
line x loc=400.0 tag=bottom
region silicon xlo=top xhi=bottom
bound exposed xlo=top xhi=top
init phosphorus conc=1e15 orient=100
"""
# The six decks of the 2026-12-18 TED/OED comparison (tcad-plan research/1218/v002/run_s4_ted_oed.py), unchanged.
ANNEALS = {
    "inert30_fermi": ("", "fermi", "diffuse time=30 temp=1000"),
    "inert30_twodim": ("", "two.dim", "diffuse time=30 temp=1000"),
    "inert30_twodim_damage": (" damage", "two.dim", "diffuse time=30 temp=1000"),
    "inert30_fullcpl_damage": (" damage", "full.cpl", "diffuse time=30 temp=1000"),
    "dry60_fermi": ("", "fermi", "diffuse time=60 temp=1000 dryo2"),
    "dry60_twodim": ("", "two.dim", "diffuse time=60 temp=1000 dryo2"),
}
ENERGIES = (10, 15, 20, 30, 40, 50, 70, 100, 150, 200)
SPECIES = ("boron", "phosphorus", "arsenic")


def run(home: Path, deck: str) -> str:
    env = dict(os.environ, SUP4KEYFILE=f"{home}/data/suprem.uk", SUP4MODELRC=f"{home}/data/modelrc",
               SUP4IMPDATA=f"{home}/data/sup4gs.imp", SUP4MANDIR=f"{home}/help")
    with tempfile.TemporaryDirectory() as d:
        path = Path(d) / "run.in"
        path.write_text(deck)
        r = subprocess.run([str(home / "bin" / "suprem"), str(path)], capture_output=True, text=True, env=env,
                           cwd=d, timeout=1800)
    if r.returncode:
        raise RuntimeError(f"suprem exit {r.returncode}:\n{r.stdout[-2000:]}")
    return r.stdout + r.stderr


def profile(log: str, tag: str) -> tuple[np.ndarray, np.ndarray]:
    """x (um), concentration (cm^-3) printed by `print.1d` after `echo PROFILE_<tag>`."""
    pts = []
    for ln in log.split(f"PROFILE_{tag}", 1)[1].splitlines()[1:]:
        q = ln.split()
        try:
            pts.append((float(q[0]), float(q[1])))
        except (ValueError, IndexError):
            if pts:
                break
    a = np.array(pts)
    return a[:, 0], a[:, 1]


def main() -> None:
    home = Path(os.environ.get("SUPREM4_HOME", ""))
    if not (home / "bin" / "suprem").exists():
        sys.exit("set SUPREM4_HOME to a compiled cogenda/Suprem4 tree")
    OUT.mkdir(parents=True, exist_ok=True)

    moments = []
    for sp in SPECIES:
        for e in ENERGIES:
            log = run(home, IMPLANT_MESH + f"implant {sp} dose=1e14 energy={e} pearson\nselect z={sp}\n"
                      "echo PROFILE_imp\nprint.1d\n")
            x, c = profile(log, "imp")
            if sp == "boron":
                c = c - 1e10                       # the deck's 1e10 boron background
            m = measure_moments(x, np.clip(c, 0.0, None))
            moments.append({"species": sp, "energy_keV": e, "dose_cm2": 1e14, "Rp_um": f"{m['Rp_um']:.6g}",
                            "dRp_um": f"{m['dRp_um']:.6g}", "skewness": f"{m['gamma']:.4g}",
                            "kurtosis": f"{m['beta']:.4g}"})
        print(f"moments {sp}: {len(ENERGIES)} runs", file=sys.stderr)
    with (OUT / "suprem4gs_moments.csv").open("w", newline="") as f:
        f.write(HEADER + "# Pearson profile, bare <100> Si, 1e14 cm^-2; moments measured over the whole printed "
                         "profile.\n")
        w = csv.DictWriter(f, fieldnames=list(moments[0]))
        w.writeheader()
        w.writerows(moments)

    prof = []
    log = run(home, IMPLANT_MESH + "implant boron dose=1e15 energy=50 pearson\nselect z=boron\necho PROFILE_imp\n"
              "print.1d\n")
    x, c = profile(log, "imp")
    prof += [("nist_b50_as_implanted", a, b - 1e10) for a, b in zip(x, c)]
    for name, (dmg, meth, dif) in ANNEALS.items():
        deck = (ANNEAL_MESH + f"implant boron dose=1e14 energy=30 pearson{dmg}\nselect z=boron\necho PROFILE_asimp\n"
                f"print.1d\nmethod {meth}\n{dif}\nselect z=boron\necho PROFILE_final\nprint.1d\n")
        log = run(home, deck)
        if name == "inert30_fermi":
            x, c = profile(log, "asimp")
            prof += [("b30_as_implanted", a, b) for a, b in zip(x, c)]
        x, c = profile(log, "final")
        prof += [(name, a, b) for a, b in zip(x, c) if a <= 3.0]
        print(f"anneal {name}", file=sys.stderr)
    with (OUT / "suprem4gs_profiles.csv").open("w", newline="") as f:
        f.write(HEADER + "# nist_b50_*: boron 50 keV 1e15 into bare Si (11B table; background removed). b30_* and the\n"
                "# anneal cases: boron 30 keV 1e14 into 1e15 phosphorus, 1000 C; x <= 3 um; x is depth from the\n"
                "# surface after the step (the dry cases grow oxide, so their surface moves).\n")
        w = csv.writer(f)
        w.writerow(["case", "x_um", "c_cm3"])
        w.writerows((n, f"{a:.6g}", f"{b:.6g}") for n, a, b in prof)

    try:
        from oxidation_kinetics import oed
        s = float(oed.average_supersaturation(60.0, 1000.0, thin_set="icf_massoud"))
        rec = {"quantity": "mean C_I/C_I*", "value": round(s, 6), "temperature_C": 1000.0, "time_min": 60.0,
               "ambient": "dry", "thin_set": "icf_massoud",
               "source": ("oxidation_kinetics.oed.average_supersaturation (AM82 eqs 5a, 15), oxidation repo v0.0.1 "
                          "(package 0.0.1)"),
               "note": "applied here as a bare number with f_I = 1 (open OED convention, C-49)"}
        (OUT / "oed_handoff_1000C_60min.json").write_text(json.dumps(rec, indent=1) + "\n")
    except ImportError:
        print("oxidation package not installed: oed_handoff_1000C_60min.json not rewritten", file=sys.stderr)
    print(f"wrote {OUT.relative_to(ROOT)}: {len(moments)} moment rows, {len(prof)} profile points", file=sys.stderr)


if __name__ == "__main__":
    main()
