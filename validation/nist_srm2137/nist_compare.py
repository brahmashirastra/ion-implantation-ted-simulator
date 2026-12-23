"""IM-N1: the NIST SRM 2137 SIMS table against the implant moment sets and SUPREM-IV.GS (2026-12-18 pre-registration).

    python validation/nist_srm2137/nist_compare.py

Prints the table of result.md. All moments are taken over 0.020-0.320 um, the span of the certificate table. The
SUPREM-IV row reads its stored profile (src/implant_diffusion/data/reference/suprem4gs_profiles.csv, written by
validation/suprem4gs/run_suprem4.py).
"""
from pathlib import Path

import numpy as np

from implant_diffusion import range_tables as rt
from implant_diffusion import reference
from implant_diffusion.moments import measure_moments
from implant_diffusion.profiles import build_profile, gaussian_profile

HERE = Path(__file__).parent
X0, X1 = 0.020, 0.320                  # the table's span; every profile is cut the same way


def moments(x, c):
    x, c = np.asarray(x), np.asarray(c)
    k = (x >= X0) & (x <= X1)
    m = measure_moments(x[k], c[k])
    return m["Rp_um"], m["dRp_um"]


def main():
    xm, cm = (np.asarray(v) for v in reference.nist_srm2137())
    meas = moments(xm, cm)
    x = np.linspace(0.0, 0.6, 6001)
    rp, drp = rt.range_statistics("boron", 50)
    g = rt.gibbons_moments("boron", 50)
    c_gib, _ = build_profile(x, 1e15, g[0], g[1], g[2], g[3], model="pearson")
    rows = [("NIST SRM 2137 SIMS (10B)", *meas, ""),
            ("ICF Table 8.1 (Gaussian)", *moments(x, gaussian_profile(x, 1e15, rp, drp)),
             f"printed Rp {rp:.4f}, dRp {drp:.4f}"),
            ("Gibbons 1975 (Pearson IV)", *moments(x, c_gib), f"printed Rp {g[0]:.4f}, dRp {g[1]:.4f}"),
            ("SUPREM-IV.GS default (11B table)", *moments(*reference.suprem4gs_profile("nist_b50_as_implanted")), "")]
    print("| profile | Rp (um) | dRp (um) | Rp / NIST | dRp / NIST | in band (10 % / 20 %) | note |")
    print("|---|---|---|---|---|---|---|")
    for name, a, b, note in rows:
        ra, rb = a / meas[0], b / meas[1]
        ok = "" if name.startswith("NIST") else ("yes" if abs(ra - 1) <= 0.10 and abs(rb - 1) <= 0.20 else "NO")
        print(f"| {name} | {a:.4f} | {b:.4f} | {ra:.3f} | {rb:.3f} | {ok} | {note} |")
    dose = np.trapezoid(cm, xm * 1e-4)
    print(f"\nAll moments over {X0:.3f}-{X1:.3f} um, the span of the certificate table. "
          f"Table dose {dose:.3e} vs certified 1.018e15 (+-0.035e15) total.")


if __name__ == "__main__":
    main()
