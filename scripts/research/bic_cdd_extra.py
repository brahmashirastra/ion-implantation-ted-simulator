"""Extra checks for the cluster + concentration-dependent diffusion report (research/1212/cluster-cdd-report.md).

1. Cowern 1999 double count: rerun "cl+cdd cow" with the fitted S prefactor divided by the marker Fermi factor
   (x1.43 central, bic_cdd_cowern_markers.py) and the D_IC prefactor multiplied by the 800 C factor (x1.135).
2. Pool sizes for the 1e14/1e15 threshold conflict: boron above 3e18 at implant, the interstitials it takes from the
   +1 store at r_trap = 2, and what is left.
3. 1e16 reference: concentration-dependent diffusion with no TED and no clusters (S = 1).

Run: python3 -I scripts/research/bic_cdd_extra.py <tcad-plan research/1212 folder>
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import bic_cdd_bench as b  # noqa: E402

from implant_diffusion import ted  # noqa: E402
from implant_diffusion import ted_anneal as ta  # noqa: E402


def main():
    folder = Path(sys.argv[1])
    cs = list(b.cases(folder))
    dx_cm = (b.X[1] - b.X[0]) * 1e-4
    print("1. Cowern double count: x_j dev %, peak (fitted constants | corrected for marker Fermi factor)")
    s0, a0 = ted.COWERN1999_S_PREFACTOR_FIT, ted.COWERN1999_DIC_PREFACTOR_FIT_CM1S
    for fig, temp, n, dose, p0, p1, note in cs:
        if dose > 1e15 or n > 4:
            continue
        c0 = b.extend(p0)
        x1 = b.xj(p1[:, 0], p1[:, 1])
        out = []
        for sf, af in ((1.0, 1.0), (1 / 1.43, 1.135)):
            ted.COWERN1999_S_PREFACTOR_FIT, ted.COWERN1999_DIC_PREFACTOR_FIT_CM1S = s0 * sf, a0 * af
            c, _ = b.run("cl+cdd cow", c0, temp, n, dose)
            xm = b.xj(b.X, c)
            out.append(f"{100 * (xm / x1 - 1):+6.1f}, {c.max() / c0.max():.2f}" if xm and x1 else "n/a")
        ted.COWERN1999_S_PREFACTOR_FIT, ted.COWERN1999_DIC_PREFACTOR_FIT_CM1S = s0, a0
        print(f"  {fig} {temp} n={n} {dose:.0e} | " + " | ".join(out))
    print("\n2. Pool above 3e18 at implant (as-implanted profiles of 6.1, 6.2, 6.3)")
    seen = set()
    for fig, temp, n, dose, p0, p1, note in cs:
        if fig not in ("6.1", "6.2", "6.3") or fig in seen:
            continue
        seen.add(fig)
        c0 = b.extend(p0)
        pool = float(np.maximum(c0 - 3e18, 0).sum()) * dx_cm
        print(f"  {fig} dose {dose:.0e}: peak {c0.max():.2e}, boron above 3e18 {pool:.2e} cm^-2 "
              f"({pool / dose:.0%} of dose), store taken at r=2: {2 * pool:.2e} of {dose:.0e} "
              f"-> left {max(dose - 2 * pool, 0) / dose:.0%}")
    print("\n3. 1e16 with concentration-dependent diffusion only (no TED, no clusters): x_j dev %, peak")
    for fig, temp, n, dose, p0, p1, note in cs:
        if dose < 1e16:
            continue
        c0 = b.extend(p0)
        x1 = b.xj(p1[:, 0], p1[:, 1])
        c, _ = ta.anneal_with_ted(b.X, c0, "boron", float(temp), n * 2100.0, b.RP_CM, dose,
                                  concentration_dependent=True, supersaturation_override=1.0,
                                  supersaturation_duration_s=n * 2100.0)
        xm = b.xj(b.X, c)
        dev = f"{100 * (xm / x1 - 1):+6.1f}" if xm and x1 else "n/a"
        meas = p1[:, 1].max() / p0[:, 1].max()
        print(f"  {fig} {temp} n={n} | {dev}, {c.max() / c0.max():.2f} (measured peak {meas:.2f})")


if __name__ == "__main__":
    main()
