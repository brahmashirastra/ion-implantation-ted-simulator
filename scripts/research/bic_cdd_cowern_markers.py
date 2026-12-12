"""Double-count check (D-52 vs D-50): how much Fermi-level enhancement sits inside Cowern 1999's measured S.

Cowern et al., PRL 82, 4460 (1999): p.1 "thin, lightly B-doped marker layers" in intrinsic Si; p.2 Fig. 1 (page image
read Dec 12) shows the as-grown marker peaks just under 1e18 cm^-3. S = D_B / D_B^eq with D_B^eq Fair's intrinsic
value (p.2), so if the markers are extrinsic at the anneal temperature, his S carries a factor F = <D*(C)> / D_i.
Here a Gaussian marker (peak and width bracketed, since the peak is read only to "just under 1e18") is broadened by a
small amount with D = D*(C) (Fahey eqs 10.18-10.19, clusters.mobile_boron_diffusivity) and with D = D_i, and
F = (variance growth with D*) / (variance growth with D_i). The cowern1999 S0 (D-50) is a log-mean over 3 plateau
points at each of 600, 700 and 800 C (base_ted_models.fit_cowern), so the bias it inherits is exp(mean ln F).
Run: python3 -I scripts/research/bic_cdd_cowern_markers.py
"""
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from implant_diffusion import clusters as cl  # noqa: E402
from implant_diffusion import diffusivity as dv  # noqa: E402

X = np.linspace(-0.2, 0.2, 2001)          # um, marker centred at 0 (far from the surface)
DX = (X[1] - X[0]) * 1e-4


def var(c):
    m = np.sum(c)
    mu = np.sum(X * c) / m
    return np.sum((X - mu) ** 2 * c) / m


def factor(temp, peak, sigma_um, w_target_um=0.010):
    c0 = peak * np.exp(-0.5 * (X / sigma_um) ** 2)
    di = dv.intrinsic_diffusivity("boron", temp)
    t = (w_target_um * 1e-4) ** 2 / (2.0 * di)          # time for w = 10 nm at D_i (S folded into time)
    out = []
    for cdd in (False, True):
        c, n = c0.copy(), 200
        for _ in range(n):
            if cdd:
                p = cl._variable_implicit(c, cl.mobile_boron_diffusivity(c, temp), t / n, DX)
                c = cl._variable_implicit(c, cl.mobile_boron_diffusivity(np.maximum(0.5 * (c + p), 0), temp), t / n,
                                          DX)
            else:
                c = cl._variable_implicit(c, np.full(c.size, di), t / n, DX)
        out.append(var(c) - var(c0))
    return out[1] / out[0]


if __name__ == "__main__":
    print("T_C  ni        F for peak/sigma: 6e17/15nm  8e17/15nm  1e18/15nm  8e17/10nm  8e17/25nm")
    lnF = {}
    for temp in (600.0, 700.0, 800.0, 900.0):
        fs = [factor(temp, p, s) for p, s in ((6e17, 0.015), (8e17, 0.015), (1e18, 0.015), (8e17, 0.010),
                                               (8e17, 0.025))]
        lnF[temp] = [math.log(f) for f in fs]
        print(f"{temp:.0f}  {dv.ni_intrinsic(temp):.2e}  " + "  ".join(f"{f:9.3f}" for f in fs))
    for j, lab in enumerate(("6e17/15nm", "8e17/15nm", "1e18/15nm", "8e17/10nm", "8e17/25nm")):
        b = math.exp(np.mean([lnF[t][j] for t in (600.0, 700.0, 800.0)]))
        print(f"S0 bias (log-mean of 600/700/800 C) for {lab}: x{b:.3f}")
