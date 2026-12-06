"""
solver.py

Explicit finite-difference solver for Fick's second law. Integrated
Circuit Fabrication (ICF) eqs 7.35 to 7.39. Constant diffusivity
only; extrinsic.py handles D varying with concentration.

Units: depth in um, D in cm^2/s, time in seconds, C in cm^-3.
"""

from __future__ import annotations

import numpy as np

from . import constants
from .refusals import check_nonnegative


def diffuse(x_um, c0_cm3, d_cm2s, time_s):
    """
    Anneal a profile for time_s at constant diffusivity.

    Explicit scheme, eq 7.37. The eq 7.38 stability limit
    r = D dt / dx^2 <= 1/2 is enforced by choosing the time step, not
    by trusting the caller.
    """
    x = np.asarray(x_um, dtype=float)
    c = np.asarray(c0_cm3, dtype=float).copy()
    dx_um = x[1] - x[0]
    if not np.allclose(np.diff(x), dx_um):
        raise ValueError("solver expects a uniform grid")
    if d_cm2s <= 0.0:
        raise ValueError("diffusivity must be positive")
    check_nonnegative("time_s", time_s)
    dx_cm = dx_um * 1e-4

    # Eq 7.38: dt cannot exceed 0.5 dx^2 / D. Round the step count up,
    # which shrinks dt and lands exactly on time_s, so r stays at or
    # below one half.
    dt_max = 0.5 * dx_cm ** 2 / d_cm2s
    n_steps = max(1, int(np.ceil(time_s / dt_max)))
    dt = time_s / n_steps
    r = d_cm2s * dt / dx_cm ** 2

    # Eq 7.37 on every interior node at once. The right side is built
    # entirely from the old array before anything is written, so all
    # nodes update from the same time level.
    for _ in range(n_steps):
        c_new = c.copy()
        # The bracket is C(i-1) - 2 C(i) + C(i+1), twice the difference between
        # a node and the average of its neighbours. Nodes below that
        # average rise, nodes above it fall. That is diffusion.
        c_new[1:-1] = c[1:-1] + r * (c[:-2] - 2.0 * c[1:-1] + c[2:])

        # No flux through either end, done with a mirror ghost node: the
        # ghost equals the inside neighbour, so the edge bracket becomes
        # 2 (C(1) - C(0)).
        #
        # At the surface that is physical, dopant cannot leave the wafer.
        # At the deep end it is the caller's job to put the boundary far
        # enough out that nothing reaches it. Mirror boundaries conserve
        # the trapezoid dose exactly, which test 1 checks.
        c_new[0] = c[0] + r * 2.0 * (c[1] - c[0])
        c_new[-1] = c[-1] + r * 2.0 * (c[-2] - c[-1])
        c = c_new

    return c, {"n_steps": n_steps, "dt_s": dt, "r": r}

# Self-tests: dose conservation, the eq 8.9 spreading law, and the eq
# 7.38 stability limit shown working and failing.
def _selftest(check=lambda label: None):
    """Legacy numbered self-test; check(label) is called as each numbered check starts."""
    print(constants.banner())  # I2: every run names its constants mode
    from .diffusivity import set_banner
    print(set_banner())  # I3: and its diffusivity set
    from .diffusivity import intrinsic_diffusivity
    from .moments import measure_moments

    check("1")
    # Test 1: dose conservation and the eq 8.9 closed form. A buried
    # Gaussian stays Gaussian and spreads to variance dRp^2 + 2 D t, so
    # moments.py can check the prediction directly.
    x = np.linspace(0.0, 0.8, 1601)
    drp0, rp0, dose = 0.05, 0.40, 1e14
    drp_cm = drp0 * 1e-4
    c0 = dose / (np.sqrt(2.0 * np.pi) * drp_cm) * np.exp(
        -0.5 * ((x - rp0) / drp0) ** 2)
    d = intrinsic_diffusivity("boron", 1000.0)
    t = 600.0
    c1, info = diffuse(x, c0, d, t)
    q0 = np.trapezoid(c0, x) * 1e-4
    q1 = np.trapezoid(c1, x) * 1e-4
    print(f"(1) r = {info['r']:.3f}, steps = {info['n_steps']}; dose "
          f"{q0:.4e} in, {q1:.4e} out, rel {abs(q1 - q0) / q0:.1e}")
    assert abs(q1 - q0) / q0 < 1e-12

    check("2")
    mom = measure_moments(x, c1)
    drp_pred = np.sqrt(drp0 ** 2 + 2.0 * d * t / 1e-8)
    print(f"(2) spreading: measured dRp {mom['dRp_um'] * 1e3:.2f} nm vs "
          f"eq 8.9 prediction {drp_pred * 1e3:.2f} nm")
    assert abs(mom["dRp_um"] - drp_pred) / drp_pred < 2e-3
    assert abs(mom["gamma"]) < 1e-3
    assert c1.max() < c0.max()

    check("3")
    # Test 2: the stability limit from both sides. At r = 0.50 the same
    # bump stays bounded and non-negative. At r = 0.55 the node's own
    # weight goes negative, so the update stops being an average and
    # the oscillation grows without limit.
    bump = np.zeros(101)
    bump[50] = 1.0
    for r_test in (0.50, 0.55):
        b = bump.copy()
        for _ in range(60):
            bn = b.copy()
            bn[1:-1] = b[1:-1] + r_test * (b[:-2] - 2.0 * b[1:-1] + b[2:])
            bn[0] = b[0] + r_test * 2.0 * (b[1] - b[0])
            bn[-1] = b[-1] + r_test * 2.0 * (b[-2] - b[-1])
            b = bn
        print(f"(3) r = {r_test}: min {b.min():+.2e}, max {b.max():+.2e}")
        if r_test <= 0.5:
            assert b.min() >= 0.0 and b.max() <= 1.0
        else:
            assert b.min() < -0.1
    print("self-test OK: eq 7.37 conserves dose, reproduces the eq 8.9 "
          "spreading law, and fails exactly past the eq 7.38 limit")


if __name__ == "__main__":
    _selftest()
