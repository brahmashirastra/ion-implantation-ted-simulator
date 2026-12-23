"""L0 code verification (2026-12-18, part of v0.0.1): the explicit solver against the analytic spread of a Gaussian
at constant D.

A Gaussian of standard deviation s0 under constant D stays Gaussian with s^2 = s0^2 + 2 D t (an independent derivation,
not the code's own output). At fixed r = D dt/dx^2 the scheme of eq 7.37 is second order in dx.
"""
import numpy as np

from implant_diffusion.solver import diffuse


def _err(n, D=1e-13, t=3600.0, s0=0.03, L=4.0):
    x = np.linspace(0, L, n)

    def exact(s):
        return np.exp(-(x - L / 2) ** 2 / (2 * s * s)) / s

    c, _ = diffuse(x, exact(s0), D, t)
    s1 = np.sqrt(s0 ** 2 + 2 * D * t * 1e8)       # cm^2 -> um^2
    return np.max(np.abs(c - exact(s1))) / np.max(exact(s1)), x[1] - x[0]


def test_explicit_solver_is_second_order_in_space():
    (e1, h1), (e2, h2) = _err(201), _err(401)
    order = np.log(e1 / e2) / np.log(h1 / h2)
    assert 1.8 <= order <= 2.2, order
    assert e2 < 1e-3
