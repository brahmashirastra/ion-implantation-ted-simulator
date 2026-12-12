"""Heat-up / cool-down ramp for the box TED anneal (ted_ramp, D-49).

Expectations come from independent derivations, not from the code's output:
- isothermal limit: an infinitely fast ramp must give the isothermal box budget;
- quadrature: the store drained on a ramp is the integral of dt / tau(T(t)) and the budget the integral of
  D_A(T) x enhancement(T) while the store lasts, here evaluated with scipy.integrate.quad and brentq on the eq 8.43,
  8.47 and 7.52 functions, an integrator independent of the code's fixed-step march;
- dose conservation (the diffusion operator conserves the dose with zero-flux ends);
- for boron, the TED excess budget per drained interstitial, D_A (enh - 1) tau, grows as T falls (checked below),
  so any ramp can only add budget and a slower ramp adds more.
"""
import math

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq

from implant_diffusion.diffusivity import intrinsic_diffusivity
from implant_diffusion.range_tables import range_statistics
from implant_diffusion.ted import supersaturation, tau_enhanced_s
from implant_diffusion.ted_anneal import anneal_with_ted
from implant_diffusion.ted_ramp import ramp_budget

RP = range_statistics("boron", 70.0)[0] * 1e-4
Q = 1e14
X = np.linspace(0.0, 1.5, 751)


def _profile():
    rp_um, drp_um = range_statistics("boron", 70.0)
    c = Q / (math.sqrt(2 * math.pi) * drp_um * 1e-4) * np.exp(-0.5 * ((X - rp_um) / drp_um) ** 2)
    return c


def _enh(t):          # boron: f_I = 1, frozen vacancies -> D = D_A S
    return supersaturation(t)


def test_off_is_unchanged():
    c0 = _profile()
    a, ia = anneal_with_ted(X, c0, "boron", 1000.0, 600.0, RP, Q)
    b, ib = anneal_with_ted(X, c0, "boron", 1000.0, 600.0, RP, Q, ramp=None)
    assert np.array_equal(a, b)
    assert ia == ib


def test_isothermal_limit():
    b = ramp_budget("boron", 1000.0, 600.0, RP, Q, {"up_c_per_s": 1e8, "down_c_per_s": 1e8, "start_c": 600.0})
    assert b["dt_total_cm2"] == pytest.approx(b["dt_isothermal_cm2"], rel=1e-6)
    c0 = _profile()
    iso, _ = anneal_with_ted(X, c0, "boron", 1000.0, 600.0, RP, Q)
    fast, info = anneal_with_ted(X, c0, "boron", 1000.0, 600.0, RP, Q,
                                 ramp={"up_c_per_s": 1e8, "start_c": 600.0})
    assert np.max(np.abs(fast - iso)) / np.max(iso) < 1e-4
    assert info["dt_isothermal_cm2"] == pytest.approx(info["dt_total_cm2"], rel=1e-6)


@pytest.mark.parametrize("rate,t_hold", [(100.0, 1000.0), (0.5, 1000.0), (2.0, 900.0)])
def test_linear_ramp_matches_quadrature(rate, t_hold):
    t0 = 600.0
    b = ramp_budget("boron", t_hold, 0.0, RP, Q, {"up_c_per_s": rate, "start_c": t0})
    up = b["phases"]["up"]
    def drain(t):
        return 1.0 / (rate * tau_enhanced_s(t, RP, Q))

    total = quad(drain, t0, t_hold, limit=200, epsrel=1e-10)[0]
    if total < 1.0:      # store survives the ramp
        t_star = t_hold
        assert up["store_spent"] == pytest.approx(total, rel=2e-4)
    else:                # store runs out at t_star
        t_star = brentq(lambda tt: quad(drain, t0, tt, limit=200, epsrel=1e-12)[0] - 1.0, t0, t_hold, xtol=1e-9)
        assert up["store_spent"] == pytest.approx(1.0, rel=1e-9)
    ted = quad(lambda t: intrinsic_diffusivity("boron", t) * _enh(t) / rate, t0, t_star, limit=200)[0]
    norm = quad(lambda t: intrinsic_diffusivity("boron", t) / rate, t_star, t_hold, limit=200)[0] \
        if t_star < t_hold else 0.0
    assert up["dt_cm2"] == pytest.approx(ted + norm, rel=2e-3)


def test_exponential_ramp_matches_quadrature():
    th, t0, tau_th, within = 1000.0, 25.0, 30.0, 4.0
    b = ramp_budget("boron", th, 0.0, RP, Q, {"up_time_constant_s": tau_th, "start_c": t0, "within_c": within})
    up = b["phases"]["up"]
    dur = tau_th * math.log((th - t0) / within)
    assert up["duration_s"] == pytest.approx(dur, rel=1e-12)
    def T(t):
        return th - (th - t0) * math.exp(-t / tau_th)

    def drain(t):
        return 1.0 / tau_enhanced_s(T(t), RP, Q)

    pts = list(np.linspace(0, dur, 41)[1:-1])
    total = quad(drain, 0.0, dur, points=pts, limit=400)[0]
    if total < 1.0:
        assert up["store_spent"] == pytest.approx(total, rel=2e-4)
        ted = quad(lambda t: intrinsic_diffusivity("boron", T(t)) * _enh(T(t)), 0.0, dur, points=pts, limit=400)[0]
        assert up["dt_cm2"] == pytest.approx(ted, rel=2e-3)
    else:
        ts = brentq(lambda tt: quad(drain, 0.0, tt, limit=400)[0] - 1.0, 0.0, dur, xtol=1e-9)
        ted = quad(lambda t: intrinsic_diffusivity("boron", T(t)) * _enh(T(t)), 0.0, ts, limit=400)[0]
        norm = quad(lambda t: intrinsic_diffusivity("boron", T(t)), ts, dur, limit=400)[0]
        assert up["dt_cm2"] == pytest.approx(ted + norm, rel=2e-3)


def test_dose_conserved():
    c0 = _profile()
    c, info = anneal_with_ted(X, c0, "boron", 900.0, 2100.0, RP, Q,
                              ramp={"up_c_per_s": 1.0, "down_c_per_s": 1.0, "start_c": 600.0})
    assert np.trapezoid(c, X) == pytest.approx(np.trapezoid(c0, X), rel=1e-10)
    assert info["dt_total_cm2"] > info["dt_isothermal_cm2"]


def test_slower_ramp_adds_budget_for_boron():
    # prerequisite from the derivation: D_A (S - 1) tau falls with T between 600 and 1100 C for boron
    per = [intrinsic_diffusivity("boron", t) * (supersaturation(t) - 1) * tau_enhanced_s(t, RP, Q)
           for t in range(600, 1101, 25)]
    assert all(a > b for a, b in zip(per, per[1:]))
    ex = [ramp_budget("boron", 1000.0, 2100.0, RP, Q, {"up_c_per_s": r, "start_c": 600.0})["dt_excess_cm2"]
          for r in (0.2, 1.0, 10.0, 1e6)]
    assert ex[0] > ex[1] > ex[2] > ex[3]


def test_start_temperature_below_500C_does_not_matter():
    a = ramp_budget("boron", 1000.0, 600.0, RP, Q, {"up_c_per_s": 1.0, "start_c": 25.0})
    b = ramp_budget("boron", 1000.0, 600.0, RP, Q, {"up_c_per_s": 1.0, "start_c": 500.0})
    assert a["dt_total_cm2"] == pytest.approx(b["dt_total_cm2"], rel=1e-6)


@pytest.mark.parametrize("ramp,msg", [
    ({}, "exactly one"),
    ({"up_c_per_s": 1.0, "up_time_constant_s": 5.0}, "exactly one"),
    ({"up_c_per_s": 0.0}, None),
    ({"up_c_per_s": -1.0}, None),
    ({"up_c_per_s": 1.0, "down_c_per_s": 1.0, "down_time_constant_s": 3.0}, "at most one"),
    ({"up_c_per_s": 1.0, "start_c": 1000.0}, "below the hold"),
    ({"up_c_per_s": 1.0, "end_c": 1200.0}, "below the hold"),
    ({"up_c_per_s": 1.0, "rate": 3}, "unknown"),
    ({"up_time_constant_s": 5.0, "start_c": 998.0}, "within_c"),
])
def test_refusals(ramp, msg):
    with pytest.raises(ValueError, match=msg):
        ramp_budget("boron", 1000.0, 600.0, RP, Q, ramp)


def test_refuses_above_melting_and_combinations():
    with pytest.raises(ValueError, match="melting"):
        ramp_budget("boron", 1450.0, 60.0, RP, Q, {"up_c_per_s": 1.0})
    c0 = _profile()
    for kw in ({"depth_dependent": True}, {"concentration_dependent": True},
               {"supersaturation_override": 5.0, "supersaturation_duration_s": 60.0}):
        with pytest.raises(ValueError, match="box model only"):
            anneal_with_ted(X, c0, "boron", 1000.0, 600.0, RP, Q, ramp={"up_c_per_s": 1.0}, **kw)


def test_zero_dose_is_intrinsic_on_the_history():
    rate = 1.0
    b = ramp_budget("boron", 1000.0, 600.0, RP, 0.0, {"up_c_per_s": rate, "start_c": 600.0})
    assert b["dt_excess_cm2"] == 0.0
    up = quad(lambda t: intrinsic_diffusivity("boron", t) / rate, 600.0, 1000.0, limit=200)[0]
    assert b["dt_total_cm2"] == pytest.approx(up + intrinsic_diffusivity("boron", 1000.0) * 600.0, rel=2e-3)
