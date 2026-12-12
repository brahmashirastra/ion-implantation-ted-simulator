"""Opt-in concentration-dependent diffusion of the mobile boron in the cluster model (clusters.py, D-51, proposed).

Expectations come from the printed equations, not from the code's earlier output: Fahey, Griffin and Plummer,
Rev. Mod. Phys. 61, 289 (1989), p.316 eqs 10.18-10.19 (acceptor form D* = h [D0 + D+ p/ni]) and p.338 eq 13.6
(D/D* = C_I/C_I* for f_I = 1); exact charge neutrality p = C/2 + sqrt(C^2/4 + ni^2) (Athena eq 3-6); conservation of
boron; and an independent solver (extrinsic.diffuse_variable, explicit, already tested against ICF eq 7.26).
"""
import math

import numpy as np
import pytest

from implant_diffusion import clusters as cl
from implant_diffusion import diffusivity as dv
from implant_diffusion import extrinsic as ex
from implant_diffusion import range_tables as rt

X_UM = np.linspace(0.0, 1.6, 801)
RP_CM = rt.range_statistics("boron", 70.0)[0] * 1e-4


def _gauss(dose):
    c, _ = rt.build_implant_profile(X_UM, "boron", 70.0, dose)
    return c * dose / (np.sum(c) * (X_UM[1] - X_UM[0]) * 1e-4)


def _xj(c, level):
    i = np.where(c >= level)[0][-1]
    return X_UM[i] + (X_UM[i + 1] - X_UM[i]) * math.log(c[i] / level) / math.log(c[i] / c[i + 1])


def test_off_by_default():
    opt = cl.ClusterOptions()
    assert opt.concentration_dependent is False and opt.ted_set == "icf"
    # with the option off the field switch is not read: same numbers either way
    c0 = _gauss(1e15)
    a, _ = cl.anneal_with_clusters(X_UM, c0, 900.0, 600.0, RP_CM, 1e15, options=cl.ClusterOptions(n_steps=300))
    b, _ = cl.anneal_with_clusters(X_UM, c0, 900.0, 600.0, RP_CM, 1e15,
                                   options=cl.ClusterOptions(n_steps=300, field=False))
    assert np.array_equal(a, b)


@pytest.mark.parametrize("temp", [800.0, 1000.0])
def test_diffusivity_is_fahey_eq_10_18_19(temp):
    """D* by hand from eq 10.18 (acceptor) and eq 10.19 with the icf Table 7.3 terms; limits D* -> D_i as C -> 0 and
    D* -> 2 (D0 + D+ C/ni) for C >> ni (h -> 2, p -> C)."""
    ni = dv.ni_intrinsic(temp)
    d0 = dv.arrhenius(*dv.TABLE_7_3["boron"]["D0"], temp)
    dp = dv.arrhenius(*dv.TABLE_7_3["boron"]["Dp"], temp)
    c = np.array([0.0, 0.3 * ni, ni, 10 * ni, 1e3 * ni])
    got = cl.mobile_boron_diffusivity(c, temp)
    for ci, gi in zip(c, got):
        p = dv.carrier_concentration(ci, ni)
        u = ci / (2.0 * ni)
        h = 1.0 + u / math.sqrt(u * u + 1.0)
        assert gi == pytest.approx(h * (d0 + dp * p / ni), rel=1e-12)
    assert got[0] == pytest.approx(dv.intrinsic_diffusivity("boron", temp), rel=1e-12)
    assert got[-1] == pytest.approx(2.0 * (d0 + dp * 1e3), rel=2e-3)
    nofield = cl.mobile_boron_diffusivity(c, temp, field=False)
    assert np.all(nofield <= got) and nofield[0] == pytest.approx(got[0])


def test_intrinsic_limit_matches_the_option_off():
    """Peak 1e16 at 1000 C (ni = 7.1e18): D*/D_i - 1 <= (1 + D+/D_i) C/2ni ~ 1.4e-3; profiles agree to < 0.5 %."""
    c0 = _gauss(1e14) * 1e-2
    off, _ = cl.anneal_with_clusters(X_UM, c0, 1000.0, 2100.0, RP_CM, 1e12, options=cl.ClusterOptions(n_steps=600))
    on, _ = cl.anneal_with_clusters(X_UM, c0, 1000.0, 2100.0, RP_CM, 1e12,
                                    options=cl.ClusterOptions(n_steps=600, concentration_dependent=True))
    m = off > off.max() * 1e-3
    assert np.max(np.abs(on[m] / off[m] - 1.0)) < 5e-3


def test_clusters_cannot_trap_more_interstitials_than_the_store_holds():
    """Mass balance of the {311} store: trapped interstitials <= the implant dose (the +1 store) when nothing is
    released. Before the cap, the first step of a 1e16 / 1000 C anneal trapped about 1.2x the dose."""
    for cdd in (False, True):
        _, info = cl.anneal_with_clusters(X_UM, _gauss(1e16), 1000.0, 2100.0, RP_CM, 1e16,
                                          options=cl.ClusterOptions(n_steps=1000, concentration_dependent=cdd))
        assert info["trapped_cm2"] <= 1e16 * (1.0 + 1e-9)


def test_boron_is_conserved_with_the_option_on():
    c0 = _gauss(1e16)
    c1, info = cl.anneal_with_clusters(X_UM, c0, 1000.0, 2100.0, RP_CM, 1e16,
                                       options=cl.ClusterOptions(n_steps=600, concentration_dependent=True))
    assert np.sum(c1) == pytest.approx(np.sum(c0), rel=1e-9)
    assert np.all(c1 >= 0.0) and 0.0 < info["immobile_fraction"] < 1.0


def test_implicit_step_matches_the_explicit_extrinsic_solver():
    """Same D(C) callable (ICF eq 7.44 with the eq 7.41 field), two schemes: the cluster model's backward-Euler
    tridiagonal step and extrinsic.diffuse_variable (explicit, eq 7.38 stable). Junction depths at 1e18 and 1e17
    agree within 1 %."""
    temp, time_s = 1000.0, 1800.0
    ni = dv.ni_intrinsic(temp)
    d_of_c = ex.concentration_dependent_d("boron", temp, ni, field=True)
    c0 = _gauss(1e15)
    ref, _ = ex.diffuse_variable(X_UM, c0, d_of_c, time_s)
    dx = (X_UM[1] - X_UM[0]) * 1e-4
    c, n = c0.copy(), 400
    for _ in range(n):
        pred = cl._variable_implicit(c, d_of_c(c), time_s / n, dx)
        c = cl._variable_implicit(c, d_of_c(np.maximum(0.5 * (c + pred), 0.0)), time_s / n, dx)
    for level in (1e18, 1e17):
        assert _xj(c, level) == pytest.approx(_xj(ref, level), rel=0.01)


def test_time_step_convergence():
    """The default n_steps (4000) is within 1 % of a 4x finer run for the hardest case held (1e16, 1000 C)."""
    c0 = _gauss(1e16)
    xs = []
    for n in (4000, 16000):
        c1, _ = cl.anneal_with_clusters(X_UM, c0, 1000.0, 2100.0, RP_CM, 1e16,
                                        options=cl.ClusterOptions(n_steps=n, concentration_dependent=True))
        xs.append(_xj(c1, 3e17))
    assert xs[0] == pytest.approx(xs[1], rel=0.01)


def test_ted_multiplies_the_extrinsic_diffusivity():
    """Eq 13.6 with f_I = 1: D = S D*(C). With no clustering possible (r_trap irrelevant, dose too low to cluster) a
    profile far below ni sees the same S whether or not D* is concentration dependent: the transient's x_j shift is
    the option-off shift (intrinsic limit), while a high-dose profile moves further with the option on."""
    lo = _gauss(1e14) * 1e-2
    hi = _gauss(1e16)
    on = cl.ClusterOptions(n_steps=600, concentration_dependent=True)
    off = cl.ClusterOptions(n_steps=600)
    a, ia = cl.anneal_with_clusters(X_UM, lo, 900.0, 2100.0, RP_CM, 1e14, options=on)
    b, ib = cl.anneal_with_clusters(X_UM, lo, 900.0, 2100.0, RP_CM, 1e14, options=off)
    assert ia["dt_enhanced_s"] == pytest.approx(ib["dt_enhanced_s"], rel=1e-9)
    assert _xj(a, 1e15) == pytest.approx(_xj(b, 1e15), rel=5e-3)
    c, _ = cl.anneal_with_clusters(X_UM, hi, 1000.0, 2100.0, RP_CM, 1e16, options=on)
    d, _ = cl.anneal_with_clusters(X_UM, hi, 1000.0, 2100.0, RP_CM, 1e16, options=off)
    assert _xj(c, 3e17) > _xj(d, 3e17)


def test_bad_options_refused():
    with pytest.raises(ValueError):
        cl.ClusterOptions(ted_set="pelaz1997")
    with pytest.raises(ValueError):
        cl.ClusterOptions(concentration_dependent="yes")
    with pytest.raises(ValueError):
        cl.mobile_boron_diffusivity(np.array([1e18, -1.0]), 900.0)
    with pytest.raises(ValueError):
        cl.mobile_boron_diffusivity(np.array([1e18]), 1500.0)


def test_ted_set_reaches_the_cluster_model():
    pytest.importorskip("scipy")
    from implant_diffusion import ted
    from implant_diffusion import ted_anneal as ta
    c0 = _gauss(1e15)
    _, info = ta.anneal_with_ted(X_UM, c0, "boron", 900.0, 60.0, RP_CM, 1e15,
                                 clusters=cl.ClusterOptions(n_steps=100), ted_set="cowern1999")
    assert info["ted_set"] == "cowern1999"
    assert info["S"] == pytest.approx(ted.cowern1999_supersaturation(900.0))
    assert info["tau0_s"] == pytest.approx(ted.cowern1999_tau_s(900.0, RP_CM, 1e15))
    _, info = ta.anneal_with_ted(X_UM, c0, "boron", 900.0, 60.0, RP_CM, 1e15, clusters=cl.ClusterOptions(n_steps=100))
    assert info["ted_set"] == "icf" and info["S"] == pytest.approx(ted.supersaturation(900.0))
    with pytest.raises(ValueError):
        ta.anneal_with_ted(X_UM, c0, "boron", 900.0, 60.0, RP_CM, 1e15,
                           clusters=cl.ClusterOptions(ted_set="cowern1999"), ted_set="icf")
