"""Opt-in boron-interstitial cluster model (clusters.py, D-44). Expectations come from print or from derivations:
Hofker 1975 Table 6-I (tests/data/hofker1975.yaml, PDF p.91), the Chakravarthi-Dunham 2001 equations (JAP 89, 3650,
p.3652 eqs 9-12, Table I p.3651), conservation of boron, and physical bounds. None is the code's own earlier output."""
import inspect
import math
from pathlib import Path

import numpy as np
import pytest
import yaml

from implant_diffusion import clusters as cl
from implant_diffusion import range_tables as rt
from implant_diffusion.adapters import kt_ev

T6 = yaml.safe_load((Path(__file__).parent / "data" / "hofker1975.yaml").read_text(encoding="utf-8"))["table_6I"]
X_UM = np.linspace(0.0, 1.6, 801)
RP_CM = rt.range_statistics("boron", 70.0)[0] * 1e-4


def _gauss(dose):
    c, _ = rt.build_implant_profile(X_UM, "boron", 70.0, dose)
    return c * dose / (np.sum(c) * (X_UM[1] - X_UM[0]) * 1e-4)


def _ted_anneal():
    pytest.importorskip("scipy")          # ted_anneal imports the FVM solver, which needs scipy
    from implant_diffusion import ted_anneal
    return ted_anneal


def test_off_by_default():
    ted_anneal = _ted_anneal()
    assert inspect.signature(ted_anneal.anneal_with_ted).parameters["clusters"].default is None
    c0 = _gauss(1e15)
    _, info = ted_anneal.anneal_with_ted(X_UM, c0, "boron", 900.0, 60.0, RP_CM, 1e15)
    assert "clustered_cm3" not in info


def test_boron_is_conserved():
    """Zero-flux ends and a reaction that only moves boron between mobile and clustered: the dose cannot change."""
    c0 = _gauss(1e15)
    c1, info = cl.anneal_with_clusters(X_UM, c0, 900.0, 2100.0, RP_CM, 1e15, options=cl.ClusterOptions(n_steps=400))
    assert np.sum(c1) == pytest.approx(np.sum(c0), rel=1e-9)
    assert np.all(info["clustered_cm3"] <= c1 * (1 + 1e-12)) and np.all(info["clustered_cm3"] >= 0)


@pytest.mark.parametrize("temp", [800.0, 900.0, 1000.0])
def test_equilibrium_is_detailed_balance_of_eq_9(temp):
    """At R_B3I = 0, eq 9 gives C_B3I = K_B3I C_B2I C_Bi / C_I with eq 12 C_B2I = K_B2I C_B C_Bi and C_Bi = K_Bi C_B C_I
    (eq 2, Table I: 0.7, 1.3 eV; eq 10 exponent -0.1 + 1.3 eV; C_Si 5e22). Clustered boron is 3 C_B3I."""
    kt = kt_ev(temp)
    _, ci_star = cl.interstitial_constants(temp, "icf")
    c_i = 50.0 * ci_star
    k_bi, k_b2i, k_b3i = math.exp(0.7 / kt) / 5e22, math.exp(1.3 / kt) / 5e22, math.exp(1.2 / kt)
    c_total = np.array([1e18, 1e19, 3e19, 1e20])
    y = cl.equilibrium_clustered(c_total, temp, supersaturation=50.0)
    c_b = c_total - y
    c_bi = k_bi * c_b * c_i
    expect = 3 * k_b3i * (k_b2i * c_b * c_bi) * c_bi / c_i
    assert np.allclose(y, expect, rtol=1e-6)


@pytest.mark.parametrize("dose,temp", [(d, t) for d in (1e14, 1e15) for t in (900, 1000, 1100)])
def test_hofker_table_6I_band(dose, temp):
    """IM-V2 band (factor 2.5 around Table 6-I), with D extracted Hofker's way (p.90 eq 6.1). The fitted case r = 2
    was chosen against the 1e15/900 C row, so that row is not independent; the others partly are."""
    c0 = _gauss(dose)
    c1, _ = cl.anneal_with_clusters(X_UM, c0, float(temp), 2100.0, RP_CM, dose,
                                    options=cl.ClusterOptions(n_steps=1500))
    d, _ = cl.effective_diffusivity_hofker(X_UM, c0, c1, 2100.0)
    meas = T6["ted_1e14" if dose == 1e14 else "ted_1e15"][temp]
    assert meas / 2.5 <= d <= meas * 2.5


@pytest.mark.parametrize("bad", [
    dict(temp_c=1500.0), dict(time_s=-1.0), dict(dose_cm2=-1e14), dict(rp_cm=0.0),
])
def test_physical_limits_refused(bad):
    kw = dict(temp_c=900.0, time_s=10.0, rp_cm=RP_CM, dose_cm2=1e14)
    kw.update(bad)
    with pytest.raises(ValueError):
        cl.anneal_with_clusters(X_UM, _gauss(1e14), kw["temp_c"], kw["time_s"], kw["rp_cm"], kw["dose_cm2"])


def test_bad_options_and_inputs_refused():
    with pytest.raises(ValueError):
        cl.ClusterOptions(r_trap=-0.5)
    with pytest.raises(ValueError):
        cl.ClusterOptions(interstitial_set="pelaz")
    c = _gauss(1e14)
    c[5] = -1.0
    with pytest.raises(ValueError):
        cl.anneal_with_clusters(X_UM, c, 900.0, 10.0, RP_CM, 1e14)
    with pytest.raises(ValueError):
        cl.anneal_with_clusters(X_UM ** 2, _gauss(1e14), 900.0, 10.0, RP_CM, 1e14)
    ted_anneal = _ted_anneal()
    with pytest.raises(ValueError):
        ted_anneal.anneal_with_ted(X_UM, _gauss(1e14), "arsenic", 900.0, 10.0, RP_CM, 1e14, clusters=True)
    with pytest.raises(ValueError):
        ted_anneal.anneal_with_ted(X_UM, _gauss(1e14), "boron", 900.0, 10.0, RP_CM, 1e14, clusters=True,
                                   depth_dependent=True)
