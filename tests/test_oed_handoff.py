"""The oxidation-to-implant OED handoff record (tcad-plan DONE.md D11, register C-49; D-40).

No repo imports another, so ox_record() copies the block the oxidation repo writes in thermal_history.json.
Nothing here validates an oxidation-enhanced diffusivity: the test is that a mismatched record is refused.
"""
import numpy as np
import pytest

from implant_diffusion.ted_anneal import anneal_with_ted

X = np.linspace(0.0, 0.4, 801)          # depth, um
C0 = 1e18 * np.exp(-0.5 * ((X - 0.1) / 0.04) ** 2)


def ox_record(**changes):
    rec = {"quantity": "C_I/C_I*", "value": 9.27, "temperature_C": 1000.0, "f_I_set": "am82",
           "K_set": "am82_eq5a", "si_consumed_fraction": 0.44, "source": "antoniadis1982 eqs 5a, 15"}
    rec.update(changes)
    return rec


def run(s, temp_c=1000.0):
    # since D-45 an override needs the time it acts; here the whole 10 s anneal
    return anneal_with_ted(X, C0, "boron", temp_c, 10.0, 1e-5, 5e13, supersaturation_override=s,
                           supersaturation_duration_s=10.0, vacancy_model="steady_state")


def test_record_from_the_oxidation_repo_is_refused():
    # AM82's S goes with AM82's f_I (0.30 for boron); this package uses ICF Table 7.4 (1.0)
    with pytest.raises(ValueError, match="f_I"):
        run(ox_record())


def test_matching_record_equals_the_bare_number():
    c_rec, i_rec = run(ox_record(f_I_set="icf", value=3.0))
    c_num, i_num = run(3.0)
    np.testing.assert_array_equal(c_rec, c_num)
    assert i_rec["supersaturation_convention"] == {"f_I_set": "icf", "K_set": "am82_eq5a",
                                                   "si_consumed_fraction": 0.44}
    assert i_num["supersaturation_convention"] is None


@pytest.mark.parametrize("changes,match", [
    ({"quantity": "C_V/C_V*"}, "quantity"),
    ({"temperature_C": 1100.0}, "temperature"),
    ({"si_consumed_fraction": 0.455}, "si_consumed_fraction"),
])
def test_other_mismatches_are_refused(changes, match):
    with pytest.raises(ValueError, match=match):
        run(ox_record(f_I_set="icf", **changes))


@pytest.mark.parametrize("key", ["quantity", "value", "temperature_C", "f_I_set", "K_set", "si_consumed_fraction"])
def test_incomplete_record_is_refused(key):
    rec = ox_record(f_I_set="icf")
    del rec[key]
    with pytest.raises(ValueError, match=key):
        run(rec)
