"""The reference data shipped in the package (data/reference/) are byte-identical copies of their originals, and the
SUPREM-IV files reproduce the 2026-12-18 comparison numbers."""
import csv
from importlib import resources
from pathlib import Path

import numpy as np
import pytest

from implant_diffusion import reference

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize("name,original", [
    ("hofker1975.yaml", ROOT / "tests" / "data" / "hofker1975.yaml"),
    ("nist_srm2137_table1.csv", ROOT / "validation" / "nist_srm2137" / "nist_srm2137_table1.csv"),
])
def test_copies_identical(name, original):
    assert resources.files("implant_diffusion").joinpath("data/reference", name).read_bytes() == original.read_bytes()


def test_measurements_load():
    x, c = reference.nist_srm2137()
    assert len(x) == len(c) and x[0] == pytest.approx(0.020)
    assert np.trapezoid(c, np.array(x) * 1e-4) == pytest.approx(1.013e15, rel=1e-3)   # validation/nist_srm2137
    h = reference.hofker1975_moments()
    assert sorted(h) == [30, 50, 70, 100, 150, 200]
    assert h[30]["Rp_um"] == pytest.approx(0.1015 / 1.04)


def test_suprem_moments_reproduce_v001():
    """validation/suprem4gs/implant_comparison.csv (2026-12-18 runs), compared to its printed digits."""
    n = 0
    for r in csv.DictReader((ROOT / "validation" / "suprem4gs" / "implant_comparison.csv").open()):
        if r["group"] != "IM-R":
            continue
        sp, e = r["case"].split()[0], int(r["case"].split()[1])
        key = "Rp_um" if r["quantity"].startswith("Rp") else "dRp_um"
        dec = len(r["suprem"].split(".")[1])
        assert abs(reference.suprem4gs_moments(sp)[e][key] - float(r["suprem"])) <= 0.5 * 10 ** -dec
        n += 1
    assert n == 16


def _xj(x, c, bg=1e15):
    x, c = np.asarray(x), np.asarray(c)
    i = np.where(c < bg)[0]
    i = i[i > np.argmax(c)]
    k = i[0]
    return float(np.interp(np.log(bg), [np.log(c[k]), np.log(c[k - 1])], [x[k], x[k - 1]]))


@pytest.mark.parametrize("case,xj_um", [          # validation/suprem4gs/ted_oed_result.md (2026-12-18)
    ("inert30_fermi", 0.4553), ("inert30_twodim", 0.4557), ("inert30_twodim_damage", 0.4560),
    ("inert30_fullcpl_damage", 0.4555), ("dry60_fermi", 0.5737), ("dry60_twodim", 1.0402)])
def test_suprem_anneals_reproduce_v002(case, xj_um):
    assert _xj(*reference.suprem4gs_profile(case)) == pytest.approx(xj_um, abs=5e-5)


def test_oed_handoff_value():
    rec = reference.oed_handoff()
    assert rec["value"] == pytest.approx(9.266, abs=5e-4) and rec["temperature_C"] == 1000.0


def test_unknown_case_refused():
    with pytest.raises(ValueError):
        reference.suprem4gs_profile("inert60")
