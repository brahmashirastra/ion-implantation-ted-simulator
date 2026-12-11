"""Rigor layer R1, item 1: provenance chains. Every number traced, every chain re-computed (spec R1)."""
import copy
from pathlib import Path

import pytest

from implant_diffusion import provenance as P

KNOWN = Path(__file__).parent / "data" / "provenance_known_failures.txt"


def _known():
    return {ln.strip() for ln in KNOWN.read_text("utf-8").splitlines() if ln.strip() and not ln.startswith("#")}


def test_no_new_provenance_failures():
    # ratchet (D-35): every failure is listed by name; a new one fails CI, a fixed one must be removed from the list
    res = P.check()
    got = set(P.failure_keys(res))
    new = sorted(got - _known())
    fixed = sorted(_known() - got)
    assert not new, "new provenance failures:\n" + "\n".join(new) + "\n" + P.report(res, listing=True)
    assert not fixed, "these now pass; delete them from provenance_known_failures.txt:\n" + "\n".join(fixed)


def test_every_number_is_covered_or_failing():
    res = P.check()
    c = res.counts()
    assert c["numbers"] == c["pass"] + c["fail"] and c["numbers"] > 1000


def _mutated(site, fn):
    recs = copy.deepcopy(P.load_records())
    for r in recs["records"]:
        if r["site"] == site:
            fn(r)
    return P.check(recs)


def _cats(res, where):
    return {cat for cat, w, _ in res.failures if w.startswith(where)}


def test_checker_catches_a_unit_slip():
    # Furukawa prints angstrom; a record that says nm breaks the chain
    site = "lateral.py#FURUKAWA_DX_ANGSTROM/phosphorus"
    res = _mutated(site, lambda r: r["printed"].update(units="nm"))
    assert "BROKEN" in _cats(res, site)


def test_checker_catches_a_miscopied_digit():
    site = "diffusivity.py#ICF_TABLE_7_3"
    res = _mutated(site, lambda r: r["printed"]["cells"].update({"/boron/Dp/0": "0.59"}))
    assert "BROKEN" in _cats(res, site + "/boron/Dp/0")


def test_checker_catches_a_loader_conversion_slip():
    # the constants mode hands the model k_B in eV/K; a record that expects meV/K breaks the chain
    site = "constants.py#EXACT/@lit0"
    res = _mutated(site, lambda r: r["runtime"][0].update(units="meV/K"))
    assert "BROKEN" in _cats(res, site)


def test_checker_flags_a_dropped_record_as_untraced():
    recs = copy.deepcopy(P.load_records())
    recs["records"] = [r for r in recs["records"] if r["site"] != "ted.py#E_B_EV"]
    assert "UNTRACED" in _cats(P.check(recs), "ted.py#E_B_EV")


def test_disputed_values_stay_failing():
    res = P.check()
    assert {"DISPUTED segregation.py#SI_CONSUMED_FRACTION", "DISPUTED ted.py#F_I_TABLE_7_4",
            "DISPUTED ted_anneal.py#OED_S_QUOTED"} <= set(P.failure_keys(res))


def test_gibbons_cells_corrected_to_the_sheets():
    # gibbons1975 silicon sheets, page images (PDF p.2 Sb, p.4 As, p.6 B, p.24 P); D-37
    from implant_diffusion.range_tables import GIBBONS_LSS
    rp = {"phosphorus": {200: 0.2539, 220: 0.2798, 480: 0.5959}, "arsenic": {20: 0.0159, 40: 0.0269, 200: 0.1114},
          "antimony": {10: 0.0088, 70: 0.0347, 120: 0.0529, 160: 0.0669, 380: 0.1439, 400: 0.1510, 650: 0.2421,
                       750: 0.2796, 950: 0.3559}}
    for species, rows in rp.items():
        for energy, value in rows.items():
            assert GIBBONS_LSS[species][energy][0] == value, (species, energy)
    assert GIBBONS_LSS["arsenic"][1000][1] == 0.1425
    assert GIBBONS_LSS["boron"][100][1] == 0.0710
    assert GIBBONS_LSS["boron"][120][2] == -1.220
    assert not [w for cat, w, _ in P.check().failures if cat in ("BROKEN", "DISPUTED") and "#GIBBONS_LSS/" in w]


def test_gibbons_sio2_cells_corrected_to_the_sheets():
    # gibbons1975 SiO2 sheets, page images read 2026-12-11 (excerpt PDF p.57 B, p.39 P, p.59 As, p.61 Sb); D-41
    from implant_diffusion.range_tables import GIBBONS_SIO2 as G
    assert G["boron"][10] == (0.0298, 0.0143) and G["boron"][140][0] == 0.4179
    assert G["phosphorus"][10] == (0.0108, 0.0048)
    assert G["arsenic"][60][1] == 0.0099
    assert G["antimony"][70][1] == 0.0078 and G["antimony"][110][0] == 0.0406
    assert G["antimony"][160][1] == 0.0149 and G["antimony"][190][0] == 0.0639
    assert not [w for cat, w, _ in P.check().failures if "#GIBBONS_SIO2/" in w]


@pytest.mark.parametrize("text,value", [("1.04 × 10^5", 1.04e5), ("6.57 x 10^10", 6.57e10), ("28,600", 28600.0),
                                        ("8.617 333 262", 8.617333262), ("−0.5", -0.5), ("1.04e5", 1.04e5)])
def test_printed_number_parser(text, value):
    from implant_diffusion.units import parse_printed
    assert parse_printed(text) == pytest.approx(value, rel=1e-15)
