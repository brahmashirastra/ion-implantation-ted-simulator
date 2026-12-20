"""Reference data for comparisons: measurements and SUPREM-IV.GS runs, shipped in data/reference/.

None of these numbers is a parameter of the model; they are what the model is compared with.

- ``nist_srm2137()``: NIST SRM 2137 certificate (2010) Table 1, noncertified SIMS profile of 10B at 50 keV nominal in
  pre-amorphized Si; read once from the page image (copy of validation/nist_srm2137/nist_srm2137_table1.csv).
- ``hofker1975_moments()``: Hofker 1975 thesis Table 4.II, boron Rp, sigma and skewness measured by SIMS in
  amorphous Si, 30-200 keV; Rp and sigma converted to crystalline-Si density by the thesis' factor 1.04 (p.56)
  (copy of tests/data/hofker1975.yaml).
- ``suprem4gs_moments()`` and ``suprem4gs_profile(case)``: SUPREM-IV.GS 1993 (cogenda/Suprem4 eb25a07) default
  implant table and anneal runs, written by validation/suprem4gs/run_suprem4.py. Code-against-code data.
- ``oed_handoff()``: the oxidation package's mean supersaturation for dry O2, 1000 C, 60 min, as passed to
  anneal_with_ted in the OED comparison.

tests/test_reference_data.py keeps the copies identical to their originals.
"""
from __future__ import annotations

import csv
import io
import json
from importlib import resources

SUPREM_LABEL = "SUPREM-IV.GS 1993"
SUPREM_PROFILE_CASES = ("nist_b50_as_implanted", "b30_as_implanted", "inert30_fermi", "inert30_twodim",
                        "inert30_twodim_damage", "inert30_fullcpl_damage", "dry60_fermi", "dry60_twodim")


def _text(name: str) -> str:
    return resources.files("implant_diffusion").joinpath("data/reference", name).read_text(encoding="utf-8")


def _rows(name: str) -> list[dict]:
    lines = [ln for ln in _text(name).splitlines() if not ln.startswith("#")]
    return list(csv.DictReader(io.StringIO("\n".join(lines))))


def nist_srm2137() -> tuple[list[float], list[float]]:
    """([depth um], [10B concentration cm^-3]) of the certificate's SIMS table (20-320 nm)."""
    rows = _rows("nist_srm2137_table1.csv")
    return [float(r["depth_um"]) for r in rows], [float(r["c_cm3"]) for r in rows]


def hofker1975_moments() -> dict[int, dict]:
    """{energy keV: {'Rp_um', 'dRp_um', 'skewness'}} for boron, Rp and dRp at crystalline-Si density."""
    import yaml

    t = yaml.safe_load(_text("hofker1975.yaml"))["table_4II"]
    f = float(t["density_factor"])
    return {int(e): {"Rp_um": rp / f * 1e-4, "dRp_um": s / f * 1e-4, "skewness": float(g)}
            for e, (rp, s, g) in sorted(t["amorphous"].items())}


def suprem4gs_moments(species: str) -> dict[int, dict]:
    """{energy keV: {'Rp_um', 'dRp_um', 'skewness', 'kurtosis'}} of SUPREM-IV's default Pearson table (1e14 cm^-2)."""
    out = {int(r["energy_keV"]): {k: float(r[k]) for k in ("Rp_um", "dRp_um", "skewness", "kurtosis")}
           for r in _rows("suprem4gs_moments.csv") if r["species"] == species}
    if not out:
        raise ValueError(f"no SUPREM-IV moments for {species!r}")
    return out


def suprem4gs_profile(case: str) -> tuple[list[float], list[float]]:
    """([depth um], [concentration cm^-3]) of one SUPREM-IV run (see SUPREM_PROFILE_CASES)."""
    if case not in SUPREM_PROFILE_CASES:
        raise ValueError(f"unknown SUPREM-IV case {case!r}; known: {', '.join(SUPREM_PROFILE_CASES)}")
    x, c = [], []
    for r in _rows("suprem4gs_profiles.csv"):
        if r["case"] == case:
            x.append(float(r["x_um"]))
            c.append(float(r["c_cm3"]))
    return x, c


def oed_handoff() -> dict:
    """The oxidation package's OED number for dry 1000 C, 60 min, with its conditions and source."""
    return json.loads(_text("oed_handoff_1000C_60min.json"))
