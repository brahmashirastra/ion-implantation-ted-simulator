"""Write site/panels.json, the settings of the live slider page (site/, published on GitHub Pages).

The page in site/ (index.html, app.js, style.css, worker.js) is byte-identical in both process repos; only PAGE
and GROUPS below differ. Each panel calls one function of the package's ``interactive`` module with the control
values as keyword arguments, so the page and the notebooks in examples/notebooks/ draw the same figures. Run after
building the wheel into site/wheels/:

    pip wheel . --no-deps -w site/wheels && python scripts/make_site.py

Control kinds: ``slider`` (linear), ``log`` (the slider moves in powers of ten; min and max are values, step is in
decades), ``int`` and ``select``. A select may carry ``options_by`` ({"control": name, "map": {value: options}}) to
list its options by the value of another control, and any control may carry ``show_when`` ({"control": name, "in":
[values]}) to appear only for some values of another control.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SITE = ROOT / "site"
sys.path.insert(0, str(ROOT / "src"))

from implant_diffusion import interactive as ix  # noqa: E402

OX_REPO = "https://github.com/brahmashirastra/deal-grove-thermal-oxidation"
OX_DEMO = "https://brahmashirastra.github.io/deal-grove-thermal-oxidation/"
IM_REPO = "https://github.com/brahmashirastra/ion-implantation-ted-simulator"
BLOB = IM_REPO + "/blob/main/"


def slider(name, label, value, lo, hi, step, unit="", kind="slider", digits=None):
    c = {"name": name, "label": label, "kind": kind, "value": value, "min": lo, "max": hi, "step": step, "unit": unit}
    if digits is not None:
        c["digits"] = digits
    return c


def select(name, label, value, options):
    return {"name": name, "label": label, "kind": "select", "value": value, "options": list(options)}


def log(name, label, value, lo_exp, hi_exp, step, unit=""):
    """A slider that moves in powers of ten; min and max are given as exponents."""
    return slider(name, label, value, 10.0 ** lo_exp, 10.0 ** hi_exp, step, unit, kind="log")


PAGE = {
    "kicker": "Silicon process simulation · ion implantation and dopant diffusion",
    "title": "Implant and anneal: interactive figures",
    "lede": "Pyodide runs the package's own code; every panel calls one public plot function with the controls as "
            "arguments.",
    "module": "implant_diffusion.interactive",
    "packages": ["numpy", "scipy", "matplotlib", "pyyaml"],
    "download": "about 25 MB",
    "links": [
        {"label": "Code on GitHub", "href": IM_REPO},
        {"label": "Notebooks", "href": IM_REPO + "/tree/main/examples/notebooks"},
        {"label": "PROVENANCE.md", "href": BLOB + "PROVENANCE.md"},
        {"label": "Thermal oxidation, interactive", "href": OX_DEMO},
        {"label": "Oxidation code", "href": OX_REPO},
    ],
    "footer": [
        {"label": "Runtime.", "text": "Pyodide 0.29.5 (jsdelivr) runs in a worker thread. The first visit downloads "
                                      "about 25 MB (Python, numpy, scipy, matplotlib, the package wheel); the "
                                      "browser caches it afterwards."},
        {"label": "Notebooks.", "text": "The same functions drive the ipywidgets notebooks",
         "links": [{"label": name, "href": IM_REPO + "/blob/main/examples/notebooks/" + name}
                   for name in ("explore_implant.ipynb", "explore_anneal.ipynb")]},
        {"label": "Provenance.", "text": "Every constant and data set is traced in",
         "links": [{"label": "PROVENANCE.md", "href": BLOB + "PROVENANCE.md"}]},
    ],
}

GROUPS = [
    {"title": "Implant", "text": ("The package refuses energies outside ICF Table 8.1 (10 to 200 keV) and shapes "
                                  "below the bell-shape floor; the figure then states the refusal."), "panels": [
        {"id": "profile", "fn": "implant_profile", "title": "As-implanted profile",
         "caption": ("Dopant concentration against depth for one implant: a Gaussian from ICF Table 8.1, or a profile "
                     "from the three Gibbons moments, against the Gaussian of the same Rp and ΔRp."),
         "controls": [
             select("species", "Species", "boron", ix.SPECIES),
             slider("energy_kev", "Energy", 40, 5, 250, 5, "keV"),
             log("dose_cm2", "Dose", 1e15, 12, 16, 0.25, "cm⁻²"),
             select("model", "Profile model", "gaussian", ix.PROFILE_MODELS),
         ]},
        {"id": "pearson", "fn": "pearson_shape", "title": "Profile shape from its moments",
         "caption": ("Skewness γ tilts the profile; kurtosis β sets the weight of its tails. The package selects the "
                     "Pearson type the moments call for and refuses points below the bell-shape floor."),
         "controls": [
             slider("gamma", "Skewness γ", 0.5, -1.5, 1.5, 0.05),
             slider("beta", "Kurtosis β", 3.5, 1.0, 8.0, 0.05),
             slider("rp_nm", "Projected range Rp", 100, 20, 400, 10, "nm"),
             slider("drp_nm", "Straggle ΔRp", 40, 5, 150, 5, "nm"),
             log("dose_cm2", "Dose", 1e15, 12, 16, 0.25, "cm⁻²"),
         ]},
        {"id": "mask", "fn": "masked_implant", "title": "Implant through a mask edge",
         "caption": ("The implant in two dimensions at an opaque mask edge (opening 0) or through a window of the "
                     "given width, with the lateral straggle of the chosen source."),
         "controls": [
             select("species", "Species", "phosphorus", ix.SPECIES),
             slider("energy_kev", "Energy", 50, 10, 200, 5, "keV"),
             log("dose_cm2", "Dose", 1e15, 12, 16, 0.25, "cm⁻²"),
             select("lateral_source", "Lateral straggle source", "gibbons1975", ix.LATERAL_SOURCES),
             slider("opening_nm", "Mask opening", 0, 0, 400, 10, "nm"),
             {**slider("z_over_rp", "Depth for Hobler (z/Rp)", 1.0, 0.2, 2.0, 0.1),
              "show_when": {"control": "lateral_source", "in": ["hobler1987"]}},
         ]},
    ]},
    {"title": "Anneal", "text": "", "panels": [
        {"id": "diffusivity", "fn": "diffusivity_sets", "title": "Diffusivity sets compared",
         "caption": ("Intrinsic diffusivity of one dopant from each named set, 800 to 1200 °C. The dots mark the "
                     "chosen temperature. A set is drawn only over its own range."),
         "controls": [
             select("species", "Species", "boron", ix.SPECIES),
             slider("temp_c", "Temperature", 1000, 800, 1200, 10, "°C"),
         ]},
        {"id": "ted", "fn": "ted_anneal", "title": "Transient enhanced diffusion",
         "caption": ("Implant damage enhances diffusion early in an anneal. With the starting values the colder, "
                     "longer anneal (800 °C, 120 s) moves boron further than the hotter, shorter one (1000 °C, "
                     "10 s), as in ICF figure 8.35."),
         "controls": [
             select("species", "Species", "boron", ix.SPECIES),
             slider("energy_kev", "Energy", 10, 10, 200, 5, "keV"),
             log("dose_cm2", "Dose", 5e13, 12, 15, 0.1, "cm⁻²"),
             slider("temp_c", "First anneal, temperature", 800, 700, 1100, 10, "°C"),
             log("time_s", "First anneal, time", 120, 0, 3, 0.1, "s"),
             slider("compare_temp_c", "Second anneal, temperature", 1000, 700, 1100, 10, "°C"),
             log("compare_time_s", "Second anneal, time", 10, 0, 3, 0.1, "s"),
         ]},
        {"id": "chain", "fn": "implant_and_anneal", "title": "Implant, anneal, junction and sheet resistance",
         "caption": ("One chain: Gaussian implant (ICF Table 8.1), anneal with TED (set icf, box model), then "
                     "junction depth against the background doping and sheet resistance (ICF eq 7.4)."),
         "controls": [
             select("species", "Species", "boron", ix.SPECIES),
             slider("energy_kev", "Energy", 40, 10, 200, 5, "keV"),
             log("dose_cm2", "Dose", 1e15, 12, 16, 0.25, "cm⁻²"),
             slider("temp_c", "Anneal temperature", 1000, 700, 1100, 10, "°C"),
             log("time_s", "Anneal time", 600, 0, 4, 0.1, "s"),
             log("background_cm3", "Background doping", 1e15, 14, 17, 0.25, "cm⁻³"),
             select("model", "Mobility model", "caughey_thomas1967", ["caughey_thomas1967", "masetti1983"]),
         ]},
        {"id": "solver", "fn": "solver_startup", "title": "Solver start-up",
         "caption": ("Crank-Nicolson on a sharp box with few large steps. Without a start-up the edges ring and go "
                     "negative; rannacher2 and giles4 damp the ringing."),
         "controls": [
             slider("n_steps", "Time steps", 4, 2, 64, 1, kind="int"),
             select("startup", "Start-up", "none", ix.STARTUPS),
             slider("d_um2_s", "Diffusivity D", 1.0, 0.1, 4.0, 0.1, "µm²/s"),
             slider("time_ms", "Time", 1.0, 0.2, 4.0, 0.1, "ms"),
         ]},
        {"id": "electrical", "fn": "electrical_readout", "title": "Electrical readout",
         "caption": ("Boron drive-in into an n-type background: junction depth and sheet resistance (ICF eq 7.4) "
                     "with the chosen mobility model."),
         "controls": [
             log("surface_cm3", "Surface concentration", 4e17, 16, 20, 0.1, "cm⁻³"),
             log("dt_cm2", "Diffusion length squared, Dt", 3.7e-9, -11, -7, 0.1, "cm²"),
             log("background_cm3", "Background doping", 1e15, 14, 17, 0.1, "cm⁻³"),
             select("model", "Mobility model", "caughey_thomas1967", ["caughey_thomas1967", "masetti1983"]),
         ]},
    ]},
    {"title": "Comparison with measurements and SUPREM-IV", "text": (
        "NIST SRM 2137 and Hofker 1975 are measurements; SUPREM-IV.GS 1993 is another code, so agreement with it is "
        "a consistency check only."), "panels": [
        {"id": "moments", "fn": "range_moments", "title": "Range moments against energy",
         "caption": ("Rp, ΔRp or skewness against energy: ICF Table 8.1, Gibbons 1975, the SUPREM-IV.GS 1993 default "
                     "table and, for boron, Hofker 1975 SIMS (amorphous Si, converted to crystalline density)."),
         "controls": [
             select("species", "Species", "boron", ix.SPECIES),
             select("quantity", "Quantity", "Rp", ix.RANGE_QUANTITIES),
         ]},
        {"id": "nist", "fn": "nist_profile", "title": "Boron 50 keV against NIST SRM 2137",
         "caption": ("Boron 50 keV, 10¹⁵ cm⁻² against the NIST SRM 2137 SIMS profile. Rp and ΔRp are measured over "
                     "20 to 320 nm for every profile; bars show model / NIST."),
         "controls": [
             select("model", "Model", "all", ix.NIST_MODELS),
         ]},
        {"id": "suprem", "fn": "anneal_vs_suprem", "title": "Anneal against SUPREM-IV.GS",
         "caption": ("Boron 30 keV, 10¹⁴ cm⁻² in 10¹⁵ cm⁻³ phosphorus at 1000 °C, started from the SUPREM-IV.GS "
                     "as-implanted profile: this package (intrinsic, TED or OED) against SUPREM-IV.GS point-defect "
                     "methods. Junctions at 10¹⁵ cm⁻³."),
         "controls": [
             select("case", "Anneal", ix.ANNEAL_CASES[0], ix.ANNEAL_CASES),
             select("mode", "This package", "both", ix.ANNEAL_MODES),
         ]},
    ]},
]


def config(wheel: str) -> dict:
    return {**PAGE, "wheel": wheel, "groups": GROUPS}


def main() -> None:
    wheels = sorted((SITE / "wheels").glob("*.whl"))
    if len(wheels) != 1:
        sys.exit(f"expected one wheel in site/wheels/, found {len(wheels)}; run: pip wheel . --no-deps -w site/wheels")
    out = SITE / "panels.json"
    text = json.dumps(config(f"wheels/{wheels[0].name}"), ensure_ascii=False, indent=1)
    out.write_text(text + "\n", encoding="utf-8")
    print(f"wrote {out.relative_to(ROOT)} ({sum(len(g['panels']) for g in GROUPS)} panels, wheel {wheels[0].name})")


if __name__ == "__main__":
    main()
