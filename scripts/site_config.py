"""Texts, tabs and controls of this package's live page; scripts/make_site.py writes them to site/panels.json.

A tab names one function of ``implant_diffusion.views`` and its controls. ``layout`` is ``bench`` (conditions, plots,
values) or ``record`` (tables of data sets whose rows set the argument named by ``select``). Control kinds: ``select``
(options are [value, label]), ``check`` and ``number``; a number may have ``scale: log``, ``slider: False`` or
``integer: True``. ``when`` ({control, in}) shows a control only for some values of another; ``sets`` ({value:
{name: value}}) changes other controls with it; ``only`` ({control, map}) limits a select to the options that exist
for the value of another control; ``group`` starts a section.
"""
from __future__ import annotations

from importlib.metadata import version

from implant_diffusion import views
from implant_diffusion.interactive import LATERAL_SOURCES, SPECIES, STARTUPS

HOME = "https://brahmashirastra.github.io/"
REPO = "https://github.com/brahmashirastra/ion-implantation-ted-simulator"


def number(name, label, value, lo, hi, step, unit="", **more):
    return {"kind": "number", "name": name, "label": label, "value": value, "min": lo, "max": hi, "step": step, "unit": unit, **more}


def select(name, label, value, options, **more):
    return {"kind": "select", "name": name, "label": label, "value": value,
            "options": [list(o) if isinstance(o, tuple) else [o, str(o)] for o in options], **more}


def check(name, label, value=True, **more):
    return {"kind": "check", "name": name, "label": label, "value": value, **more}


PAGE = {
    "name": "Ion implantation and diffusion", "package": "implant_diffusion", "version": version("implant-diffusion-sim"),
    "author": "ion-implantation-ted-simulator contributors", "repo": REPO, "download": "20 MB",
    "packages": ["numpy", "scipy", "pyyaml"],
    "links": [{"label": "Thermal oxidation of silicon", "href": HOME + "deal-grove-thermal-oxidation/"},
              {"label": "Drift-diffusion device simulator", "href": HOME + "drift-diffusion-tcad/"}],
}

DOPANT = [(s, s.capitalize()) for s in SPECIES]
MOBILITY = [("caughey_thomas1967", "Caughey and Thomas 1967"), ("masetti1983", "Masetti et al. 1983")]
LATERAL = {"gibbons1975": "Gibbons et al. 1975", "furukawa1972": "Furukawa et al. 1972", "hobler1987": "Hobler et al. 1987"}


def dose(value):
    return number("dose_cm2", "Dose", value, 1e12, 1e16, 1, "cm⁻²", scale="log")


TABS = [
    {"id": "anneal", "label": "Implant and anneal", "view": "implant_and_anneal", "layout": "bench", "controls": [
        select("species", "Species", "boron", DOPANT, group="Implant"),
        number("energy_kev", "Energy", 40, 10, 200, 1, "keV"), dose(1e15),
        number("temp_c", "Temperature", 1000, 700, 1200, 5, "°C", group="Anneal"),
        number("time_s", "Time", 600, 1, 36000, 1, "s", scale="log"),
        number("background_cm3", "Background doping", 1e15, 1e14, 1e18, 1, "cm⁻³", scale="log"),
        select("mobility_set", "Mobility", "caughey_thomas1967", MOBILITY, group="Model"),
        check("ted", "Include transient enhancement")]},
    {"id": "range", "label": "Range and shape", "view": "as_implanted", "layout": "bench", "controls": [
        select("species", "Species", "boron", DOPANT, group="Implant"),
        number("energy_kev", "Energy", 50, 10, 200, 1, "keV"), dose(1e15),
        select("model", "Profile model", "gaussian", list(views.MODELS.items()), group="Model")]},
    {"id": "pearson", "label": "Pearson", "view": "moments_to_shape", "layout": "bench", "controls": [
        number("rp_nm", "Range *R*_{p}", 100, 10, 1000, 5, "nm", group="Moments"),
        number("drp_nm", "Straggle Δ*R*_{p}", 40, 2, 300, 1, "nm"),
        number("gamma", "Skewness", 0.5, -2, 2, 0.05), number("beta", "Kurtosis", 3.5, 1, 12, 0.05), dose(1e15)]},
    {"id": "mask", "label": "Mask edge", "view": "mask_edge", "layout": "bench", "controls": [
        select("species", "Species", "phosphorus", DOPANT, group="Implant"),
        number("energy_kev", "Energy", 50, 10, 200, 1, "keV"), dose(1e15),
        number("opening_nm", "Mask opening", 0, 0, 1000, 10, "nm"),
        select("lateral_source", "Lateral straggle", "gibbons1975", [(s, LATERAL[s]) for s in LATERAL_SOURCES], group="Model"),
        number("z_over_rp", "Depth, *z*/*R*_{p}", 1.0, 0.2, 2.0, 0.1, when={"control": "lateral_source", "in": ["hobler1987"]})]},
    {"id": "diffusivity", "label": "Diffusivity", "view": "diffusivity", "layout": "bench", "controls": [
        select("species", "Species", "boron", DOPANT, group="Conditions"),
        number("temp_c", "Temperature", 1000, 800, 1200, 5, "°C")]},
    {"id": "ted", "label": "Two anneals", "view": "two_anneals", "layout": "bench", "reset": {"label": "Reset to ICF figure 8.35"}, "controls": [
        select("species", "Species", "boron", DOPANT, group="Implant"),
        number("energy_kev", "Energy", 10, 10, 200, 1, "keV"), dose(5e13),
        number("temp_c", "Temperature", 800, 700, 1200, 5, "°C", group="First anneal"),
        number("time_s", "Time", 120, 1, 36000, 1, "s", scale="log"),
        number("compare_temp_c", "Temperature", 1000, 700, 1200, 5, "°C", group="Second anneal"),
        number("compare_time_s", "Time", 10, 1, 36000, 1, "s", scale="log")]},
    {"id": "drivein", "label": "Drive-in", "view": "drive_in", "layout": "bench", "reset": {"label": "Reset to the ICF well example"}, "controls": [
        number("surface_cm3", "Surface concentration", 4e17, 1e16, 1e20, 1, "cm⁻³", scale="log", group="Boron drive-in"),
        number("dt_cm2", "*Dt*", 3.7e-9, 1e-12, 1e-7, 1, "cm²", scale="log"),
        number("background_cm3", "Background doping", 1e15, 1e14, 1e18, 1, "cm⁻³", scale="log"),
        select("mobility_set", "Mobility", "caughey_thomas1967", MOBILITY, group="Model")]},
    {"id": "solver", "label": "Solver", "view": "solver", "layout": "bench", "controls": [
        number("n_steps", "Time steps", 4, 2, 128, 1, integer=True, group="Time stepping"),
        select("startup", "Start-up", "none", [(s, s) for s in STARTUPS]),
        number("d_um2_s", "Diffusivity", 1.0, 0.1, 10, 0.1, "µm²/s", group="Problem"),
        number("time_ms", "Time", 1.0, 0.1, 10, 0.1, "ms")]},
    {"id": "validation", "label": "Validation", "view": "validation", "layout": "record", "select": "dataset",
     "start": {"dataset": "hofker-Rp"}, "controls": [
         select("range_model", "Range model", "icf", [("icf", "ICF 2023, Table 8.1 (Gaussian)"), ("gibbons", "Gibbons et al. 1975 (Pearson IV)")])]},
]
