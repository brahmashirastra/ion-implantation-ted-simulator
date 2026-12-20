"""The live slider page (site/, scripts/make_site.py): every panel calls a real plot function with values the
function accepts, every control starts inside its own range, and the public pages never name private sources."""
from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

matplotlib = pytest.importorskip("matplotlib")
from matplotlib.figure import Figure  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("make_site", ROOT / "scripts" / "make_site.py")
make_site = importlib.util.module_from_spec(spec)
spec.loader.exec_module(make_site)
module = importlib.import_module(make_site.PAGE["module"])
PANELS = [p for g in make_site.GROUPS for p in g["panels"]]


def test_panel_ids_are_unique():
    ids = [p["id"] for p in PANELS]
    assert len(ids) == len(set(ids))


@pytest.mark.parametrize("panel", PANELS, ids=[p["id"] for p in PANELS])
def test_controls_start_inside_their_range(panel):
    for c in panel["controls"]:
        if c["kind"] == "select":
            assert c["value"] in c["options"], c["name"]
        else:
            assert c["min"] <= c["value"] <= c["max"], c["name"]


@pytest.mark.parametrize("panel", PANELS, ids=[p["id"] for p in PANELS])
def test_panel_draws_with_its_starting_values(panel):
    kwargs = {c["name"]: c["value"] for c in panel["controls"]}
    fig = getattr(module, panel["fn"])(**kwargs)
    assert isinstance(fig, Figure)


def test_site_files_and_front_page_name_no_private_repo():
    files = [*(ROOT / "site").glob("*.*"), ROOT / "scripts" / "make_site.py", ROOT / "README.md", ROOT / "CITATION.cff"]
    for f in files:
        if f.suffix in {".html", ".js", ".css", ".py", ".md", ".cff"}:
            assert "tcad-plan" not in f.read_text(encoding="utf-8"), f.name


RESERVED_IDS = {"kicker", "title", "lede", "links", "loader", "bar", "loader-text", "toc", "main", "foot"}
KINDS = {"slider", "log", "int", "select"}


def test_panel_ids_do_not_collide_with_page_elements_and_functions_exist():
    for p in PANELS:
        assert p["id"] not in RESERVED_IDS
        assert p["fn"] in module.FUNCTIONS


@pytest.mark.parametrize("panel", PANELS, ids=[p["id"] for p in PANELS])
def test_controls_are_well_formed(panel):
    names = [c["name"] for c in panel["controls"]]
    assert len(names) == len(set(names))
    for c in panel["controls"]:
        assert c["kind"] in KINDS
        if c["kind"] == "select":
            assert c["options"] and c["value"] in c["options"]
        else:
            assert c["min"] < c["max"] and c["step"] > 0 and c["min"] <= c["value"] <= c["max"]
        if "options_by" in c:             # a list for every value of the master, valid for the default
            master = next(m for m in panel["controls"] if m["name"] == c["options_by"]["control"])
            assert set(c["options_by"]["map"]) == set(master["options"])
            listed = c["options_by"]["map"][master["value"]]
            assert c["value"] in listed and c["options"] == listed
        if "show_when" in c:
            master = next(m for m in panel["controls"] if m["name"] == c["show_when"]["control"])
            assert set(c["show_when"]["in"]) <= set(master["options"])


def test_panels_json_is_valid():
    import json
    cfg = make_site.config("wheels/package-0.0.1-py3-none-any.whl")
    back = json.loads(json.dumps(cfg, ensure_ascii=False))
    assert back["wheel"].endswith(".whl") and back["groups"] and back["download"] and back["packages"]
    assert all(set(f) >= {"label", "text"} for f in back["footer"])


def test_page_text_is_terse_technical_prose():
    import re
    cfg = make_site.config("x.whl")
    text = [cfg["lede"], cfg["kicker"], cfg["title"]] + [f["text"] for f in cfg["footer"]]
    for g in cfg["groups"]:
        text += [g["title"], g["text"]] + [p["title"] + " " + p["caption"] for p in g["panels"]]
    joined = " ".join(text)
    assert not re.search(r"\b(you|your|yours)\b", joined, re.I)
    for phrase in ("in your browser", "nothing to install", "right here"):
        assert phrase not in joined.lower()
    assert cfg["groups"][-1]["title"].startswith("Comparison with measurements and SUPREM-IV")
