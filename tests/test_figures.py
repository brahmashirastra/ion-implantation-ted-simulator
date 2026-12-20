"""Gate V5 (specs/I9_export.md; Vol I ch05 tab:build-gates): every figure script regenerates from a clean checkout.

`scripts/make_figures.py` runs in a subprocess into a temporary folder; its text report (what each figure plots:
caption and source, axis labels, scales and fixed limits, extents and sums of every curve, label strings) must
equal the committed `tests/data/figures_report_expected.txt` exactly, with or without LaTeX, and every committed
PDF and PNG must be regenerated. Pixels are not compared: they depend on the platform's font rasterizer (D-26).
Each source line names the computing module (Vol I ch03 docs item 8) and the figures use
paperstyle.py (D-28, D-30). `scripts/make_demos.py` renders a few frames of each GIF demo. Needs matplotlib (the
dev extra installs it).
"""
import re
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
EXPECTED = ROOT / "tests" / "data" / "figures_report_expected.txt"
FIGURES = ROOT / "docs" / "figures"
N_FIGURES = 19
DEMOS = ("demo_ted_inversion.gif", "demo_masked_anneal_2d.gif", "demo_solver_startup.gif")


def test_all_figures_regenerate(tmp_path):
    pytest.importorskip("matplotlib", reason="figure regeneration needs matplotlib (dev extra; runs in CI)")
    out = tmp_path / "figs"
    run = subprocess.run([sys.executable, str(ROOT / "scripts" / "make_figures.py"), "--outdir", str(out)],
                         check=True, capture_output=True, text=True, timeout=900)
    assert run.stdout == EXPECTED.read_text(encoding="utf-8")
    committed = sorted(str(p.relative_to(FIGURES)) for p in FIGURES.rglob("fig*.p[dn][fg]"))
    assert len(committed) == 2 * N_FIGURES
    assert committed == sorted(str(p.relative_to(out)) for p in out.rglob("fig*.p[dn][fg]"))
    for name in committed:
        assert (out / name).stat().st_size > 0, name


def test_every_figure_has_a_caption_and_a_source_naming_its_module():
    text = EXPECTED.read_text(encoding="utf-8")
    blocks = [b for b in text.split("== ")[1:]]
    assert len(blocks) == N_FIGURES
    numbers = [int(re.match(r"fig(\d\d)_", b).group(1)) for b in blocks]
    assert numbers == list(range(1, N_FIGURES + 1))          # numbered in README order (D-28)
    for b in blocks:
        lines = b.splitlines()
        assert lines[1].startswith("caption: ") and len(lines[1]) > 20, lines[0]
        assert lines[2].startswith("source: ") and re.search(r"\b\w+\.py\b", lines[2]), lines[0]
        assert not any(ln.startswith("text: ") for ln in lines), lines[0]      # nothing drawn outside the axes
        assert all("title=''" in ln for ln in lines if ln.startswith("axes ")), lines[0]   # no titles (D-30)


def test_readme_shows_every_figure_and_demo():
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    shown = set(re.findall(r'src="(docs/figures/[^"]+)"', readme))          # <img src> embeds (D-50)
    shown |= set(re.findall(r"\]\((docs/figures/[^)]+)\)", readme))        # markdown images and links
    for p in sorted(FIGURES.glob("fig*.png")):
        assert f"docs/figures/{p.name}" in shown, p.name
        assert f"[PDF](docs/figures/pdf/{p.stem}.pdf)" in readme, p.stem
    for ref in shown:                                                   # every referenced file exists
        assert (ROOT / ref).is_file(), ref
    for name in DEMOS:
        assert f"docs/figures/{name}" in shown, name


def test_demos_committed_and_small():
    for name in DEMOS:
        size = (FIGURES / name).stat().st_size
        assert 0 < size < 1_000_000, (name, size)


def test_demo_script_renders_a_few_frames(tmp_path):
    pytest.importorskip("matplotlib", reason="demos need matplotlib (dev extra; runs in CI)")
    pytest.importorskip("PIL", reason="GIF writing needs Pillow (a matplotlib dependency)")
    subprocess.run([sys.executable, str(ROOT / "scripts" / "make_demos.py"), "--outdir", str(tmp_path),
                    "--frames", "3"], check=True, capture_output=True, text=True, timeout=900)
    for name in DEMOS:
        assert (tmp_path / name).stat().st_size > 0, name
