"""
scripts/make_figures.py

Writes the repository's figure set into docs/figures/ and, with --report, the text report that CI diffs
(gate V5, D-26). Every curve is computed by the package `implant_diffusion` through its public functions and
named parameter sets; the few printed numbers drawn as points come from `scripts/data/` files that carry their
source and status. A combination the package refuses is not plotted.

One figure per file, numbered in README order (D-28), with the settings in `implant_diffusion.paperstyle`. Text
uses LaTeX when it is installed and matplotlib's mathtext otherwise. Each figure is written as a 300 dpi PNG and a
PDF (in pdf/). Its caption and source are kept with it (`_finish`) and go into the report; the README carries the
full caption.

The report lists per figure: its file name, a short caption and the source; per axes: labels, scales and the
limits set explicitly; per curve: point count, x and y extent and the sum of y, all to six significant digits
(values under 1e-100 as 0). Label strings are written in a plain form that does not depend on whether LaTeX
typeset them, so the report is the same with and without LaTeX. PNG pixels are not compared (font rasterizers
differ between platforms).

Run from a checkout:  python scripts/make_figures.py [--outdir DIR] [--report FILE] > report.txt
The report goes to stdout (and to FILE if given); progress lines go to stderr. Set PAPERSTYLE_USETEX=0 to
draw without LaTeX. Needs matplotlib (pip install -e ".[plot]").
"""

from __future__ import annotations

import argparse
import csv
import logging
import math
import os
import re
import sys
import warnings

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.ticker import NullFormatter

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_SRC = os.path.join(_ROOT, "src")
if os.path.isdir(_SRC) and _SRC not in sys.path:   # run from a checkout without an install
    sys.path.insert(0, _SRC)
# The Rannacher prototype problem (Vol I ch03 Fig F8) is defined once, in the test helpers.
sys.path.insert(0, os.path.join(_ROOT, "tests"))

from fvm_reference import D_UM2_PER_S_IN_CM2_S, F8_T, f8_box, f8_faces_um, semi_discrete_exact

from implant_diffusion import paperstyle as ps
from implant_diffusion import reference
from implant_diffusion.damage import (
    NSN_AS_100KEV_GIBBONS,
    NSN_B_100KEV_GIBBONS,
    NSN_P_100KEV_GIBBONS,
    amorphization_dose_cm2,
    stopping_time_s,
)
from implant_diffusion.diffusivity import DIFFUSIVITY_SETS, NI_1000C, intrinsic_diffusivity
from implant_diffusion.electrical import CT_VALID_MAX_CM3, mobility, mobility_model, sheet_resistance_ohm_sq
from implant_diffusion.electrical import junction_depth_um as junction_depth_on_grid
from implant_diffusion.extrinsic import concentration_dependent_d, diffuse_variable
from implant_diffusion.lateral import (
    hobler_sigma_x_um,
    lateral_factor,
    lateral_parameter,
    masked_implant_2d,
    resolve_sigma_x,
)
from implant_diffusion.masking import m_multiple, mask_thickness_um, transmitted_dose_cm2
from implant_diffusion.moments import measure_moments
from implant_diffusion.predep import erfc_predep_profile, gaussian_drivein_profile, junction_depth_um, predep_dt_cm2
from implant_diffusion.profiles import (
    Edgeworth,
    bell_shape_floor,
    beta_type_iv_floor,
    build_profile,
    classify_pearson_type,
    gaussian_profile,
)
from implant_diffusion.range_tables import (
    ASHWORTH_ANCHORS,
    LOW_ENERGY_KEV,
    TABLE_8_1_NM,
    TRIM_RUNS,
    build_implant_profile,
    build_implant_profile_edgeworth,
    build_implant_profile_joined,
    gibbons_beta,
    gibbons_moments,
    range_statistics,
)
from implant_diffusion.segregation import (
    SEGREGATION_M,
    WET_1000C_RATE_UM_MIN,
    diffuse_with_moving_interface,
    diffuse_with_segregation,
)
from implant_diffusion.solver import diffuse
from implant_diffusion.solvers import Grid, diffuse_fvm
from implant_diffusion.ted import TED_SETS, supersaturation, tau_enhanced_s
from implant_diffusion.ted_anneal import anneal_with_ted

# ---------------------------------------------------------------- figure settings (paperstyle.py)
ps.apply()
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
PALETTE, DASHES = ps.PALETTE, ps.DASHES
BLUE, MAGENTA, GREEN, VIOLET, SKY, GREY = PALETTE
POINT = dict(ps.DATA_MARKER, marker="o")          # printed or measured points: open circles
TWO = (ps.DOUBLE, 2.6)                             # two panels side by side
FOUR = (ps.DOUBLE, 4.6)                            # 2 x 2 panels
SHADE = "#e8e8e8"                                  # masked or out-of-scope regions (stays neutral grey)

# Axis labels: words, a symbol, the unit in parentheses.
DEPTH_NM = r"Depth $x$ (nm)"
DEPTH_UM = r"Depth $x$ ($\mu$m)"
CONC = r"Concentration $C$ (cm$^{-3}$)"
TEMP_C = r"Temperature $T$ ($^\circ$C)"
DEG = r"$^\circ$"
SN = ps.setname
TX = ps.text

OUT = os.path.join(_ROOT, "docs", "figures")
DATA = os.path.join(_ROOT, "scripts", "data")
REPORT = []   # text lines filled by _save, one block per figure


# ---------------------------------------------------------------- helpers
def _g(v):
    """Six significant digits: the report's resolution. Magnitudes under 1e-100 print as 0."""
    v = float(v)
    return "0" if abs(v) < 1e-100 else f"{v:.6g}"


def _clean(text):
    return " ".join(str(text).split())


_PLAIN = [(r"$\_$", "_"), (r"\textbackslash{}", "\\"), (r"\_", "_"), (r"\%", "%"), (r"\&", "&"), (r"\#", "#"),
          (r"$^\circ$", "°"), (r"$\mu$", "µ")]


def _plain(text):
    """A label as plain text, the same whether LaTeX (\\texttt, escapes) or mathtext typeset it."""
    s = re.sub(r"\\texttt\{([^{}]*)\}", r"\1", str(text))
    s = re.sub(r"\$\\mathtt\{(.*?)\}\$", r"\1", s)
    for old, new in _PLAIN:
        s = s.replace(old, new)
    return _clean(s)


def _figure_report(fig, name):
    """Text summary of what a figure plots, independent of fonts, pixels and the LaTeX switch."""
    caption, source = getattr(fig, "paper", ("", ""))
    out = [f"== {name}", f"caption: {_clean(caption)}", f"source: {_clean(source)}"]
    for t in fig.texts:
        if t.get_text().strip():
            out.append(f"text: {_plain(t.get_text())}")
    for i, ax in enumerate(fig.axes):
        out.append(f"axes {i}: title={_plain(ax.get_title())!r} xlabel={_plain(ax.get_xlabel())!r} "
                   f"ylabel={_plain(ax.get_ylabel())!r} xscale={ax.get_xscale()} yscale={ax.get_yscale()}")
        if not ax.get_autoscalex_on():
            out.append("  xlim: " + " ".join(_g(v) for v in ax.get_xlim()))
        if not ax.get_autoscaley_on():
            out.append("  ylim: " + " ".join(_g(v) for v in ax.get_ylim()))
        for ln in ax.get_lines():
            x = np.asarray(ln.get_xdata(), dtype=float)
            y = np.asarray(ln.get_ydata(), dtype=float)
            ok = np.isfinite(x) & np.isfinite(y)
            label = ln.get_label()
            tag = "" if label.startswith("_") else f" {_plain(label)!r}"
            if not ok.any():
                out.append(f"  line{tag} n={x.size} (no finite points)")
                continue
            yy = y[ok]
            floor = 1e-9 * float(np.abs(yy).max())   # tails below 1e-9 of the curve's peak report as 0 (D-28)
            lo, hi = (float(v) if abs(v) >= floor else 0.0 for v in (yy.min(), yy.max()))
            out.append(f"  line{tag} n={x.size} x[{_g(x[ok].min())}, {_g(x[ok].max())}] "
                       f"y[{_g(lo)}, {_g(hi)}] sum_y={_g(yy.sum())}")
        kinds = {}
        for c in ax.collections:
            kinds[type(c).__name__] = kinds.get(type(c).__name__, 0) + 1
            if type(c).__name__ == "QuadMesh":
                arr = np.asarray(c.get_array(), dtype=float)
                out.append(f"  quadmesh n={arr.size} sum={_g(arr.sum())}")
        if kinds:
            out.append("  collections: " + ", ".join(f"{k} x{v}" for k, v in sorted(kinds.items())))
        for t in ax.texts:
            if t.get_text().strip():
                out.append(f"  label: {_plain(t.get_text())}")
    return out


def _finish(fig, caption, source):
    """Lay the panels out and keep the caption and the source with the figure (README and report, not drawn)."""
    fig.tight_layout(pad=0.4, w_pad=1.2, h_pad=0.8)
    fig.paper = (caption, source)


def _save(fig, name):
    """Write <stem>.png to OUT and <stem>.pdf to OUT/pdf/, add the figure's text summary to REPORT, close it."""
    REPORT.extend(_figure_report(fig, name))
    for msg in _overlaps(fig):
        print(f"overlap {name}: {msg}", file=sys.stderr)
    ps.save(fig, os.path.splitext(name)[0], OUT)
    plt.close(fig)


def _tag(ax, x, y, s, color, **kw):
    """Curve name written in the curve's colour beside the curve (direct label instead of a legend entry)."""
    kw.setdefault("fontsize", 7.5)
    kw.setdefault("ha", "left")
    kw.setdefault("va", "center")
    return ax.text(x, y, s, color=color, **kw)


def _overlaps(fig):
    """Collisions between drawn texts, legends and curves, in display pixels (a drawing check, not a physics one).

    Reports a text or legend that sits on a curve vertex (curves are resampled every 2 px), on another text or
    legend, or outside its axes.
    """
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    out = []
    for ai, ax in enumerate(fig.axes):
        boxes = [(_plain(t.get_text())[:28], matplotlib.text.Text.get_window_extent(t, rend))   # an arrow is not text
                 for t in ax.texts
                 if t.get_text().strip() and t.get_visible()]
        if ax.get_legend() is not None:
            boxes.append(("legend", ax.get_legend().get_window_extent(rend)))
        pts = []
        for ln in ax.get_lines():
            x = np.asarray(ln.get_xdata(), dtype=float)
            y = np.asarray(ln.get_ydata(), dtype=float)
            ok = np.isfinite(x) & np.isfinite(y)
            if ax.get_xscale() == "log":
                ok &= x > 0
            if ax.get_yscale() == "log":
                ok &= y > 0
            if not ok.any():
                continue
            p = ax.transData.transform(np.column_stack([x[ok], y[ok]]))
            if ln.get_linestyle() not in ("None", "none", " ", "") and len(p) > 1:
                seg = np.hypot(*np.diff(p, axis=0).T)
                arc = np.concatenate([[0.0], np.cumsum(seg)])
                if arc[-1] > 0:
                    grid = np.arange(0.0, arc[-1], 2.0)
                    p = np.column_stack([np.interp(grid, arc, p[:, 0]), np.interp(grid, arc, p[:, 1])])
            pts.append((ln.get_label(), p))
        ab = ax.get_window_extent(rend)
        for k, (name, bb) in enumerate(boxes):
            if bb.x0 < ab.x0 - 1 or bb.x1 > ab.x1 + 1 or bb.y0 < ab.y0 - 1 or bb.y1 > ab.y1 + 1:
                out.append(f"axes {ai}: '{name}' leaves the axes")
            for name2, bb2 in boxes[k + 1:]:
                if bb.overlaps(bb2):
                    out.append(f"axes {ai}: '{name}' overlaps '{name2}'")
            for lab, p in pts:
                inside = ((p[:, 0] > bb.x0 - 1) & (p[:, 0] < bb.x1 + 1) & (p[:, 1] > bb.y0 - 1) & (p[:, 1] < bb.y1 + 1))
                if inside.any():
                    out.append(f"axes {ai}: '{name}' covers curve '{_plain(lab)}'")
    return out


def _label(ax, letter, note=None, x=0.03, y=0.95):
    """Panel letter in the upper-left corner, with an optional short note under it."""
    ps.panel_label(ax, letter, x=x, y=y)
    if note:
        ax.text(x, y - 0.1, note, transform=ax.transAxes, ha="left", va="top")


def _e(v, digits=2):
    """Label number: 3.1e+09 written as 3.1e9."""
    text = f"{float(v):.{digits}g}"
    if "e" not in text:
        return text
    mant, exp = text.split("e")
    return f"{mant}e{int(exp)}"


def _tex_e(v, digits=2):
    """Label number in math: 3.1e+09 written as 3.1 x 10^9 (for drawn labels; captions use _e)."""
    text = f"{float(v):.{digits}g}"
    if "e" not in text:
        return f"${text}$"
    mant, exp = text.split("e")
    return f"${mant}\\times 10^{{{int(exp)}}}$"


def _cross(x, c, level):
    """Last x where a falling profile is still at or above a level."""
    idx = np.where(c >= level)[0]
    return float(x[idx.max()]) if idx.size else float(x[0])


def _read_csv(name):
    with open(os.path.join(DATA, name), newline="", encoding="utf-8") as fh:
        return [row for row in csv.DictReader(line for line in fh if not line.startswith("#"))]


# ---------------------------------------------------------------- 1 implant profiles
SPECIES_SYMBOL = {"antimony": "Sb", "arsenic": "As", "phosphorus": "P", "boron": "B"}


def fig01_implant_profiles():
    dose, energy = 1e15, 100.0
    x = np.linspace(0.0, 1.0, 4001)
    fig, ax = plt.subplots(figsize=ps.figsize(ps.SINGLE, 0.78))
    moments = []
    for k, sp in enumerate(("antimony", "arsenic", "phosphorus", "boron")):
        rp, drp = range_statistics(sp, energy)
        moments.append(f"{SPECIES_SYMBOL[sp]} {rp * 1e3:.0f}/{drp * 1e3:.0f}")
        ax.plot(x * 1e3, gaussian_profile(x, dose, rp, drp), color=PALETTE[k], ls=DASHES[k],
                label=f"{SPECIES_SYMBOL[sp]}, $R_p = {rp * 1e3:.0f}$ nm")
        # Name each curve: As above its peak, the others beside the deep flank (at 3 % of the peak).
        peak = dose / (math.sqrt(2.0 * math.pi) * drp * 1e-4)
        if sp == "arsenic":
            _tag(ax, rp * 1e3, peak * 1.25, SPECIES_SYMBOL[sp], PALETTE[k], fontsize=8, ha="center", va="bottom")
        else:
            xl = rp + drp * math.sqrt(2.0 * math.log(1.0 / 0.03))
            _tag(ax, xl * 1e3 + 14, peak * 0.03, SPECIES_SYMBOL[sp], PALETTE[k], fontsize=8, va="bottom")
    ax.set_yscale("log")
    ax.set_xlim(0, 1000)
    ax.set_ylim(1e14, 1e21)
    ax.set_xlabel(DEPTH_NM)
    ax.set_ylabel(CONC)
    _finish(fig, "Gaussian profiles of Sb, As, P and B implanted at 100 keV, 1e15 cm^-2; Rp/dRp in nm: "
            + ", ".join(moments) + ".",
            "ICF Table 8.1 (range, straggle). Range set: icf_table_8_1, Gaussian eq 8.9. "
            "Computed by range_tables.py, profiles.py.")
    _save(fig, "fig01_implant_profiles.png")


TYPE_COLORS = {"outside": "#ffffff", "I": ps.tint(BLUE, 0.16), "VI": ps.tint(MAGENTA, 0.16),
               "IV": ps.tint(GREEN, 0.2), "VII": ps.tint(GREEN, 0.2)}
TYPE_INK = {"I": BLUE, "VI": MAGENTA, "IV": GREEN, "outside": GREY}


def fig02_pearson_plane():
    fig, (ax, bx) = plt.subplots(1, 2, figsize=TWO, gridspec_kw={"width_ratios": [1.15, 1.0]})
    # (a) The plane as classify_pearson_type labels it, on a grid.
    gam = np.linspace(-1.5, 1.5, 601)
    bet = np.linspace(1.0, 6.6, 561)
    order = ["outside", "I", "VI", "IV"]
    idx = np.zeros((bet.size, gam.size))
    for j, b in enumerate(bet):
        for i, g in enumerate(gam):
            t = classify_pearson_type(g, b)
            t = "IV" if t == "VII" else t
            idx[j, i] = order.index(t) if t in order else 0
    ax.pcolormesh(gam, bet, idx, cmap=ListedColormap([TYPE_COLORS[k] for k in order]), vmin=-0.5, vmax=3.5,
                  shading="nearest", rasterized=True)
    g_line = np.linspace(-1.5, 1.5, 601)
    ax.plot(g_line, [beta_type_iv_floor(g) for g in g_line], color=SKY, lw=ps.LW,
            label="Type V: $\\beta$ = type IV floor (Ashworth eq 16)")
    ax.plot(g_line, 3.0 + 1.5 * g_line ** 2, color=GREY, ls="--", lw=ps.LW_THIN, label="Type III line")
    ax.plot(g_line, [bell_shape_floor(g) for g in g_line], color=GREY, ls=":", lw=ps.LW_THIN,
            label="Bell-shape floor (Ashworth eq 10)")
    ax.plot([0.0, 0.0], [bell_shape_floor(0.0), 3.0], color=VIOLET, lw=ps.LW, solid_capstyle="butt",
            label="Type II: $\\gamma$ = 0, built above the floor")
    ax.plot([0.0, 0.0], [1.0, bell_shape_floor(0.0)], color=VIOLET, lw=ps.LW, ls=(0, (1, 1)),
            label="Type II below the floor: refused")
    ax.plot([0.0], [3.0], color="black", marker="o", ms=3.5, ls="none", label="Gaussian ($\\gamma$ 0, $\\beta$ 3)")
    # Anchor labels name species and tilt (energies are in the caption), set off the boundary curves.
    notes = {("arsenic", 100.0, 0): dict(xytext=(6, -4), ha="left", va="center"),
             ("arsenic", 100.0, 45): dict(xytext=(-3, 6), ha="right", va="bottom"),
             ("boron", 40.0, 0): dict(xytext=(-0.62, 2.75), textcoords="data", ha="left", va="center",
                                      arrowprops=dict(arrowstyle="-", lw=ps.LW_THIN, color=BLUE, shrinkA=1, shrinkB=2)),
             ("boron", 40.0, 45): dict(xytext=(5, 2), ha="left", va="bottom")}
    symbol = {"arsenic": "As", "boron": "B"}
    for key, a in sorted(ASHWORTH_ANCHORS.items()):
        sp, e, tilt = key
        ax.plot([a["gamma"]], [a["beta"]], color=BLUE, **POINT, label="_anchor")
        kw = dict(textcoords="offset points")
        kw.update(notes[key])
        ax.annotate(f"{symbol[sp]} {tilt}{DEG}", (a["gamma"], a["beta"]), fontsize=7.5, color=BLUE, **kw)
    ax.plot([], [], color=BLUE, **POINT, label="Ashworth anchors (printed moments)")
    for name, (g, b), size in (("I", (0.95, 4.05), 10), ("VI", (-1.40, 6.4), 7.5), ("IV", (0.0, 5.6), 10),
                               ("outside", (-1.0, 1.35), 8.5)):
        ax.text(g, b, name if name != "outside" else "no distribution", fontsize=size,
                color=TYPE_INK[name], ha="center", va="center")
    # Short labels on the boundary curves stand in for a legend.
    for txt, (g, b), color, ha in (("V", (1.33, 6.25), SKY, "left"), ("III", (-1.02, 4.1), GREY, "center"),
                                   ("floor", (1.17, 3.55), GREY, "left"), ("II", (0.08, 2.35), VIOLET, "left"),
                                   ("G", (0.0, 3.3), "black", "center")):
        ax.text(g, b, txt, fontsize=7.5, color=color, ha=ha, va="center")
    ax.set_xlim(-1.5, 1.5)
    ax.set_ylim(1.0, 6.6)
    ax.set_xlabel("Skewness $\\gamma$")
    ax.set_ylabel("Kurtosis $\\beta$")
    _label(ax, "a", x=0.92, y=0.1)

    # (b) The two types added in I4, built by build_profile (D-8 vectors) against the Gaussian.
    dose, rp, drp = 1e14, 0.80, 0.05
    x = np.linspace(0.55, 1.10, 4001)
    cg = gaussian_profile(x, dose, rp, drp)
    c2, i2 = build_profile(x, dose, rp, drp, 0.0, 2.5)
    c5, i5 = build_profile(x, dose, rp, drp, 0.5, beta_type_iv_floor(0.5))
    bx.plot(x * 1e3, cg, color=GREY, ls="--", label="Gaussian")
    bx.plot(x * 1e3, c2, color=VIOLET, ls=DASHES[2], label=SN(i2["model"]))
    bx.plot(x * 1e3, c5, color=SKY, label=SN(i5["model"]))
    bx.set_yscale("log")
    bx.set_ylim(1e15, 2e19)
    bx.set_xlabel(DEPTH_NM)
    bx.set_ylabel(CONC)
    bx.legend(loc="upper left", fontsize=6.5, handlelength=1.8)
    _label(bx, "b", x=0.9)
    _finish(fig, f"(a) Pearson type selected by skewness and kurtosis, with the Type II and Type V regions and the "
            f"four Ashworth anchors; (b) Types II and V built at Rp {rp * 1e3:.0f} nm against the Gaussian of the same "
            f"Rp and dRp: {i2['model']} with gamma 0, beta 2.5; {i5['model']} with gamma 0.5, beta on the Type V "
            "curve.",
            "Ashworth, Oven and Mundin 1990 (criteria, eqs 10, 13, 16; anchor moments from its figure "
            "captions). Type II and V moments: own-construction vectors (D-8). Computed by profiles.py, "
            "range_tables.py.")
    _save(fig, "fig02_pearson_plane.png")


def fig03_pearson_anchors():
    dose = 1e15
    fig, axes = plt.subplots(1, 2, figsize=TWO)
    parts = []
    tilt_style = {45: (BLUE, "-"), 0: (MAGENTA, "-")}
    for k, (ax, sp, e_kev, xmax) in enumerate(zip(axes, ("arsenic", "boron"), (100.0, 40.0), (0.20, 0.40))):
        x = np.linspace(0.0, xmax, 4001)
        for tilt in (45, 0):
            a = ASHWORTH_ANCHORS[(sp, e_kev, tilt)]
            color = tilt_style[tilt][0]
            cg = gaussian_profile(x, dose, a["Rp_um"], a["dRp_um"])
            cp, info = build_profile(x, dose, a["Rp_um"], a["dRp_um"], a["gamma"], a["beta"])
            ax.plot(x * 1e3, cp, color=color, label=f"{SN(info['model'])}, {tilt}{DEG}")
            ax.plot(x * 1e3, cg, color=color, ls="--", lw=ps.LW_THIN, label=f"Gaussian, {tilt}{DEG}")
            parts.append(f"{sp} {e_kev:.0f} keV, {tilt} deg tilt: gamma {a['gamma']:+.3f}, beta {a['beta']:.3f}")
        ax.set_yscale("log")
        ax.set_xlim(0, xmax * 1e3)
        ax.set_ylim(1e15, 3e21)
        ax.set_xlabel(DEPTH_NM)
        ax.set_ylabel(CONC)
        ax.legend(loc="upper right", fontsize=7, handlelength=2.0, ncol=2, columnspacing=1.0)
        _label(ax, "ab"[k], note=f"{SPECIES_SYMBOL[sp]}, {e_kev:.0f} keV", x=0.04, y=0.2)
    _finish(fig, "Each Ashworth anchor built through the Pearson type its moments select (solid), against the Gaussian "
            "of the same range and straggle (dashed), at tilts of 45 deg (blue) and 0 deg (magenta): (a) As at "
            "100 keV, (b) B at 40 keV; " + "; ".join(parts) + ".",
            "Ashworth, Oven and Mundin 1990 (four moments per anchor, figure captions). Dose 1e15 cm^-2. "
            "Computed by profiles.py, range_tables.py.")
    _save(fig, "fig03_pearson_anchors.png")


def fig04_three_moment_paths():
    dose = 1e15
    fig, (ax, bx) = plt.subplots(1, 2, figsize=TWO)
    x = np.linspace(0.0, 0.45, 4001)
    rp, drp, g, _ = gibbons_moments("boron", 40.0)
    cj, _ = build_implant_profile_joined(x, "boron", 40.0, dose)
    ce, _ = build_implant_profile_edgeworth(x, "boron", 40.0, dose)
    ax.plot(x * 1e3, cj, color=BLUE, label="joined half-Gaussian")
    ax.plot(x * 1e3, ce, color=MAGENTA, ls="--", label="Edgeworth")
    ax.plot(x * 1e3, gaussian_profile(x, dose, rp, drp), color=GREY, ls=":", label="Gaussian (two moments)")
    ax.set_yscale("log")
    ax.set_xlim(0, 450)
    ax.set_ylim(1e16, 5e20)
    ax.set_xlabel(DEPTH_NM)
    ax.set_ylabel(CONC)
    ax.legend(loc="best", fontsize=7)
    _label(ax, "a")

    xd = np.linspace(0.0, 0.75, 4001)
    for k, e_kev in enumerate((90.0, 100.0)):
        c, info = build_implant_profile_edgeworth(xd, "boron", e_kev, dose)
        bx.plot(xd * 1e3, c, color=(BLUE, GREEN)[k], ls=DASHES[k],
                label=f"{e_kev:.0f} keV, $\\gamma = {info['gamma']:+.2f}$")
    refused = []
    for e_kev in (200.0,):
        g_r = gibbons_moments("boron", e_kev)[2]
        try:
            build_implant_profile_edgeworth(xd, "boron", e_kev, dose)
        except ValueError:
            refused.append(f"{e_kev:.0f} keV (gamma {g_r:+.2f}) refused, |gamma| > {Edgeworth.VALID_GAMMA:.2f}")
    bx.set_yscale("log")
    bx.set_xlim(0, 750)
    bx.set_ylim(1e16, 3e20)
    bx.set_xlabel(DEPTH_NM)
    bx.set_ylabel(CONC)
    bx.legend(loc="upper right", fontsize=6.5)
    _label(bx, "b")
    _finish(fig, f"Boron from three Gibbons moments. (a) 40 keV, gamma {g:+.3f}: both constructions apply. "
            "(b) Past the joined limit only the Edgeworth form remains"
            + (f"; not drawn: {'; '.join(refused)}." if refused else "."),
            "Gibbons, Johnson and Mylroie, Projected Range Statistics (moments; section 4.3 constructions, "
            "eqs 4.7-4.11). Computed by profiles.py, range_tables.py.")
    _save(fig, "fig04_three_moment_paths.png")


def fig05_trim_measurements():
    fig, (ax, ax2, bx) = plt.subplots(1, 3, figsize=(ps.DOUBLE, 2.4), gridspec_kw={"width_ratios": [1, 1, 1.2]})
    colors = {"boron": BLUE, "phosphorus": MAGENTA, "arsenic": GREEN}
    markers = {"boron": "o", "phosphorus": "s", "arsenic": "^"}
    for panel, (idx, key, what) in zip((ax, ax2), ((0, "Rp_um", "range"), (1, "dRp_um", "straggle"))):
        for sp, color in colors.items():
            band = sorted(e for (s, e) in TRIM_RUNS if s == sp and e <= LOW_ENERGY_KEV)
            t = TABLE_8_1_NM[sp]
            es = np.array(sorted(t)[:4], dtype=float)
            fit = np.polyfit(np.log(es), np.log([t[int(e)][idx] for e in es]), 1)
            ratio = [np.exp(np.polyval(fit, np.log(e))) * 1e-3 / TRIM_RUNS[(sp, e)][key] for e in band]
            panel.plot(band, ratio, "-", color=color, marker=markers[sp], markersize=3, markerfacecolor="white",
                       markeredgewidth=0.7, label=f"{SPECIES_SYMBOL[sp]} {what}")
        panel.axhline(1.0, color="black", lw=ps.LW_THIN)
        panel.set_xscale("log")
        panel.set_xlim(0.4, 12)
        panel.set_ylim(0.25, 2.4)
        panel.set_yticks([0.3, 0.5, 0.7, 1.0, 1.5, 2.0])
        panel.set_yticklabels(["0.3", "0.5", "0.7", "1.0", "1.5", "2.0"])
        panel.yaxis.set_minor_formatter(NullFormatter())
        panel.set_xlabel("Energy $E$ (keV)")
        panel.set_ylabel(f"Extrapolated / TRIM {what}")
        panel.legend(loc="upper right", fontsize=7)
    _label(ax, "a", x=0.03, y=0.12)
    _label(ax2, "b", x=0.03, y=0.12)

    gg = np.linspace(-1.0, 1.0, 400)
    bx.plot(gg, [gibbons_beta(g) for g in gg], color=BLUE, label="Gibbons, eq 11")
    bx.plot(gg, [beta_type_iv_floor(g) for g in gg], color=GREY, ls="--", label="Type IV floor")
    meas = {k: v for k, v in TRIM_RUNS.items() if "beta" in v}
    for k, v in sorted(meas.items()):
        bx.plot([v["gamma"]], [v["beta"]], color=MAGENTA, **POINT, label="_m")
        right = v["gamma"] > 0
        bx.annotate(TX(f"{SPECIES_SYMBOL[k[0]]} {k[1]:g} keV\n{gibbons_beta(v['gamma']) / v['beta'] - 1.0:+.1%}"),
                    (v["gamma"], v["beta"]), xytext=(6, -2) if right else (-6, -2), textcoords="offset points",
                    fontsize=7, ha="left" if right else "right", va="center", color=MAGENTA)
    bx.plot([], [], color=MAGENTA, **POINT, label="TRIM runs")
    bx.set_xlim(-1.0, 1.3)
    bx.set_ylim(2.4, 4.6)
    bx.set_xlabel("Skewness $\\gamma$")
    bx.set_ylabel("Kurtosis $\\beta$")
    bx.legend(loc="upper center", fontsize=6.5, handlelength=1.6)
    _label(bx, "c", x=0.03, y=0.12)
    _finish(fig, "Local TRIM runs. (a) Table 8.1 range run below its 10 keV floor, as a ratio to TRIM; (b) the same for "
            "the straggle; (c) the one estimated moment, the kurtosis, against measurement; the percentages are how "
            "far eq 11 reads above each measured value.",
            "local SRIM-2008 TRIM runs (conditions in range_tables.py); ICF Table 8.1 (log-log fit to its "
            "four lowest entries); Gibbons eq via Ryssel eq 11. Computed by range_tables.py, profiles.py.")
    _save(fig, "fig05_trim_measurements.png")


# ---------------------------------------------------------------- 2 masking and the second dimension
def fig06_masking():
    fig, (ax, bx) = plt.subplots(1, 2, figsize=TWO)
    q, cb = 2e15, 1e16
    rp50, drp50 = range_statistics("arsenic", 50.0)
    rp80, drp80 = range_statistics("arsenic", 80.0)
    m = m_multiple(q, drp50, cb)
    xm = mask_thickness_um(q, rp50, drp50, cb)
    qp80 = transmitted_dose_cm2(q, xm, rp80, drp80)
    qp50 = transmitted_dose_cm2(q, xm, rp50, drp50)
    x = np.linspace(0.0, 0.25, 2501)
    ax.axvspan(0, xm * 1e3, color=SHADE, lw=0, zorder=0)
    ax.plot(x * 1e3, gaussian_profile(x, q, rp50, drp50), color=BLUE, label="As, 50 keV")
    ax.plot(x * 1e3, gaussian_profile(x, q, rp80, drp80), color=MAGENTA, ls="--", label="As, 80 keV")
    ax.axvline(xm * 1e3, color="black", lw=ps.LW_THIN, ls="-.", label=f"mask edge, $x_m = {xm * 1e3:.0f}$ nm")
    ax.axhline(cb, color=GREY, lw=ps.LW_THIN, ls=":", label="channel doping")
    ax.set_yscale("log")
    ax.set_xlim(0, 250)
    ax.set_ylim(1e14, 1e23)
    ax.set_xlabel("Depth below the mask surface $x$ (nm)")
    ax.set_ylabel(CONC)
    ax.legend(loc="upper right", fontsize=7)
    _label(ax, "a", y=0.96)

    sp, energy = "phosphorus", 50.0
    rp, drp = range_statistics(sp, energy)
    y = np.linspace(0.0, 0.20, 401)
    xl = np.linspace(-0.12, 0.08, 401)
    lat = lateral_parameter("gibbons1975", sp, energy)
    c2d, info = masked_implant_2d(xl, gaussian_profile(y, 1e15, rp, drp), source="gibbons1975", **lat)
    rel = c2d / c2d.max()
    bx.axvspan(xl[0] * 1e3, 0.0, color=SHADE, lw=0, zorder=0)
    levels = [1e-3, 1e-2, 1e-1, 0.5, 0.9]
    cmap = ps.ramp_cmap()
    colors = [cmap(v) for v in np.linspace(0.3, 1.0, len(levels))]
    bx.contourf(xl * 1e3, y * 1e3, rel, levels=levels + [1.0], colors=[ps.tint(c, 0.28) for c in
                [matplotlib.colors.to_hex(cc) for cc in colors] + [matplotlib.colors.to_hex(colors[-1])]],
                zorder=0.5)
    cs = bx.contour(xl * 1e3, y * 1e3, rel, levels=levels, colors=colors, linewidths=ps.LW)
    # One label per level, on the contour point just below the projected-range line, inside the frame.
    spots = []
    for segs in cs.allsegs:
        v = np.vstack(segs)
        v = v[(v[:, 0] > -100.0) & (v[:, 0] < 60.0)]
        spots.append(tuple(v[np.argmin(np.abs(v[:, 1] - rp * 1e3 - 16.0))]))
    bx.clabel(cs, fmt={lv: f"{lv:g}" for lv in levels}, fontsize=7, manual=spots)
    bx.axhline(rp * 1e3, color="black", lw=ps.LW_THIN, ls=":")
    bx.invert_yaxis()
    bx.set_xlabel("Lateral position $x$ (nm)")
    bx.set_ylabel("Depth $y$ (nm)")
    bx.text(-110, 190, "mask", fontsize=8)
    _label(bx, "b", x=0.03, y=0.97)
    _finish(fig, f"Masking an implant. (a) As through a gate mask sized by eq 8.16 (x_m = R_p + {m:.2f} dR_p = "
            f"{xm * 1e3:.0f} nm, 2e15 cm^-2 on a 1e16 cm^-3 channel); dose past the mask from eq 8.19: "
            f"{_e(qp50)} cm^-2 at 50 keV, {_e(qp80)} cm^-2 at 80 keV. (b) P {energy:.0f} keV at an opaque edge "
            f"(x < 0 masked), contours of C/C_peak, sigma_x {info['sigma_x_um'] * 1e3:.1f} nm.",
            "ICF eqs 8.15-8.21 and Table 8.1; lateral straggle gibbons1975 (dR_perp / sqrt 2, D-5), "
            "Furukawa 1972 erfc model. Computed by masking.py, lateral.py, range_tables.py.")
    _save(fig, "fig06_masking.png")


def fig07_lateral_sources():
    sp, energy = "phosphorus", 50.0
    fig, (ax, bx) = plt.subplots(1, 2, figsize=TWO)
    x = np.linspace(-0.12, 0.0, 601)
    sets = [("gibbons1975", lateral_parameter("gibbons1975", sp, energy), BLUE, "-", ""),
            ("furukawa1972", lateral_parameter("furukawa1972", sp, energy), MAGENTA, "--", ""),
            ("hobler1987", lateral_parameter("hobler1987", sp, energy, z_over_rp=1.0), GREEN, "-.",
             ", $z/R_p = 1$")]
    status = []
    for source, kw, color, ls, extra in sets:
        f, info = lateral_factor(x, source=source, **kw)
        ax.plot(x * 1e3, f, color=color, ls=ls,
                label=f"{SN(source)}{extra}")
        status.append(f"{source} {info['sigma_x_um'] * 1e3:.1f} nm ({info['status']})")
    ax.set_yscale("log")
    ax.set_xlim(-120, 0)
    ax.set_ylim(1e-3, 0.6)
    ax.set_xlabel("Lateral position under the mask $x$ (nm)")
    ax.set_ylabel("Lateral factor $C/C_\\mathrm{1D}$")
    ax.legend(loc="upper left", fontsize=6.5, bbox_to_anchor=(0.0, 0.88))
    _label(ax, "a")

    z = np.linspace(0.1, 3.0, 291)
    hob = []
    for zz in z:
        try:
            hob.append(hobler_sigma_x_um(sp, energy, zz) * 1e3)
        except ValueError:          # refused (sigma <= 0 or outside the fit): not plotted
            hob.append(np.nan)
    bx.plot(z, hob, color=GREEN, ls="-.", label=f"{SN('hobler1987')}, $\\sigma_x(z)$")
    for source, color, ls in (("gibbons1975", BLUE, "-"), ("furukawa1972", MAGENTA, "--")):
        s, _ = resolve_sigma_x(source=source, **lateral_parameter(source, sp, energy))
        bx.plot([z[0], z[-1]], [s * 1e3, s * 1e3], color=color, ls=ls, label=SN(source))
    bx.set_xlim(0, 3.0)
    bx.set_ylim(0, 30)
    bx.set_xlabel("Normalized depth $z/R_p$")
    bx.set_ylabel("Lateral straggle $\\sigma_x$ (nm)")
    bx.legend(loc="lower center", fontsize=7)
    _label(bx, "b")
    _finish(fig, "Lateral straggle sources for phosphorus at 50 keV. (a) Lateral cut at any depth, single edge "
            "(eq 1): " + "; ".join(status) + ". (b) The lateral sigma each source supplies; only hobler1987 "
            "(second-hand, cross-check) depends on depth.",
            "gibbons1975 sheets (dR_perp, default, D-5); furukawa1972 Table I(a) (linear interpolation); "
            "hobler1987 eq 10 (coefficients second-hand, C-41). Computed by lateral.py.")
    _save(fig, "fig07_lateral_sources.png")


# ---------------------------------------------------------------- 3 damage
def fig08_damage():
    fig, (ax, bx) = plt.subplots(1, 2, figsize=TWO)
    nsn = {"boron": NSN_B_100KEV_GIBBONS, "phosphorus": NSN_P_100KEV_GIBBONS,
           "arsenic": NSN_AS_100KEV_GIBBONS}
    order = ["boron", "phosphorus", "arsenic"]
    used = 5e13
    thr = [amorphization_dose_cm2(nsn[sp]) for sp in order]
    ax.bar(range(3), thr, color=[BLUE, MAGENTA, GREEN], width=0.55, edgecolor="black", linewidth=0.5,
           label="amorphization dose, eq 8.34")
    ax.axhline(used, color="black", ls="--", lw=ps.LW_THIN, label="section 8.9 example dose")
    for k, t in enumerate(thr):
        inside = t < used          # a bar below the example-dose line carries its value inside, clear of the line
        ax.annotate(_tex_e(t), (k, t), xytext=(0, -3 if inside else 2), textcoords="offset points", ha="center",
                    va="top" if inside else "bottom", fontsize=7, color="white" if inside else "black")
    ax.set_yscale("log")
    ax.set_ylim(8e12, 2e16)
    ax.set_xticks(range(3))
    ax.set_xticklabels(order)
    ax.tick_params(axis="x", which="both", top=False, bottom=False)
    ax.set_ylabel("Dose $Q$ (cm$^{-2}$)")
    ax.legend(loc="upper right", fontsize=7)
    _label(ax, "a")

    # (b) A timeline of the stages: stopping, cascade recombination, anneal (rows), time on a log axis.
    mk = {"boron": "o", "phosphorus": "s", "arsenic": "^"}
    sub = {"boron": 2.25, "phosphorus": 2.0, "arsenic": 1.75}      # one sub-row per species inside the stopping row
    times = []
    for sp, color in zip(order, (BLUE, MAGENTA, GREEN)):
        for e_kev in (10.0, 100.0, 200.0):
            rp_um, _ = range_statistics(sp, e_kev)
            t = stopping_time_s(sp, e_kev, rp_um * 1e3)
            times.append(t)
            bx.plot([t], [sub[sp]], color=color, marker=mk[sp], markersize=4, ls="none",
                    label=sp if e_kev == 10.0 else "_s")
    bx.plot([1.0, 1e3], [0.0, 0.0], color=VIOLET, lw=ps.LW_THIN, marker="|", markersize=7, label="_anneal")
    bx.barh(0.0, 1e3 - 1.0, left=1.0, height=0.45, color=ps.tint(VIOLET, 0.3), lw=0, zorder=0)
    bx.plot([1e-11], [1.0], color=SKY, marker="|", markersize=10, markeredgewidth=ps.LW, ls="none", label="_cascade")
    _tag(bx, 6e-13, 2.0, f"{min(times) * 1e12:.2g} to {max(times) * 1e12:.2g} ps", "black", fontsize=7)
    _tag(bx, 4e-11, 1.0, "about $10^{-11}$ s", SKY, fontsize=7)
    _tag(bx, 30.0, 0.4, "1 to $10^3$ s", "black", fontsize=7, ha="center", va="bottom")
    bx.set_xscale("log")
    bx.set_xlim(1e-14, 1e4)
    bx.set_ylim(-0.7, 2.7)
    bx.set_yticks([0.0, 1.0, 2.0])
    bx.set_yticklabels(["anneal", "cascade\nrecombination", "ion\nstopping"], fontsize=7)
    bx.tick_params(axis="y", which="both", left=False, right=False)
    bx.set_xlabel("Time $t$ (s)")
    bx.legend(loc="lower left", fontsize=7, handlelength=1.0)
    _label(bx, "b", x=0.03, y=0.97)
    _finish(fig, "Implant damage. (a) Amorphization threshold at 100 keV against the 5e13 cm^-2 of the section 8.9 "
            "example; (b) timeline of the stages: stopping time, eq 8.33, at 10, 100 and 200 keV, then cascade recombination "
            "and the anneal.",
            "ICF eqs 8.33-8.34, section 8.8 timescales; nuclear stopping from the Gibbons sheets at 100 keV "
            "(boron 31.45 keV/um); ranges ICF Table 8.1. Computed by damage.py.")
    _save(fig, "fig08_damage.png")


# ---------------------------------------------------------------- 4 diffusion
SET_STYLE = {"icf": (BLUE, "-"), "fair1981": (MAGENTA, "--"), "fahey1989_suprem": (GREEN, "-."),
             "haddara2000": (VIOLET, ":")}
DOPANT_COLOR = {"boron": BLUE, "phosphorus": MAGENTA, "arsenic": GREEN, "antimony": VIOLET}
SET_DASH = {"fair1981": "--", "fahey1989_suprem": "-.", "haddara2000": ":"}


def fig09_diffusivity_sets():
    fig, (ax, bx) = plt.subplots(1, 2, figsize=TWO)
    t = np.linspace(800.0, 1200.0, 161)
    dopants = ("boron", "phosphorus", "arsenic", "antimony")

    def curve(sp, name):
        s = DIFFUSIVITY_SETS[name]
        lo, hi = s.temp_range_c.get(sp, (t[0], t[-1]))
        tt = t[(t >= lo) & (t <= hi)]
        return tt, np.array([intrinsic_diffusivity(sp, tc, set=name) for tc in tt]), (lo, hi)

    # (a) The default set for all four dopants.
    for sp in dopants:
        tt, d, _ = curve(sp, "icf")
        ax.plot(tt, d, color=DOPANT_COLOR[sp], label=sp)
    ax.set_yscale("log")
    ax.set_xlim(800, 1200)
    ax.set_ylim(1e-19, 1e-11)
    ax.set_xlabel(TEMP_C)
    ax.set_ylabel("Diffusivity $D$ (cm$^2$/s)")
    ax.legend(loc="lower right", fontsize=7)
    _label(ax, "a", note=TX("set icf"))
    # (b) Every other set as a ratio to icf, per dopant: a ratio of 1 means the sets agree.
    for sp in dopants:
        _, d0, _ = curve(sp, "icf")
        for name in DIFFUSIVITY_SETS:
            if name == "icf" or sp not in DIFFUSIVITY_SETS[name].components:
                continue
            tt, d, (lo, hi) = curve(sp, name)
            t0 = curve(sp, "icf")[0]
            ratio = d / np.array([d0[np.argmin(np.abs(t0 - tc))] for tc in tt])
            bx.plot(tt, ratio, color=DOPANT_COLOR[sp], ls=SET_DASH[name], label=f"{sp}, {SN(name)}"
                    + (f" ({lo:.0f}-{hi:.0f} {DEG}C only)" if sp in DIFFUSIVITY_SETS[name].temp_range_c else ""))
    bx.axhline(1.0, color="black", lw=ps.LW_THIN)
    bx.set_yscale("log")
    bx.set_xlim(800, 1200)
    bx.set_ylim(0.45, 4.0)
    bx.set_yticks([0.5, 1.0, 2.0, 4.0])
    bx.set_yticklabels(["0.5", "1", "2", "4"])
    bx.yaxis.set_minor_formatter(NullFormatter())
    bx.set_xlabel(TEMP_C)
    bx.set_ylabel(f"$D$ of the set / $D$ of {SN('icf')}")
    bx.text(0.97, 0.30, "P and Sb: all sets agree", transform=bx.transAxes, ha="right", va="top", fontsize=7)
    handles = [plt.Line2D([], [], color="black", ls=ls, label=SN(name)) for name, ls in SET_DASH.items()]
    bx.legend(handles=handles, loc="upper right", fontsize=7, title="line style", title_fontsize=7)
    _label(bx, "b", y=0.12)
    _finish(fig, "Intrinsic diffusivity from the four named sets, never mixed (sets differ by dopant). (a) The default "
            "set icf for boron, phosphorus, arsenic and antimony; (b) each other set divided by icf, per dopant "
            "(colours of panel a): fair1981 and fahey1989_suprem for B, As, Sb and P, haddara2000 for boron over its "
            "own range only. Phosphorus and antimony sit at 1 (the sets agree to 0.3 %).",
            "icf = ICF Table 7.3 (default); fair1981 = Fair 1981 Tables 7.2-7.3; fahey1989_suprem = Fahey "
            "et al. 1989 Table IV; haddara2000 = Haddara et al. 2000 eq 4 (boron). Eq 7.45, constants mode exact. "
            "Computed by diffusivity.py.")
    _save(fig, "fig09_diffusivity_sets.png")


def fig10_predep_drivein():
    cs_ss, d950, t_pre = 2.5e20, 4.2e-15, 5.5
    cs_irvin, cb, dt_di = 4e17, 1e15, 3.7e-9
    q = cs_irvin * math.sqrt(math.pi * dt_di)
    xj = junction_depth_um(dt_di, cs_irvin, cb)
    dt_pre = predep_dt_cm2(q, cs_ss)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=TWO)
    xa = np.linspace(0.0, 0.02, 801)
    ax.plot(xa * 1e3, erfc_predep_profile(xa, cs_ss, d950 * t_pre), color=BLUE,
            label="erfc predeposition, $C_s = 2.5\\times 10^{20}$ cm$^{-3}$")
    ax.set_yscale("log")
    ax.set_xlim(0, 10)
    ax.set_ylim(1e16, 5e20)
    ax.set_xlabel(DEPTH_NM)
    ax.set_ylabel(CONC)
    ax.legend(loc="best", fontsize=6.5)
    _label(ax, "a", y=0.12)
    xb = np.linspace(0.0, 4.0, 2001)
    bx.plot(xb, gaussian_drivein_profile(xb, q, dt_di), color=BLUE, label="Gaussian drive-in")
    bx.axhline(cb, color=GREY, ls=":", lw=ps.LW_THIN, label="substrate doping")
    bx.plot([xj], [cb], color="black", marker="o", markersize=3.5, ls="none",
            label=f"junction, $x_j = {xj:.2f}$ $\\mu$m")
    bx.set_yscale("log")
    bx.set_xlim(0, 4.0)
    bx.set_ylim(1e14, 1e18)
    bx.set_xlabel(DEPTH_UM)
    bx.set_ylabel(CONC)
    bx.legend(loc="upper right", fontsize=6.5)
    _label(bx, "b", y=0.12)
    _finish(fig, f"Predeposition and drive-in of a CMOS well. (a) Predeposition, 950 C for 5.5 s (eq 7.26), "
            f"Dt {_e(d950 * t_pre)} cm^2; the well dose of {_e(q, 3)} cm^-2 needs Dt {_e(dt_pre)} cm^2. "
            "(b) Drive-in, 6.8 h at 1100 C (eq 7.27), Dt 3.7e-9 cm^2, into a "
            f"1e15 cm^-3 substrate.",
            "ICF well-design worked example, eqs 7.26-7.27. Computed by predep.py.")
    _save(fig, "fig10_predep_drivein.png")


def fig11_extrinsic():
    fig, (ax, bx) = plt.subplots(1, 2, figsize=TWO)
    xf = np.linspace(0.0, 0.5, 501)
    box = np.where(xf <= 0.1, 2e20, 0.0)
    ax.plot(xf * 1e3, box, color=GREY, ls=":", lw=ps.LW_THIN, label="initial box")
    for (name, field, scale), color, ls in zip((("with the field", True, 1.0), ("no field", False, 1.0),
                                                ("no field, $2\\times D$", False, 2.0)), (BLUE, MAGENTA, GREEN),
                                               ("-", "--", "-.")):
        dfun = concentration_dependent_d("phosphorus", 1000.0, NI_1000C, field=field, scale=scale)
        c, _ = diffuse_variable(xf, box, dfun, 900.0)
        ax.plot(xf * 1e3, c, color=color, ls=ls, label=name)
    ax.axhline(NI_1000C, color=GREY, ls="--", lw=ps.LW_THIN, label=f"$n_i$ at 1000 {DEG}C")
    ax.set_yscale("log")
    ax.set_xlim(0, 450)
    ax.set_ylim(1e17, 5e20)
    ax.set_xlabel(DEPTH_NM)
    ax.set_ylabel(CONC)
    ax.legend(loc="upper right", fontsize=7)
    _label(ax, "a", y=0.12)
    cs, ds, tc = 1e20, 2.5e-13, 900.0
    xg = np.linspace(0.0, 0.9, 451)
    for k, color, label in zip((0, 1, 2), (GREEN, MAGENTA, BLUE),
                               ("$D$ constant", "$D \\propto n/n_i$", "$D \\propto (n/n_i)^2$")):
        dfun = (lambda kk: lambda c: ds * (np.maximum(np.asarray(c, float), NI_1000C) / cs) ** kk)(k)
        c, _ = diffuse_variable(xg, np.zeros_like(xg), dfun, tc, surface_c_cm3=cs)
        bx.plot(xg * 1e3, c, color=color, ls=DASHES[k], label=label)
    bx.set_yscale("log")
    bx.set_xlim(0, 600)
    bx.set_ylim(1e17, 1e21)
    bx.set_xlabel(DEPTH_NM)
    bx.set_ylabel(CONC)
    bx.legend(loc="upper right", fontsize=7)
    _label(bx, "b", y=0.12)
    _finish(fig, f"Extrinsic diffusion at 1000 C. (a) Phosphorus box, 15 min (eqs 7.40-7.42), n_i(1000 C) "
            f"{_e(NI_1000C, 3)} cm^-3; (b) constant surface source, profile shape against D(C).",
            "ICF eqs 7.40-7.44, figures 7.18-7.19 conditions; diffusivity set icf; D scale and time in (b) "
            "are stated stand-ins. Computed by extrinsic.py.")
    _save(fig, "fig11_extrinsic.png")


STARTUP_STYLE = {"none": (MAGENTA, "-"), "rannacher2": (VIOLET, "--"), "giles4": (BLUE, "-.")}


def fig12_solver_startup():
    d = 1.0 * D_UM2_PER_S_IN_CM2_S
    grid = Grid.from_faces(f8_faces_um())
    c0 = f8_box(grid.centres_um)
    exact4 = semi_discrete_exact(grid.faces_um, c0, d, F8_T)
    fig, (ax, bx, cx) = plt.subplots(1, 3, figsize=(ps.DOUBLE, 2.4))
    xc = grid.centres_um
    ax.plot(xc, exact4, color=GREY, lw=ps.LW, label="exact")
    for startup, (color, ls) in STARTUP_STYLE.items():
        c, _ = diffuse_fvm(grid, c0, d, F8_T, 4, startup=startup)
        ax.plot(xc, c, color=color, ls=ls, marker=".", markersize=2.5, label=SN(startup))
    ax.set_xlim(-0.08, 0.08)
    ax.set_xticks([-0.08, -0.04, 0.0, 0.04, 0.08])
    ax.set_xlabel("Position $x$ (arb. units)")
    ax.set_ylabel("Normalized concentration $C/C_0$")
    _label(ax, "a")

    dt = F8_T / 4.0
    ks = np.arange(2, 41)
    for startup, (color, ls) in STARTUP_STYLE.items():
        mins = [min(0.0, diffuse_fvm(grid, c0, d, k * dt, int(k), startup=startup)[0].min()) for k in ks]
        bx.plot(ks, mins, color=color, ls=ls, label=SN(startup))
    bx.axhline(0.0, color="black", lw=ps.LW_THIN)
    bx.set_xlabel("Steps taken $k$ ($\\Delta t = T/4$)")
    bx.set_ylabel("Minimum $C/C_0$")
    _label(bx, "b", y=0.12)

    ns = np.array([4, 8, 16, 32, 64, 128, 256, 512, 1024])
    for startup, (color, ls) in STARTUP_STYLE.items():
        err = [np.abs(diffuse_fvm(grid, c0, d, F8_T, int(n), startup=startup)[0] - exact4).max() for n in ns]
        cx.plot(ns, err, color=color, ls=ls, marker="o", markersize=2.5, markerfacecolor="white",
                markeredgewidth=0.6, label=SN(startup))
    ref = 2e-3 * (ns / 16.0) ** -2.0
    cx.plot(ns, ref, color="black", lw=ps.LW_THIN, ls=":", label="slope -2")
    cx.text(110.0, 1.2e-4, "slope $-2$", fontsize=7)
    cx.set_xscale("log")
    cx.set_yscale("log")
    cx.set_xlabel("Steps over $T$, $n$")
    cx.set_ylabel("Max-norm error")
    cx.legend(handles=ax.get_lines(), loc="upper right", fontsize=7)   # one legend for all three panels
    _label(cx, "c", y=0.12)
    _finish(fig, "Finite-volume solver start-up on a sharp box: plain Crank-Nicolson (none) rings, the backward-Euler "
            "start-ups damp it. (a) After 4 steps, against the exact semi-discrete solution; (b) negative values (0 if none); (c) time error against n.",
            "Vol I ch03 Fig F8 prototype (graded grid, 78 cells, D = 1, T = 0.001; tests/fvm_reference.py). "
            "Start-ups: rannacher1984 (2), giles2006 (4, default, C-32). Computed by solvers/fvm.py.")
    _save(fig, "fig12_solver_startup.png")


# ---------------------------------------------------------------- 5 transient enhanced diffusion
def fig13_ted_closed_forms():
    t = np.linspace(650.0, 1050.0, 161)
    rp_um, _ = range_statistics("phosphorus", 100.0)
    rp_cm = rp_um * 1e-4
    fig, (ax, bx) = plt.subplots(1, 2, figsize=TWO)
    ax.plot(t, [supersaturation(tc) for tc in t], color=BLUE, label=f"{SN('icf')}, eq 8.43")
    stolk = _read_csv("stolk1997_supersaturation.csv")
    for row in stolk:
        tc, lo, hi = float(row["temp_c"]), float(row["s_low"]), float(row["s_high"])
        if row["kind"] == "model":
            ax.plot([tc], [lo], color=MAGENTA, **dict(POINT, markersize=4.5), label="_stolk")
        else:
            ax.plot([tc, tc], [lo, hi], color=MAGENTA, lw=ps.LW, marker="_", markersize=6, markeredgewidth=ps.LW,
                    label="_stolk_band")
    ax.plot([], [], color=MAGENTA, **dict(POINT, markersize=4.5), label="Stolk et al. 1997, model (printed)")
    ax.plot([], [], color=MAGENTA, lw=ps.LW, marker="_", markersize=6, markeredgewidth=ps.LW,
            label="Stolk et al. 1997, experimental range")
    ax.set_yscale("log")
    ax.set_xlim(650, 1050)
    ax.set_xlabel(TEMP_C)
    ax.set_ylabel("Supersaturation $C_I/C_I^*$")
    ax.set_ylim(10, 1e6)                 # room above the curve for the key
    ax.legend(loc="upper right", fontsize=7)
    refused = "stolk1997_E311" in TED_SETS and TED_SETS["stolk1997_E311"].s_prefactor is None
    _label(ax, "a", y=0.12)
    bx.plot(t, [tau_enhanced_s(tc, rp_cm, 5e13) for tc in t], color=BLUE, label=f"{SN('icf')}, eq 8.47")
    taus = []
    for tc in (800.0, 1000.0):
        tv = tau_enhanced_s(tc, rp_cm, 5e13)
        taus.append(f"{tv:.3g} s at {tc:.0f} C")
        bx.plot([tc], [tv], color=BLUE, marker="o", markersize=3.5, ls="none", label="_pt")
        bx.annotate(f"{tv:.3g} s", (tc, tv), xytext=(-4, -4), textcoords="offset points", fontsize=7, ha="right",
                    va="top")
    bx.set_yscale("log")
    bx.set_xlim(650, 1050)
    bx.set_xlabel(TEMP_C)
    bx.set_ylabel("Transient duration $\\tau$ (s)")
    bx.legend(loc="upper right", fontsize=7)
    _label(bx, "b", y=0.12)
    _finish(fig, "TED closed forms of ICF section 8.9. (a) Steady-state supersaturation, 1.22e-2 exp(1.19 eV/kT), "
            "with the model values printed by Stolk et al. and their experimental range at 1000 C"
            + (" (set stolk1997_E311 refused, not drawn)" if refused else "")
            + "; (b) transient duration, 3.08e-15 exp(3.57 eV/kT) s, P 100 keV at 5e13 cm^-2: "
            + ", ".join(taus) + ".",
            "TED set icf (default, C-29), ICF eqs 8.43 and 8.47. Points: stolk1997 p.6047 and its experiments, "
            "as recorded in scripts/data/stolk1997_supersaturation.csv. Computed by ted.py.")
    _save(fig, "fig13_ted_closed_forms.png")


def fig14_ted_inversion():
    x = np.linspace(0.0, 0.4, 801)
    c0, _ = build_implant_profile(x, "boron", 10.0, 5e13)
    rp_cm = range_statistics("boron", 10.0)[0] * 1e-4
    c_hot, ih = anneal_with_ted(x, c0, "boron", 1000.0, 10.0, rp_cm, 5e13)
    c_cold, ic = anneal_with_ted(x, c0, "boron", 800.0, 120.0, rp_cm, 5e13)
    dt_hot = ih["dt_enhanced_cm2"] + ih["dt_normal_cm2"]
    dt_cold = ic["dt_enhanced_cm2"] + ic["dt_normal_cm2"]
    fig, ax = plt.subplots(figsize=ps.figsize(ps.SINGLE, 0.75))
    ax.plot(x * 1e3, c0, color=GREY, ls=":", label="as implanted")
    ax.plot(x * 1e3, c_hot, color=MAGENTA, ls="--", label=f"1000 {DEG}C, 10 s")
    ax.plot(x * 1e3, c_cold, color=BLUE, label=f"800 {DEG}C, 120 s")
    for c, color in ((c_hot, MAGENTA), (c_cold, BLUE)):
        ax.plot([_cross(x, c, 1e17) * 1e3], [1e17], color=color, marker="o", markersize=3.5, ls="none",
                label="_x17")
    ax.axhline(1e17, color=GREY, lw=ps.LW_THIN, ls="--")
    ax.set_yscale("log")
    ax.set_xlim(0, 400)
    ax.set_ylim(1e16, 1e19)
    ax.set_xlabel(DEPTH_NM)
    ax.set_ylabel(CONC)
    ax.legend(loc="upper right", fontsize=7, handlelength=1.8)
    _finish(fig, f"TED temperature inversion: boron 10 keV, 5e13 cm^-2; the colder anneal moves boron further. "
            f"Total Dt {_e(dt_hot, 3)} cm^2 at 1000 C for 10 s, {_e(dt_cold, 3)} cm^2 at 800 C for 120 s.",
            "ICF figure 8.35 claims, figure 8.47 box model; implant is the repository's stated stand-in. "
            "Sets: diffusivity icf, TED icf. Computed by ted_anneal.py.")
    _save(fig, "fig14_ted_inversion.png")


# ---------------------------------------------------------------- 6 segregation
def fig15_segregation():
    fig, (ax, bx) = plt.subplots(1, 2, figsize=TWO)
    xf = np.linspace(0.0, 0.30, 601)
    flat = np.full_like(xf, 1e18)
    ax.plot(xf * 1e3, flat / 1e18, color=GREY, ls=":", label="initial, uniform")
    for (sp, color), ls in zip((("phosphorus", BLUE), ("boron", MAGENTA)), ("-", "--")):
        cc, _ = diffuse_with_moving_interface(xf, flat, intrinsic_diffusivity(sp, 1000.0), 1800.0, sp, 1e-6,
                                              growth_rate_um_min=WET_1000C_RATE_UM_MIN, t_ox0_um=0.2)
        ax.plot(xf * 1e3, cc / 1e18, color=color, ls=ls, label=f"{sp}, $m = {SEGREGATION_M[sp]:g}$")
    ax.set_xlim(0, 300)
    ax.set_ylim(0, 2.1)
    ax.set_xlabel("Depth below the interface $x$ (nm)")
    ax.set_ylabel("Normalized concentration $C/C_\\mathrm{bulk}$")
    ax.legend(loc="upper right", fontsize=7)
    _label(ax, "a")
    xs = np.linspace(0.0, 1.0, 501)
    c0 = gaussian_profile(xs, 1e15, 0.10, 0.05)
    d_b = intrinsic_diffusivity("boron", 1000.0)
    hs = np.geomspace(1e-12, 1e-6, 13)
    lost = [100.0 * diffuse_with_segregation(xs, c0, d_b, 1800.0, "boron", h, t_ox_um=0.2)[1]["fraction_lost"]
            for h in hs]
    bx.plot(hs, lost, color=MAGENTA, marker="o", markersize=3, markerfacecolor="white", markeredgewidth=0.7,
            label="boron, static interface")
    bx.set_xscale("log")
    bx.set_xlim(1e-12, 1e-6)
    bx.set_ylim(0, max(lost) * 1.25)
    bx.set_xlabel("Mass transport velocity $h$ (cm/s)")
    bx.set_ylabel(TX("Dose lost to the oxide (%)"))
    bx.legend(loc="upper left", fontsize=7, bbox_to_anchor=(0.08, 1.0))
    _label(bx, "b")
    _finish(fig, "Dopant segregation at a Si/SiO2 interface. (a) 30 min wet oxidation at 1000 C from a uniform "
            "1e18 cm^-3, advancing interface: pile-up and depletion; (b) sweep over the one unsourced parameter, h.",
            "ICF eqs 7.47-7.50, figure 7.21 shape; h is a caller parameter (no source prints it); "
            "diffusivity set icf. Computed by segregation.py.")
    _save(fig, "fig15_segregation.png")


# ---------------------------------------------------------------- 7 electrical readout
def fig16_electrical_readout():
    fig, (ax, bx) = plt.subplots(1, 2, figsize=TWO)
    n = np.geomspace(1e14, CT_VALID_MAX_CM3, 400)
    for who, color in (("phosphorus", BLUE), ("boron", MAGENTA)):
        r = mobility(who, n, model="caughey_thomas1967")
        ax.plot(n, r.mu_cm2Vs, color=color,
                label=f"{SN('caughey_thomas1967')}, {'electrons' if r.carrier == 'n' else 'holes'}")
    for who, color in (("phosphorus", BLUE), ("arsenic", GREEN), ("boron", MAGENTA)):
        r = mobility(who, n, model="masetti1983")
        ax.plot(n, r.mu_cm2Vs, color=color, ls="--", label=f"{SN('masetti1983')}, {r.row} row")
        if who == "phosphorus":
            mu_e = float(r.mu_cm2Vs[0])
        if who == "boron":
            mu_h = float(r.mu_cm2Vs[0])
    # Carriers are named at the curves; the legend only keys line style and dopant colour.
    _tag(ax, 1.4e14, mu_e * 1.06, "electrons (P, As)", "black", fontsize=7.5, va="bottom")
    _tag(ax, 1.4e14, mu_h * 1.1, "holes (B)", "black", fontsize=7.5, va="bottom")
    keys = [plt.Line2D([], [], color=c, label=w) for w, c in (("P", BLUE), ("As", GREEN), ("B", MAGENTA))]
    keys += [plt.Line2D([], [], color="black", ls=ls, label=SN(nm)) for nm, ls in
             (("caughey_thomas1967", "-"), ("masetti1983", "--"))]
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(1e14, 1e20)
    ax.set_ylim(30, 2000)
    ax.set_xlabel("Doping $N$ (cm$^{-3}$)")
    ax.set_ylabel("Mobility $\\mu$ (cm$^2$ V$^{-1}$ s$^{-1}$)")
    ax.legend(handles=keys, loc="lower left", fontsize=7, handlelength=1.8, labelspacing=0.25)
    _label(ax, "a", x=0.90)

    cs, cb, dt = 4e17, 1e15, 3.7e-9
    q_well = cs * math.sqrt(math.pi * dt)
    xg = np.linspace(0.0, 6.0, 120001)
    c_well = gaussian_drivein_profile(xg, q_well, dt)
    xj = junction_depth_on_grid(xg, c_well, cb)
    rs = {m: sheet_resistance_ohm_sq(xg, c_well, cb, mobility_model("boron", m))
          for m in ("caughey_thomas1967", "masetti1983")}
    bx.fill_between(xg, cb, c_well, where=(c_well > cb), color=ps.tint(BLUE, 0.2), lw=0, zorder=0)
    bx.plot(xg, c_well, color=BLUE, label=f"boron well, $x_j = {xj:.2f}$ $\\mu$m")
    bx.axhline(cb, color=GREY, ls=":", lw=ps.LW_THIN, label="background doping")
    for m, ls in (("caughey_thomas1967", "-"), ("masetti1983", "--")):
        bx.plot([], [], color="black", ls=ls, label=f"$R_s = {rs[m]:.0f}$ $\\Omega$/sq, {SN(m)}")
    bx.set_yscale("log")
    bx.set_xlim(0, 6)
    bx.set_ylim(1e14, 1e18)
    bx.set_xlabel(DEPTH_UM)
    bx.set_ylabel(CONC)
    bx.legend(loc="upper right", fontsize=6.5)
    _label(bx, "b", y=0.12)
    _finish(fig, "Electrical readout with the caughey_thomas1967 (default) and masetti1983 mobility models. "
            "(a) Low-field mobility against doping; (b) sheet resistance of the well-design boron well, eq 7.4, "
            "in a 1e15 cm^-3 background; ICF prints 900 ohm/sq.",
            "Caughey and Thomas 1967 eq 1, Table I (clamped at 1e20); Masetti et al. 1983 eqs 1, 4, Table I; "
            "ICF eqs 7.1-7.4, well-design example. Computed by electrical.py, predep.py.")
    _save(fig, "fig16_electrical_readout.png")


# ---------------------------------------------------------------- 8 comparison with measurements and SUPREM-IV.GS
SUPREM = dict(color="black", ls=(0, (3.0, 1.6)), lw=ps.LW_THIN)    # SUPREM-IV.GS 1993, every comparison figure
SUPREM_ALT = dict(color="black", ls=":", lw=ps.LW_THIN + 0.1)        # its second method in the same panel


def _moments_cut(x, c, lo=0.020, hi=0.320):
    """Rp, dRp over the NIST table's depth span (validation/nist_srm2137/nist_compare.py)."""
    x, c = np.asarray(x), np.asarray(c)
    k = (x >= lo) & (x <= hi)
    m = measure_moments(x[k], c[k])
    return m["Rp_um"], m["dRp_um"]


def _xj(x, c, bg=1e15):
    """Junction against a 1e15 background, interpolated in log C (validation/suprem4gs, Dec 18 TED/OED comparison)."""
    x, c = np.asarray(x), np.asarray(c)
    i = np.where(c < bg)[0]
    i = i[i > np.argmax(c)]
    k = i[0]
    return float(np.interp(np.log(bg), [np.log(c[k]), np.log(c[k - 1])], [x[k], x[k - 1]]))


def fig17_moments_vs_energy():
    hof = reference.hofker1975_moments()
    sup = reference.suprem4gs_moments("boron")
    e_line = np.geomspace(10.0, 200.0, 60)
    icf = np.array([range_statistics("boron", e) for e in e_line])
    gib = np.array([gibbons_moments("boron", e) for e in e_line])
    e_s = np.array(sorted(sup))
    e_h = np.array(sorted(hof))
    fig, axes = plt.subplots(1, 3, figsize=(ps.DOUBLE, 2.5))
    rows = [("Rp_um", 0, r"Projected range $R_p$ (nm)", 1e3), ("dRp_um", 1, r"Straggle $\Delta R_p$ (nm)", 1e3),
            ("skewness", 2, r"Skewness $\gamma$", 1.0)]
    nums = []
    for ax, (key, col, ylabel, f) in zip(axes, rows):
        if key != "skewness":
            ax.plot(e_line, icf[:, col] * f, color=BLUE, label="ICF Table 8.1")
        else:
            ax.axhline(0.0, color=BLUE, lw=ps.LW, label="ICF Table 8.1 (Gaussian)")
        ax.plot(e_line, gib[:, col] * f, color=MAGENTA, ls="--", label="Gibbons 1975")
        ax.plot(e_s, [sup[e][key] * f for e in e_s], label=reference.SUPREM_LABEL, **SUPREM)
        ax.plot(e_h, [hof[e][key] * f for e in e_h], color="black", label="Hofker 1975 SIMS", **POINT)
        ax.set_xscale("log")
        ax.set_xlim(10, 200)
        ax.set_xlabel(r"Energy $E$ (keV)")
        ax.set_ylabel(ylabel)
        for e in e_h:
            g = gibbons_moments("boron", float(e))
            nums.append(f"{key} {e}: Gibbons/Hofker {_g(g[col] / hof[e][key])}, SUPREM/Hofker "
                        f"{_g(sup[e][key] / hof[e][key])}" + (f", ICF/Hofker {_g(range_statistics('boron', float(e))[col] / hof[e][key])}"
                                                               if key != "skewness" else ""))
    axes[0].set_ylim(0, 560)
    axes[1].set_ylim(0, 125)
    axes[2].set_ylim(-2.6, 0.4)
    for k, ax in enumerate(axes):
        _label(ax, "abc"[k], x=0.06 if k < 2 else 0.85, y=0.95 if k < 2 else 0.95)
    handles, labels = axes[2].get_legend_handles_labels()
    _finish(fig, "Boron range moments against energy: Hofker 1975 SIMS (crystalline-Si density), ICF Table 8.1, "
            "Gibbons 1975 and the SUPREM-IV.GS 1993 default table. " + "; ".join(nums) + ".",
            "Hofker 1975 Table 4.II (p.57), amorphous Si converted by 1.04 (p.56); SUPREM-IV moments measured from "
            "its Pearson profile at 1e14 cm^-2 (validation/suprem4gs/run_suprem4.py). Computed by range_tables.py.")
    fig.tight_layout(rect=(0, 0.1, 1, 1), pad=0.4, w_pad=1.2)
    fig.legend(handles, labels, loc="lower center", ncol=4, fontsize=7, frameon=False, bbox_to_anchor=(0.5, 0.0))
    _save(fig, "fig17_moments_vs_energy.png")


def fig18_nist_srm2137():
    xm, cm = (np.asarray(v) for v in reference.nist_srm2137())
    xs, cs = (np.asarray(v) for v in reference.suprem4gs_profile("nist_b50_as_implanted"))
    x = np.linspace(0.0, 0.6, 6001)
    rp, drp = range_statistics("boron", 50.0)
    g = gibbons_moments("boron", 50.0)
    c_icf = gaussian_profile(x, 1e15, rp, drp)
    c_gib, _ = build_profile(x, 1e15, g[0], g[1], g[2], g[3], model="pearson")
    meas = _moments_cut(xm, cm)
    models = [("ICF Table 8.1", x, c_icf, dict(color=BLUE)),
              ("Gibbons 1975 (Pearson IV)", x, c_gib, dict(color=MAGENTA, ls="--")),
              (reference.SUPREM_LABEL, xs, cs, SUPREM)]
    fig, (axl, axr) = plt.subplots(1, 2, figsize=TWO, gridspec_kw={"width_ratios": [1.6, 1]})
    axl.plot(xm * 1e3, cm, color="black", label="NIST SRM 2137 SIMS", **POINT)
    ratios = []
    for name, xx, cc, style in models:
        axl.plot(np.asarray(xx) * 1e3, cc, label=name, **style)
        r = _moments_cut(xx, cc)
        ratios.append((name, r[0] / meas[0], r[1] / meas[1]))
    axl.set_yscale("log")
    axl.set_xlim(0, 400)
    axl.set_ylim(1e16, 1e22)
    axl.set_xlabel(DEPTH_NM)
    axl.set_ylabel(CONC)
    axl.legend(loc="upper right", fontsize=6.5, handlelength=1.8)
    _label(axl, "a")
    w = 0.35
    pos = np.arange(len(ratios))
    axr.axhspan(0.9, 1.1, color=SHADE, lw=0)
    axr.axhline(1.0, color=GREY, lw=ps.LW_THIN, ls=":")
    for dy, (band, col) in ((1.2, (0.8, GREY)), ):
        axr.axhline(dy, color=col, lw=ps.LW_THIN, ls="--")
        axr.axhline(band, color=col, lw=ps.LW_THIN, ls="--")
    axr.bar(pos - w / 2, [r[1] for r in ratios], w, color=ps.tint(BLUE, 0.6), edgecolor=BLUE, lw=0.45,
            label=r"$R_p$ / NIST")
    axr.bar(pos + w / 2, [r[2] for r in ratios], w, color=ps.tint(MAGENTA, 0.6), edgecolor=MAGENTA, lw=0.45,
            label=r"$\Delta R_p$ / NIST")
    axr.set_xticks(pos, ["ICF", "Gibbons", "SUPREM-IV"])
    axr.tick_params(axis="x", which="minor", bottom=False, top=False)
    axr.set_ylim(0.75, 1.3)
    axr.set_ylabel("Model / NIST SIMS")
    axr.legend(loc="upper right", fontsize=6.5)
    _label(axr, "b")
    _finish(fig, "Boron 50 keV against the NIST SRM 2137 SIMS profile; moments over 20-320 nm. NIST Rp "
            f"{_g(meas[0] * 1e3)} nm, dRp {_g(meas[1] * 1e3)} nm. "
            + "; ".join(f"{n}: Rp {_g(a)}, dRp {_g(b)}" for n, a, b in ratios)
            + ". Bands fixed before the comparison: Rp 10 % (shaded), dRp 20 % (dashed).",
            "NIST SRM 2137 certificate (2010) Table 1, read once from the page image; 10B, energy not calibrated. "
            "Models at 1e15 cm^-2, 11B tables. Computed by range_tables.py, profiles.py, moments.py.")
    _save(fig, "fig18_nist_srm2137.png")


def fig19_anneal_vs_suprem():
    x0, c0 = (np.asarray(v) for v in reference.suprem4gs_profile("b30_as_implanted"))
    xs = np.linspace(0.0, 3.0, 3001)
    cu = np.interp(xs, x0, c0, right=0.0)
    rp_cm = range_statistics("boron", 30.0)[0] * 1e-4
    d_b = intrinsic_diffusivity("boron", 1000.0)
    s_oed = float(reference.oed_handoff()["value"])
    c_int30, _ = diffuse(xs, cu, d_b, 1800.0)
    c_ted, _ = anneal_with_ted(xs, cu, "boron", 1000.0, 1800.0, rp_cm, 1e14)
    c_int60, _ = diffuse(xs, cu, d_b, 3600.0)
    c_oed, _ = anneal_with_ted(xs, cu, "boron", 1000.0, 3600.0, rp_cm, 1e14, supersaturation_override=s_oed,
                               supersaturation_duration_s=3600.0, vacancy_model="steady_state")
    # (legend label, report name, x, C, style)
    panels = [("inert, 30 min", [("this package, intrinsic $D$", "intrinsic D", xs, c_int30, dict(color=BLUE, ls="--")),
                                 ("this package, TED (" + SN("icf") + ")", "TED icf", xs, c_ted, dict(color=BLUE))],
               [("fermi", "inert30_fermi", SUPREM_ALT), ("two.dim + damage", "inert30_twodim_damage", SUPREM)]),
              ("dry O$_2$, 60 min", [("this package, intrinsic $D$", "intrinsic D", xs, c_int60,
                                      dict(color=MAGENTA, ls="--")),
                                     (f"this package, OED ($S = {s_oed:.2f}$)", f"OED S {s_oed:.4g}", xs, c_oed,
                                      dict(color=MAGENTA))],
               [("fermi", "dry60_fermi", SUPREM_ALT), ("two.dim", "dry60_twodim", SUPREM)])]
    fig, axes = plt.subplots(1, 2, figsize=(ps.DOUBLE, 3.3), sharey=True)
    nums = [f"as-implanted xj {_g(_xj(xs, cu))} um"]
    for k, (ax, (title, ours, sups)) in enumerate(zip(axes, panels)):
        ax.plot(x0, c0, color=ps.tint(GREY, 0.45), lw=ps.LW, label="as implanted (SUPREM-IV)")
        tag = "inert 30 min" if k == 0 else "dry 60 min"
        for name, short, xx, cc, style in ours:
            ax.plot(xx, cc, label=name, **style)
            nums.append(f"{tag} {short} xj {_g(_xj(xx, cc))} um")
        for name, case, style in sups:
            xx, cc = reference.suprem4gs_profile(case)
            ax.plot(xx, cc, label="SUPREM-IV, " + name, **style)
            nums.append(f"{tag} SUPREM-IV {name} xj {_g(_xj(xx, cc))} um")
        ax.axhline(1e15, color=GREY, lw=ps.LW_THIN)
        ax.set_yscale("log")
        ax.set_xlim(0.0, 1.5)
        ax.set_ylim(1e14, 3e19)
        ax.set_xlabel(DEPTH_UM)
        _label(ax, "ab"[k], note=f"1000 {DEG}C, " + title, x=0.48)
    axes[0].set_ylabel(CONC)
    fig.tight_layout(rect=(0, 0.17, 1, 1), pad=0.4, w_pad=1.2)
    for ax in axes:                     # each panel's key under it, outside the axes
        h, lab = ax.get_legend_handles_labels()
        box = ax.get_position()
        fig.legend(h, lab, loc="upper center", bbox_to_anchor=(0.5 * (box.x0 + box.x1), 0.15), ncol=2,
                   fontsize=6.2, handlelength=1.6, columnspacing=0.8, frameon=False)
    fig.paper = ("Boron 30 keV, 1e14 cm^-2 into 1e15 cm^-3 phosphorus, annealed at 1000 C: this package against "
            "SUPREM-IV.GS 1993 point-defect methods, from SUPREM-IV's as-implanted profile. " + "; ".join(nums) + ".",
            "SUPREM-IV runs: validation/suprem4gs/run_suprem4.py (decks of the Dec 18 TED/OED comparison). This package: "
            "diffusivity icf, TED icf (box model), OED supersaturation from the oxidation package "
            "(data/reference/oed_handoff_1000C_60min.json) with f_I = 1 (C-49). Junctions at 1e15 cm^-3.")
    _save(fig, "fig19_anneal_vs_suprem.png")


FIGURES = (fig01_implant_profiles, fig02_pearson_plane, fig03_pearson_anchors, fig04_three_moment_paths,
           fig05_trim_measurements, fig06_masking, fig07_lateral_sources, fig08_damage, fig09_diffusivity_sets,
           fig10_predep_drivein, fig11_extrinsic, fig12_solver_startup, fig13_ted_closed_forms,
           fig14_ted_inversion, fig15_segregation, fig16_electrical_readout, fig17_moments_vs_energy,
           fig18_nist_srm2137, fig19_anneal_vs_suprem)


def main(outdir=None, report=None):
    """Write every figure to outdir (default: docs/figures/); return the report lines, also written to `report` if given."""
    global OUT
    if outdir is not None:
        OUT = str(outdir)
    os.makedirs(OUT, exist_ok=True)
    REPORT.clear()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        for fn in FIGURES:
            fn()
            print(f"saved {fn.__name__}", file=sys.stderr)
    ours = [w for w in caught if "implant_diffusion" in str(w.filename) or "make_figures" in str(w.filename)]
    if ours:   # a model warning (validity bound, placeholder) in a figure is a bug in the figure
        raise RuntimeError("figure code raised package warnings: " + "; ".join(str(w.message) for w in ours))
    print(f"figures written to {OUT}", file=sys.stderr)
    if report is not None:
        with open(report, "w", encoding="utf-8") as fh:
            fh.write("\n".join(REPORT) + "\n")
    return list(REPORT)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Regenerate every figure (V5).")
    ap.add_argument("--outdir", default=None, help="folder for the PDFs and PNGs (default: docs/figures/)")
    ap.add_argument("--report", default=None, help="write the text report here")
    a = ap.parse_args()
    sys.stdout.write("\n".join(main(a.outdir, a.report)) + "\n")
