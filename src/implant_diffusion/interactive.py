"""Plot functions for the notebooks (examples/notebooks/) and for quick looks: each takes plain slider values and
returns a matplotlib Figure. Needs the `plot` or `interactive` extra; matplotlib is imported inside the functions, so
importing this module costs nothing and the rest of the package never needs matplotlib (D-29).

The figures use the settings in `paperstyle.py` without LaTeX, so they draw quickly when a slider moves and need
nothing installed beyond matplotlib. Calling a function applies those settings to matplotlib globally.

Every number drawn is computed by the package with the named parameter set shown in the figure. A combination the
package refuses (an energy outside Table 8.1, a Pearson point below the bell floor, a diffusivity set outside its
temperature range) returns a figure that states the refusal instead of raising, so a slider can be dragged anywhere.
Warnings the package raises (a placeholder, a value past a fit's validity bound) are written under the plot.
A function may attach `fig.readout`, a list of at most four (label, value) strings with the key numbers of the call;
the live page (site/) shows them beside the figure.

    from implant_diffusion import interactive
    interactive.ted_anneal(temp_c=800.0, time_s=120.0).savefig("ted.png")
"""
from __future__ import annotations

import math
import warnings

import numpy as np

from . import paperstyle as ps
from .diffusivity import DEFAULT_DIFFUSIVITY_SET, DIFFUSIVITY_SETS, intrinsic_diffusivity
from .electrical import (
    CT_VALID_MAX_CM3,
    DEFAULT_MOBILITY_MODEL,
    MOBILITY_MODELS,
    mobility,
    mobility_model,
    sheet_resistance_ohm_sq,
)
from .electrical import junction_depth_um as junction_depth_on_grid
from .lateral import lateral_parameter, masked_implant_2d
from .moments import measure_moments
from .predep import gaussian_drivein_profile
from .profiles import build_profile, classify_pearson_type, gaussian_profile
from .range_tables import (
    build_implant_profile,
    build_implant_profile_edgeworth,
    build_implant_profile_joined,
    gibbons_moments,
    range_statistics,
)
from .solver import diffuse
from .solvers import STARTUP_HALF_STEPS, Grid, diffuse_fvm
from .ted_anneal import anneal_with_ted

# Colours and sizes from paperstyle.py, as in scripts/make_figures.py.
PALETTE = ps.PALETTE
BLUE, MAGENTA, GREEN, VIOLET, SKY, GREY = PALETTE
SIZE = ps.figsize(ps.ONEHALF)
WIDE = (ps.DOUBLE, 2.8)
SN, TX = ps.setname, ps.text
DEG = r"$^\circ$"
DEPTH_NM = r"Depth $x$ (nm)"
DEPTH_UM = r"Depth $x$ ($\mu$m)"
CONC = r"Concentration $C$ (cm$^{-3}$)"
SPECIES = ("boron", "phosphorus", "arsenic", "antimony")
PROFILE_MODELS = ("gaussian", "joined", "edgeworth")
LATERAL_SOURCES = ("gibbons1975", "furukawa1972", "hobler1987")   # the placeholder has no table (not offered)
STARTUPS = tuple(STARTUP_HALF_STEPS)
SET_COLOR = {"icf": BLUE, "fair1981": MAGENTA, "fahey1989_suprem": GREEN, "haddara2000": VIOLET}
REFUSED = (ValueError, KeyError, TypeError)
# Solver demonstration problem (design choice, D-29): a unit box 0.2 um wide on 200 uniform cells over 1 um, D in
# um^2/s converted to cm^2/s, compared with a run of REFERENCE_STEPS steps of the default start-up.
UM2_TO_CM2 = 1e-8
REFERENCE_STEPS = 4096
TED_GRID_POINTS = 801
RANGE_QUANTITIES = ("Rp", "dRp", "skewness")
NIST_MODELS = ("all", "ICF Table 8.1 Gaussian", "Gibbons Pearson IV", "SUPREM-IV.GS 1993")
ANNEAL_CASES = ("inert 30 min", "dry O2 60 min")
ANNEAL_MODES = ("both", "intrinsic", "enhanced")      # enhanced: TED in the inert case, OED in the dry O2 case
SUPREM_STYLE = dict(color="black", ls=(0, (3.0, 1.6)), lw=ps.LW_THIN)      # SUPREM-IV.GS 1993, every comparison
SUPREM_ALT = dict(color="black", ls=":", lw=ps.LW_THIN + 0.1)             # its second method in the same panel
SUPREM_MARK = dict(color="black", ls="none", marker=".", ms=3.0)
NIST_SPAN_UM = (0.020, 0.320)                       # the certificate table's span; every profile is cut alike
JUNCTION_BACKGROUND_CM3 = 1e15                      # junction level of the SUPREM-IV comparison (fig19)
FUNCTIONS = ("implant_profile", "pearson_shape", "masked_implant", "diffusivity_sets", "ted_anneal",
             "solver_startup", "electrical_readout", "range_moments", "nist_profile", "anneal_vs_suprem",
             "implant_and_anneal")


def _figure(nrows=1, ncols=1, figsize=None):
    """A Figure not registered with pyplot (no global state; notebooks display the returned object)."""
    from matplotlib.figure import Figure

    fig = Figure(figsize=figsize or SIZE, dpi=110)
    axes = fig.subplots(nrows, ncols, squeeze=False)
    return fig, axes


def _styled(fn):
    """Apply paperstyle without LaTeX, record package warnings, turn refusals into figures."""
    def wrapper(*args, **kwargs):
        ps.apply(usetex=False)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            try:
                fig = fn(*args, **kwargs)
            except REFUSED as exc:
                return refusal_figure(exc)
        notes = []
        for w in caught:
            text = str(w.message)
            if text not in notes:
                notes.append(text)
        notes += [n for n in getattr(fig, "notes", []) if n not in notes]
        fig.notes = notes
        fig.readout = [(str(a), str(b)) for a, b in getattr(fig, "readout", [])][:4]
        if notes:
            fig.text(0.01, 0.005, TX(_wrap("Note: " + " | ".join(notes), 150)), fontsize=7, color=MAGENTA,
                     ha="left", va="bottom")
            fig.subplots_adjust(bottom=max(fig.subplotpars.bottom, 0.2))
        return fig
    wrapper.__name__, wrapper.__doc__ = fn.__name__, fn.__doc__
    return wrapper


def refusal_figure(message):
    """A figure that states why the package refused the combination (used instead of raising)."""
    ps.apply(usetex=False)
    fig, ax = _figure(figsize=(ps.DOUBLE, 1.6))
    ax = ax[0, 0]
    ax.axis("off")
    ax.text(0.0, 0.9, "Refused by the package", fontsize=11, va="top", transform=ax.transAxes)
    ax.text(0.0, 0.62, TX(_wrap(str(message).replace("$", ""))), fontsize=9, va="top", transform=ax.transAxes)
    fig.refusal = str(message)
    fig.readout = []
    return fig


_SUP = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")


def _sci(v, digits=2):
    """1.5 × 10¹⁹ for readouts (plain text, no mathtext)."""
    m, e = f"{float(v):.{digits - 1}e}".split("e")
    return f"{m} × 10{str(int(e)).translate(_SUP)}"


def _mt(v, digits=2):
    """Mathtext for a legend or title: $1.5\\times10^{19}$ (a bare power of ten as $10^{15}$)."""
    m, e = f"{float(v):.{digits - 1}e}".split("e")
    mant = "" if float(m) == 1.0 else f"{float(m):g}\\times"
    return f"${mant}10^{{{int(e)}}}$"


def _wrap(text, width=95):
    import textwrap
    return "\n".join(textwrap.wrap(str(text), width))


def _depth_grid(species, energy_kev, n=TED_GRID_POINTS, floor_um=0.4):
    rp, drp = range_statistics(species, energy_kev)
    return np.linspace(0.0, max(floor_um, rp + 10.0 * drp), n), rp, drp


def _crossing(x, c, level):
    """Deepest depth where c falls through level (linear interpolation), or nan."""
    above = np.nonzero(c >= level)[0]
    if above.size == 0 or above[-1] + 1 >= c.size:
        return float("nan")
    i = above[-1]
    return float(x[i] + (level - c[i]) * (x[i + 1] - x[i]) / (c[i + 1] - c[i]))


@_styled
def implant_profile(species="boron", energy_kev=40.0, dose_cm2=1e15, model="gaussian"):
    """As-implanted depth profile from ICF Table 8.1 (gaussian) or from the three Gibbons moments (joined
    half-Gaussian, Edgeworth), drawn against the Gaussian of the same Rp and dRp."""
    if model not in PROFILE_MODELS:
        raise ValueError(f"unknown profile model {model!r}; accepted: {', '.join(PROFILE_MODELS)}")
    x, rp, drp = _depth_grid(species, float(energy_kev), n=1201)
    dose = float(dose_cm2)
    cg = gaussian_profile(x, dose, rp, drp)
    fig, ax = _figure()
    ax = ax[0, 0]
    if model == "gaussian":
        c, info = build_implant_profile(x, species, float(energy_kev), dose)
        label = f"Gaussian, Table 8.1 ({SN('icf_table_8_1')})"
    else:
        build = build_implant_profile_joined if model == "joined" else build_implant_profile_edgeworth
        c, info = build(x, species, float(energy_kev), dose)
        label = f"{model}, Gibbons moments, $\\gamma = {info.get('gamma', float('nan')):+.3f}$"
        ax.plot(x * 1e3, cg, color=GREY, ls="--", label="Gaussian, Table 8.1 (same $R_p$, $\\Delta R_p$)")
    ax.plot(x * 1e3, c, color=BLUE, label=label)
    ax.set_yscale("log")
    peak = float(np.max(c))
    ax.set_ylim(peak * 1e-4, peak * 3.0)
    ax.set_xlim(0, x[-1] * 1e3)
    ax.set_xlabel(DEPTH_NM)
    ax.set_ylabel(CONC)
    ax.set_title(f"{species} {float(energy_kev):g} keV, {_mt(dose)} cm$^{{-2}}$: $R_p = {rp * 1e3:.1f}$ nm, "
                 f"$\\Delta R_p = {drp * 1e3:.1f}$ nm")
    ax.legend(loc="upper right", fontsize=7)
    fig.tight_layout()
    fig.profile = (x, c)
    fig.readout = [("Projected range Rp", f"{rp * 1e3:.1f} nm"), ("Straggle ΔRp", f"{drp * 1e3:.1f} nm"),
                   ("Peak concentration", _sci(np.max(c)) + " cm⁻³")]
    if model != "gaussian":
        fig.readout.append(("Skewness γ", f"{info.get('gamma', float('nan')):+.3f}"))
    return fig


@_styled
def pearson_shape(gamma=0.5, beta=3.5, rp_nm=100.0, drp_nm=40.0, dose_cm2=1e15):
    """A profile with the chosen skewness and kurtosis, built through the Pearson type its moments select
    (classify_pearson_type), against the Gaussian. Points below the bell-shape floor are refused."""
    g, b = float(gamma), float(beta)
    rp, drp, dose = float(rp_nm) * 1e-3, float(drp_nm) * 1e-3, float(dose_cm2)
    x = np.linspace(0.0, max(0.4, rp + 10.0 * drp), 1201)
    kind = classify_pearson_type(g, b)
    c, info = build_profile(x, dose, rp, drp, g, b)
    fig, ax = _figure()
    ax = ax[0, 0]
    ax.plot(x * 1e3, gaussian_profile(x, dose, rp, drp), color=GREY, ls="--", label="Gaussian (two moments)")
    ax.plot(x * 1e3, c, color=BLUE, label=f"{SN(info.get('model', 'pearson'))}, region {kind}")
    ax.set_yscale("log")
    peak = float(np.max(c))
    ax.set_ylim(peak * 1e-4, peak * 3.0)
    ax.set_xlim(0, x[-1] * 1e3)
    ax.set_xlabel(DEPTH_NM)
    ax.set_ylabel(CONC)
    ax.set_title(f"$\\gamma = {g:+.2f}$, $\\beta = {b:.2f}$: Pearson region {kind}")
    ax.legend(loc="upper right", fontsize=7)
    fig.tight_layout()
    fig.info = info
    fig.readout = [("Pearson region", str(kind)), ("Model", str(info.get("model", "pearson"))),
                   ("Peak concentration", _sci(np.max(c)) + " cm⁻³")]
    return fig


@_styled
def masked_implant(species="phosphorus", energy_kev=50.0, dose_cm2=1e15, lateral_source="gibbons1975",
                   opening_nm=0.0, z_over_rp=1.0):
    """Two-dimensional implant at an opaque mask edge (opening_nm = 0) or through an opening of that width: the
    Table 8.1 depth profile times the lateral factor of the chosen source (hobler1987 at depth z/Rp)."""
    if lateral_source not in LATERAL_SOURCES:
        raise ValueError(f"lateral source {lateral_source!r} is not offered here; accepted: "
                         f"{', '.join(LATERAL_SOURCES)} (a placeholder has no source)")
    e = float(energy_kev)
    rp, drp = range_statistics(species, e)
    y = np.linspace(0.0, rp + 5.0 * drp, 301)
    lat = lateral_parameter(lateral_source, species, e,
                            z_over_rp=float(z_over_rp) if lateral_source == "hobler1987" else None)
    half = float(opening_nm) * 0.5e-3
    reach = max(0.1, rp + 5.0 * drp)
    if half > 0.0:
        xl = np.linspace(-half - reach, half + reach, 401)
        c2d, info = masked_implant_2d(xl, gaussian_profile(y, float(dose_cm2), rp, drp), source=lateral_source,
                                      a_um=half, **lat)
    else:
        xl = np.linspace(-reach, reach, 401)
        c2d, info = masked_implant_2d(xl, gaussian_profile(y, float(dose_cm2), rp, drp), source=lateral_source,
                                      **lat)
    fig, ax = _figure()
    ax = ax[0, 0]
    rel = c2d / c2d.max()
    pcm = ax.pcolormesh(xl * 1e3, y * 1e3, np.log10(np.maximum(rel, 1e-6)), cmap="Blues", vmin=-6, vmax=0,
                        shading="auto")
    levels = [1e-3, 1e-2, 1e-1, 0.5]
    cs = ax.contour(xl * 1e3, y * 1e3, rel, levels=levels, colors=[GREY, GREEN, MAGENTA, VIOLET], linewidths=1.3)
    ax.clabel(cs, fmt={lv: f"{lv:g}" for lv in levels}, fontsize=7.5)
    if half > 0.0:
        ax.axvspan(xl[0] * 1e3, -half * 1e3, ymin=0.97, color="black")
        ax.axvspan(half * 1e3, xl[-1] * 1e3, ymin=0.97, color="black")
    else:
        ax.axvspan(xl[0] * 1e3, 0.0, ymin=0.97, color="black")
    ax.invert_yaxis()
    ax.set_xlabel("Lateral position $x$ (nm); mask in black at the surface")
    ax.set_ylabel("Depth $y$ (nm)")
    ax.set_title(f"{species} {e:g} keV, {SN(lateral_source)}: $\\sigma_x = {info['sigma_x_um'] * 1e3:.1f}$ nm "
                 f"({info['status']})")
    fig.colorbar(pcm, ax=ax, label="$\\log_{10}(C/C_\\mathrm{peak})$")
    fig.tight_layout()
    fig.notes = list(info.get("warnings", []))
    fig.info = info
    fig.readout = [("Lateral σx", f"{info['sigma_x_um'] * 1e3:.1f} nm"), ("Projected range Rp", f"{rp * 1e3:.1f} nm"),
                   ("Straggle ΔRp", f"{drp * 1e3:.1f} nm")]
    return fig


@_styled
def diffusivity_sets(species="boron", temp_c=1000.0):
    """Intrinsic diffusivity of one species from every named set that has it, 800 to 1200 C, with the values at
    the chosen temperature. A set is drawn only over its own range; sets that refuse the temperature are listed."""
    t = np.linspace(800.0, 1200.0, 161)
    tc = float(temp_c)
    fig, ax = _figure()
    ax = ax[0, 0]
    refused, at_t, values = [], [], []
    for name, s in DIFFUSIVITY_SETS.items():
        if species not in s.components:
            continue
        lo, hi = s.temp_range_c.get(species, (t[0], t[-1]))
        tt = t[(t >= lo) & (t <= hi)]
        color = SET_COLOR.get(name, SKY)
        ax.plot(tt, [intrinsic_diffusivity(species, v, set=name) for v in tt], color=color,
                label=SN(name) + (" (default)" if name == DEFAULT_DIFFUSIVITY_SET else ""))
        try:
            d = intrinsic_diffusivity(species, tc, set=name)
        except ValueError as exc:
            refused.append(f"{name}: {exc}")
            continue
        ax.plot([tc], [d], color=color, marker="o")
        at_t.append(f"{name} {d:.3g}")
        values.append((f"D at {tc:g} °C, {name}", _sci(d) + " cm²/s"))
    if not at_t and not refused:
        raise ValueError(f"no diffusivity set has {species!r}; sets: {', '.join(DIFFUSIVITY_SETS)}")
    ax.axvline(tc, color=GREY, lw=0.8, ls=":")
    ax.set_yscale("log")
    ax.set_xlim(800, 1200)
    ax.set_xlabel(f"Temperature $T$ ({DEG}C)")
    ax.set_ylabel("Intrinsic diffusivity $D$ (cm$^2$/s)")
    ax.set_title(f"{species}: intrinsic $D$ from each named set, never mixed")
    ax.legend(loc="upper left", fontsize=7)                     # the values at the chosen temperature are the readouts
    fig.tight_layout()
    fig.notes = refused
    fig.refused = refused
    fig.readout = values
    return fig


@_styled
def ted_anneal(species="boron", energy_kev=10.0, dose_cm2=5e13, temp_c=800.0, time_s=120.0,
               compare_temp_c=1000.0, compare_time_s=10.0):
    """Implant annealed with transient enhanced diffusion (TED set icf, diffusivity set icf, box model) at two
    conditions. With the defaults the colder, longer anneal moves boron further (ICF figure 8.35)."""
    e, dose = float(energy_kev), float(dose_cm2)
    x, rp, _ = _depth_grid(species, e)
    c0, _ = build_implant_profile(x, species, e, dose)
    runs = []
    cases = ((float(temp_c), float(time_s), BLUE), (float(compare_temp_c), float(compare_time_s), MAGENTA))
    for tc, ts, color in cases:
        c, info = anneal_with_ted(x, c0, species, tc, ts, rp * 1e-4, dose)
        runs.append((tc, ts, color, c, info))
    fig, ax = _figure()
    ax = ax[0, 0]
    ax.plot(x * 1e3, c0, color=GREY, ls=":", label=f"as implanted: {species} {e:g} keV, {_mt(dose)} cm$^{{-2}}$")
    level = 1e17
    for tc, ts, color, c, info in runs:
        dt = info["dt_enhanced_cm2"] + info["dt_normal_cm2"]
        xj = _crossing(x, c, level)
        ax.plot(x * 1e3, c, color=color,
                label=f"{tc:g} {DEG}C, {ts:g} s: total $Dt$ {_mt(dt, 3)} cm$^2$, $10^{{17}}$ at {xj * 1e3:.0f} nm")
    ax.axhline(level, color=GREY, lw=0.8, ls="--")
    ax.set_yscale("log")
    ax.set_ylim(max(float(np.max(c0)) * 1e-4, 1e14), float(np.max(c0)) * 3.0)
    ax.set_xlim(0, x[-1] * 1e3)
    ax.set_xlabel(DEPTH_NM)
    ax.set_ylabel(CONC)
    title = f"Anneal with TED: sets diffusivity {SN('icf')}, TED {SN('icf')}"
    threshold = runs[0][4]["amorphization_dose_cm2"]
    if threshold is not None and dose >= threshold:
        title += f"\nOutside the TED model: dose reaches amorphization ({_mt(threshold)} cm$^{{-2}}$ at 100 keV)"
    ax.set_title(title)
    ax.legend(loc="upper right", fontsize=7)
    fig.tight_layout()
    fig.runs = [(tc, ts, info) for tc, ts, _, _, info in runs]
    fig.readout = []
    for k, (tc, ts, _, c, info) in enumerate(runs):
        tag = ("First", "Second")[k] + f" anneal, {tc:g} °C"
        fig.readout += [(tag + ": x at 10¹⁷ cm⁻³", f"{_crossing(x, c, level) * 1e3:.0f} nm"),
                        (tag + ": total Dt", _sci(info["dt_enhanced_cm2"] + info["dt_normal_cm2"]) + " cm²")]
    return fig


@_styled
def solver_startup(n_steps=4, startup="giles4", d_um2_s=1.0, time_ms=1.0):
    """The finite-volume Crank-Nicolson solver on a sharp box with few large steps: without the backward-Euler
    start-up (`none`) the edges ring and go negative; rannacher2 and giles4 damp it. The reference is the default
    start-up with REFERENCE_STEPS steps."""
    if startup not in STARTUP_HALF_STEPS:
        raise ValueError(f"unknown startup {startup!r}; accepted: {', '.join(STARTUP_HALF_STEPS)}")
    grid = Grid.uniform(-0.5, 0.5, 200)
    xc = grid.centres_um
    c0 = np.where(np.abs(xc) < 0.1, 1.0, 0.0)
    d = float(d_um2_s) * UM2_TO_CM2
    t = float(time_ms) * 1e-3
    ref, _ = diffuse_fvm(grid, c0, d, t, REFERENCE_STEPS)
    c, _ = diffuse_fvm(grid, c0, d, t, int(n_steps), startup=startup)
    fig, axes = _figure(1, 2, figsize=WIDE)
    ax, bx = axes[0]
    ax.plot(xc, c0, color=GREY, ls=":", label="initial box")
    ax.plot(xc, ref, color=GREY, lw=3.0, alpha=0.6, label=f"reference, {REFERENCE_STEPS} steps")
    ax.plot(xc, c, color=BLUE if startup != "none" else MAGENTA, marker=".", ms=3,
            label=f"{SN(startup)}, {int(n_steps)} steps")
    ax.set_xlim(-0.3, 0.3)
    ax.set_xlabel("Position $x$ ($\\mu$m)")
    ax.set_ylabel("Normalized concentration $C/C_0$")
    ax.legend(loc="upper right", fontsize=7)
    r = d * 1e8 * (t / int(n_steps)) / (grid.widths_um[0] ** 2)
    ax.set_title(f"After {int(n_steps)} steps, $D\\Delta t/\\Delta x^2 = {r:.3g}$")
    steps = np.unique(np.geomspace(4, 256, 10).astype(int))   # giles4 needs at least 2 steps
    for name, color, ls in (("none", MAGENTA, "--"), ("rannacher2", VIOLET, "-."), ("giles4", BLUE, "-")):
        err = [float(np.max(np.abs(diffuse_fvm(grid, c0, d, t, int(n), startup=name)[0] - ref))) for n in steps]
        bx.plot(steps, err, color=color, ls=ls, marker="o", markersize=3, markerfacecolor="white", label=SN(name))
    bx.axvline(int(n_steps), color=GREY, lw=0.8, ls=":")
    bx.set_xscale("log")
    bx.set_yscale("log")
    bx.set_xlabel("Number of steps $n$")
    bx.set_ylabel("Max-norm error against the reference")
    bx.set_title("Error against the reference")
    bx.legend(loc="lower left", fontsize=7)
    fig.tight_layout()
    fig.min_c = float(np.min(c))
    err_here = float(np.max(np.abs(c - ref)))
    fig.readout = [("Minimum C/C₀", f"{fig.min_c:+.3f}"), ("Max error vs reference", f"{err_here:.2g}"),
                   ("DΔt/Δx²", f"{r:.3g}")]
    return fig


@_styled
def electrical_readout(surface_cm3=4e17, dt_cm2=3.7e-9, background_cm3=1e15, model=DEFAULT_MOBILITY_MODEL):
    """A boron drive-in Gaussian of the given surface concentration and Dt into an n-type background: junction
    depth and sheet resistance (ICF eq 7.4) with the chosen mobility model, beside both models' hole mobility.
    The well-design example (defaults) gives 867 ohm/sq with caughey_thomas1967 against the printed 900."""
    if model not in MOBILITY_MODELS:
        raise ValueError(f"unknown mobility model {model!r}; accepted: {', '.join(MOBILITY_MODELS)}")
    cs, dt, cb = float(surface_cm3), float(dt_cm2), float(background_cm3)
    q = cs * math.sqrt(math.pi * dt)
    x_max = 2.0 * math.sqrt(4.0 * dt * math.log(max(cs / cb, 2.0))) * 1e4 + 0.5
    xg = np.linspace(0.0, x_max, 20001)
    c = gaussian_drivein_profile(xg, q, dt)
    xj = float(junction_depth_on_grid(xg, c, cb))
    rs = float(sheet_resistance_ohm_sq(xg, c, cb, mobility_model("boron", model)))
    fig, axes = _figure(1, 2, figsize=WIDE)
    ax, bx = axes[0]
    n = np.geomspace(1e14, CT_VALID_MAX_CM3, 300)
    for m, ls in (("caughey_thomas1967", "-"), ("masetti1983", "--")):
        ax.plot(n, mobility("boron", n, model=m).mu_cm2Vs, color=MAGENTA, ls=ls, lw=2.4 if m == model else 1.2,
                label=f"{SN(m)}, holes" + (" (used)" if m == model else ""))
    ax.axvline(cs, color=GREY, lw=0.8, ls=":")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Doping $N$ (cm$^{-3}$)")
    ax.set_ylabel("Hole mobility $\\mu_p$ (cm$^2$ V$^{-1}$ s$^{-1}$)")
    ax.set_title("Low-field mobility")
    ax.legend(loc="lower left", fontsize=7)
    bx.plot(xg, c, color=BLUE, label=f"boron, dose {_mt(q, 3)} cm$^{{-2}}$")
    bx.axhline(cb, color=GREY, ls=":", lw=1.0, label=f"background {_mt(cb)} cm$^{{-3}}$")
    bx.set_yscale("log")
    bx.set_ylim(cb * 0.1, cs * 3.0)
    bx.set_xlim(0, x_max)
    bx.set_xlabel(DEPTH_UM)
    bx.set_ylabel(CONC)
    bx.set_title(f"$x_j = {xj:.2f}$ $\\mu$m, $R_s = {rs:.0f}$ $\\Omega$/sq ({SN(model)})")
    bx.legend(loc="upper right", fontsize=7)
    fig.tight_layout()
    fig.result = {"xj_um": xj, "rs_ohm_sq": rs, "model": model, "dose_cm2": q}
    fig.readout = [("Junction depth xj", f"{xj:.2f} µm"), ("Sheet resistance Rs", f"{rs:.0f} Ω/sq"),
                   ("Dose Q", _sci(q) + " cm⁻²")]
    return fig


# ---------------------------------------------------------------------------------------------------------------
# Comparison with measurements and SUPREM-IV.GS (data through implant_diffusion.reference)
# ---------------------------------------------------------------------------------------------------------------

def _median_ratio(values):
    return f"{float(np.median(values)):.2f}" if len(values) else "n/a"


def _span_moments(x, c, lo=NIST_SPAN_UM[0], hi=NIST_SPAN_UM[1]):
    """Rp and dRp (um) over the certificate table's span (validation/nist_srm2137/nist_compare.py)."""
    x, c = np.asarray(x), np.asarray(c)
    k = (x >= lo) & (x <= hi)
    m = measure_moments(x[k], c[k])
    return m["Rp_um"], m["dRp_um"]


def _junction_um(x, c, background=JUNCTION_BACKGROUND_CM3):
    """First crossing of `background` after the peak, interpolated in log C (fig19, validation/suprem4gs)."""
    x, c = np.asarray(x), np.asarray(c)
    below = np.where(c < background)[0]
    below = below[below > np.argmax(c)]
    k = below[0]
    return float(np.interp(np.log(background), [np.log(c[k]), np.log(c[k - 1])], [x[k], x[k - 1]]))


@_styled
def range_moments(species="boron", quantity="Rp"):
    """Rp, dRp or skewness against energy, 10 to 200 keV: ICF Table 8.1 (a Gaussian, so skewness 0), the Gibbons 1975
    tables, the SUPREM-IV.GS 1993 default table (boron, phosphorus, arsenic) and, for boron, Hofker 1975 SIMS points
    (amorphous Si converted to crystalline density)."""
    from matplotlib.ticker import LogLocator, NullFormatter, ScalarFormatter

    from . import reference as ref

    if quantity not in RANGE_QUANTITIES:
        raise ValueError(f"unknown quantity {quantity!r}; accepted: {', '.join(RANGE_QUANTITIES)}")
    sp = str(species).lower()
    col = RANGE_QUANTITIES.index(quantity)
    key = ("Rp_um", "dRp_um", "skewness")[col]
    f = 1e3 if col < 2 else 1.0
    e_line = np.geomspace(10.0, 200.0, 60)
    icf = np.array([range_statistics(sp, e) for e in e_line])
    gib = np.array([gibbons_moments(sp, e)[:3] for e in e_line])
    try:
        sup = ref.suprem4gs_moments(sp)
    except ValueError:
        sup = {}
    hof = ref.hofker1975_moments() if sp == "boron" else {}
    fig, ax = _figure(figsize=ps.figsize(ps.ONEHALF, 0.66))
    ax = ax[0, 0]
    if col < 2:
        ax.plot(e_line, icf[:, col] * f, color=BLUE, label="ICF Table 8.1")
    else:
        ax.axhline(0.0, color=BLUE, label="ICF Table 8.1 (Gaussian)")
    ax.plot(e_line, gib[:, col] * f, color=MAGENTA, ls="--", label="Gibbons 1975")
    e_s = np.array(sorted(sup))
    if sup:
        ax.plot(e_s, [sup[e][key] * f for e in e_s], label=ref.SUPREM_LABEL, **SUPREM_MARK)
    e_h = np.array(sorted(hof))
    if hof:
        ax.plot(e_h, [hof[e][key] * f for e in e_h], color="black", marker="o", label="Hofker 1975 SIMS",
                **ps.DATA_MARKER)
    ax.set_xscale("log")
    ax.set_xlim(10, 200)
    ax.xaxis.set_major_locator(LogLocator(subs=(1.0, 2.0, 5.0)))
    ax.xaxis.set_major_formatter(ScalarFormatter())
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel(r"Energy $E$ (keV)")
    ax.set_ylabel((r"Projected range $R_p$ (nm)", r"Straggle $\Delta R_p$ (nm)", r"Skewness $\gamma$")[col])
    ax.set_title(f"{sp}, 10 to 200 keV", fontsize=8)
    ax.legend(loc="upper left" if col < 2 else "lower left", fontsize=7)
    fig.tight_layout()
    if sp != "boron" and not sup:
        fig.notes = [f"The SUPREM-IV.GS default table has no {sp}."]
    if hof:
        r_g = [gibbons_moments(sp, float(e))[col] / hof[e][key] for e in e_h]
        r_s = [sup[e][key] / hof[e][key] for e in e_h if e in sup]
        fig.readout = []
        if col < 2:
            r_i = [range_statistics(sp, float(e))[col] / hof[e][key] for e in e_h]
            fig.readout.append(("ICF / Hofker, median", _median_ratio(r_i)))
        fig.readout += [("Gibbons / Hofker, median", _median_ratio(r_g)),
                        ("SUPREM-IV / Hofker, median", _median_ratio(r_s)), ("Hofker points", str(len(e_h)))]
    else:
        def show(v):
            return f"{v * f:.1f} nm" if col < 2 else f"{v:+.3f}"
        fig.readout = []
        if col < 2:
            fig.readout.append(("ICF, 100 keV", show(range_statistics(sp, 100.0)[col])))
        fig.readout.append(("Gibbons, 100 keV", show(gibbons_moments(sp, 100.0)[col])))
        if 100 in sup:
            fig.readout.append(("SUPREM-IV, 100 keV", show(sup[100][key])))
    return fig


@_styled
def nist_profile(model="all"):
    """Boron 50 keV, 1e15 cm^-2 against the NIST SRM 2137 SIMS profile (10B, 20-320 nm): ICF Table 8.1 Gaussian,
    Gibbons 1975 Pearson IV, SUPREM-IV.GS 1993 or all three. Rp and dRp are measured over 0.020-0.320 um for every
    profile (validation/nist_srm2137/nist_compare.py); bars show model / NIST."""
    from . import reference as ref

    if model not in NIST_MODELS:
        raise ValueError(f"unknown model {model!r}; accepted: {', '.join(NIST_MODELS)}")
    xm, cm = (np.asarray(v) for v in ref.nist_srm2137())
    xs, cs = (np.asarray(v) for v in ref.suprem4gs_profile("nist_b50_as_implanted"))
    x = np.linspace(0.0, 0.6, 6001)
    rp, drp = range_statistics("boron", 50.0)
    g = gibbons_moments("boron", 50.0)
    c_gib, _ = build_profile(x, 1e15, g[0], g[1], g[2], g[3], model="pearson")
    meas = _span_moments(xm, cm)
    models = [("ICF Table 8.1 Gaussian", "ICF", x, gaussian_profile(x, 1e15, rp, drp), dict(color=BLUE)),
              ("Gibbons Pearson IV", "Gibbons", x, c_gib, dict(color=MAGENTA, ls="--")),
              ("SUPREM-IV.GS 1993", "SUPREM-IV", xs, cs, SUPREM_STYLE)]
    shown = [m for m in models if model in ("all", m[0])]
    fig, axes = _figure(1, 2, figsize=(ps.DOUBLE, 2.9))
    ax, bx = axes[0]
    fig.subplots_adjust()
    ax.plot(xm * 1e3, cm, color="black", marker="o", label="NIST SRM 2137 SIMS", **ps.DATA_MARKER)
    ratios = []
    for name, short, xx, cc, style in shown:
        ax.plot(np.asarray(xx) * 1e3, cc, label=name, **style)
        r = _span_moments(xx, cc)
        ratios.append((name, short, r[0] / meas[0], r[1] / meas[1]))
    ax.set_yscale("log")
    ax.set_xlim(0, 400)
    ax.set_ylim(1e16, 1e22)
    ax.set_xlabel(DEPTH_NM)
    ax.set_ylabel(CONC)
    ax.legend(loc="upper right", fontsize=6.5)
    ps.panel_label(ax, "a")
    pos = np.arange(len(ratios))
    w = 0.35
    bx.axhspan(0.9, 1.1, color=ps.tint(GREY, 0.2), lw=0)
    bx.axhline(1.0, color=GREY, lw=ps.LW_THIN, ls=":")
    for level in (0.8, 1.2):
        bx.axhline(level, color=GREY, lw=ps.LW_THIN, ls="--")
    bx.bar(pos - w / 2, [r[2] for r in ratios], w, color=ps.tint(BLUE, 0.6), edgecolor=BLUE, lw=0.45,
           label=r"$R_p$ / NIST")
    bx.bar(pos + w / 2, [r[3] for r in ratios], w, color=ps.tint(MAGENTA, 0.6), edgecolor=MAGENTA, lw=0.45,
           label=r"$\Delta R_p$ / NIST")
    bx.set_xticks(pos, [r[1] for r in ratios])
    bx.tick_params(axis="x", which="minor", bottom=False, top=False)
    bx.set_xlim(-0.6, max(len(ratios), 2) - 0.4)
    bx.set_ylim(0.75, 1.3)
    bx.set_ylabel("Model / NIST SIMS")
    bx.set_title(r"shaded: $R_p$ within $10\ \%$; dashed: $\Delta R_p$ within $20\ \%$", fontsize=7.5)
    bx.legend(loc="upper right", fontsize=6.5)
    ps.panel_label(bx, "b")
    fig.tight_layout()
    fig.readout = [("NIST Rp, ΔRp", f"{meas[0] * 1e3:.1f}, {meas[1] * 1e3:.1f} nm")]
    fig.readout += [(f"{short} Rp, ΔRp / NIST", f"{a:.2f}, {b:.2f}") for _, short, a, b in ratios]
    fig.ratios = {short: (a, b) for _, short, a, b in ratios}
    return fig


@_styled
def anneal_vs_suprem(case=ANNEAL_CASES[0], mode="both"):
    """Boron 30 keV, 1e14 cm^-2 into 1e15 cm^-3 phosphorus at 1000 C, starting from the SUPREM-IV.GS as-implanted
    profile: this package with intrinsic D, with TED (inert 30 min, diffusivity and TED set icf, box model) or with
    OED (dry O2 60 min, the stored supersaturation of the oxidation package, vacancy model steady_state), against
    SUPREM-IV.GS point-defect methods. Junctions at 1e15 cm^-3."""
    from . import reference as ref

    if case not in ANNEAL_CASES:
        raise ValueError(f"unknown case {case!r}; accepted: {', '.join(ANNEAL_CASES)}")
    if mode not in ANNEAL_MODES:
        raise ValueError(f"unknown mode {mode!r}; accepted: {', '.join(ANNEAL_MODES)}")
    inert = case == ANNEAL_CASES[0]
    seconds = 1800.0 if inert else 3600.0
    x0, c0 = (np.asarray(v) for v in ref.suprem4gs_profile("b30_as_implanted"))
    xs = np.linspace(0.0, 3.0, 3001)
    cu = np.interp(xs, x0, c0, right=0.0)
    rp_cm = range_statistics("boron", 30.0)[0] * 1e-4
    runs = []                                   # (legend label, readout label, concentration, style)
    if mode in ("both", "intrinsic"):
        c_int, _ = diffuse(xs, cu, intrinsic_diffusivity("boron", 1000.0), seconds)
        runs.append(("this package, intrinsic $D$", "Package, intrinsic", c_int, dict(color=BLUE, ls="--")))
    if mode in ("both", "enhanced"):
        if inert:
            c_enh, _ = anneal_with_ted(xs, cu, "boron", 1000.0, seconds, rp_cm, 1e14)
            runs.append((f"this package, TED ({SN('icf')})", "Package, TED", c_enh, dict(color=BLUE)))
        else:
            s_oed = float(ref.oed_handoff()["value"])
            c_enh, _ = anneal_with_ted(xs, cu, "boron", 1000.0, seconds, rp_cm, 1e14, supersaturation_override=s_oed,
                                       supersaturation_duration_s=seconds, vacancy_model="steady_state")
            runs.append((f"this package, OED ($S = {s_oed:.2f}$)", "Package, OED", c_enh, dict(color=MAGENTA)))
    sups = ([("fermi", "inert30_fermi", SUPREM_ALT), ("two.dim + damage", "inert30_twodim_damage", SUPREM_STYLE)]
            if inert else [("fermi", "dry60_fermi", SUPREM_ALT), ("two.dim", "dry60_twodim", SUPREM_STYLE)])
    fig, ax = _figure(figsize=ps.figsize(ps.ONEHALF, 0.72))
    ax = ax[0, 0]
    ax.plot(x0, c0, color=ps.tint(GREY, 0.45), label="as implanted (SUPREM-IV)")
    fig.readout = []
    for label, short, c, style in runs:
        ax.plot(xs, c, label=label, **style)
        fig.readout.append((short + ", xj", f"{_junction_um(xs, c):.3f} µm"))
    for name, sup_case, style in sups:
        xx, cc = ref.suprem4gs_profile(sup_case)
        ax.plot(xx, cc, label="SUPREM-IV, " + name, **style)
        fig.readout.append((f"SUPREM-IV {name}, xj", f"{_junction_um(xx, cc):.3f} µm"))
    ax.axhline(JUNCTION_BACKGROUND_CM3, color=GREY, lw=ps.LW_THIN)
    ax.set_yscale("log")
    ax.set_xlim(0.0, 1.5)
    ax.set_ylim(1e14, 3e19)
    ax.set_xlabel(DEPTH_UM)
    ax.set_ylabel(CONC)
    ax.set_title(f"1000 {DEG}C, {case.replace('O2', 'O$_2$')}; junction at $10^{{15}}$ cm$^{{-3}}$", fontsize=8)
    ax.legend(loc="upper right", fontsize=7)
    fig.tight_layout()
    return fig


@_styled
def implant_and_anneal(species="boron", energy_kev=40.0, dose_cm2=1e15, temp_c=1000.0, time_s=600.0,
                       background_cm3=1e15, model=DEFAULT_MOBILITY_MODEL):
    """One chain: Gaussian as-implanted profile (ICF Table 8.1) -> anneal with TED (set icf, box model) -> junction
    depth against the background and sheet resistance (ICF eq 7.4) with the chosen mobility model."""
    if model not in MOBILITY_MODELS:
        raise ValueError(f"unknown mobility model {model!r}; accepted: {', '.join(MOBILITY_MODELS)}")
    e, dose, tc, ts, nb = float(energy_kev), float(dose_cm2), float(temp_c), float(time_s), float(background_cm3)
    rp, drp = range_statistics(species, e)
    spread_um = math.sqrt(drp ** 2 + 2.0 * intrinsic_diffusivity(species, tc) * ts * 1e8)    # intrinsic spread only
    depth = max(0.4, rp + 10.0 * drp, rp + 8.0 * spread_um)
    for _ in range(2):                              # one retry on a deeper grid: TED adds to the intrinsic spread
        x = np.linspace(0.0, depth, int(round(depth / max(0.001, depth / 1000.0))) + 1)
        c0, _ = build_implant_profile(x, species, e, dose)
        c, info = anneal_with_ted(x, c0, species, tc, ts, rp * 1e-4, dose)
        dt = info["dt_enhanced_cm2"] + info["dt_normal_cm2"]
        if c[-1] < nb:
            break
        depth = depth + 6.0 * math.sqrt(dt) * 1e4
    xj = float(junction_depth_on_grid(x, c, nb))
    rs = float(sheet_resistance_ohm_sq(x, c, nb, mobility_model(species, model)))
    fig, ax = _figure(figsize=ps.figsize(ps.ONEHALF, 0.72))
    ax = ax[0, 0]
    ax.plot(x * 1e3, c0, color=GREY, ls=":", label=f"as implanted: {species} {e:g} keV, {_mt(dose)} cm$^{{-2}}$")
    ax.plot(x * 1e3, c, color=BLUE, label=f"annealed {tc:g} {DEG}C, {ts:g} s: total $Dt$ {_mt(dt, 3)} cm$^2$")
    ax.axhline(nb, color=GREY, ls="--", lw=ps.LW_THIN, label=f"background {_mt(nb)} cm$^{{-3}}$")
    ax.plot([xj * 1e3], [nb], color=MAGENTA, marker="o", ls="none", label=f"$x_j = {xj * 1e3:.0f}$ nm")
    ax.set_yscale("log")
    ax.set_ylim(max(nb * 0.1, float(np.max(c)) * 1e-5), float(np.max(c0)) * 3.0)
    ax.set_xlim(0, min(x[-1], max(2.0 * xj, rp + 6.0 * drp)) * 1e3)
    ax.set_xlabel(DEPTH_NM)
    ax.set_ylabel(CONC)
    ax.set_title(f"$x_j = {xj:.3f}$ $\\mu$m, $R_s = {rs:.0f}$ $\\Omega$/sq ({SN(model)})", fontsize=8)
    ax.legend(loc="upper right", fontsize=7)
    fig.tight_layout()
    fig.result = {"xj_um": xj, "rs_ohm_sq": rs, "dt_cm2": dt, "model": model}
    fig.readout = [("Junction depth xj", f"{xj * 1e3:.0f} nm"), ("Sheet resistance Rs", f"{rs:.0f} Ω/sq"),
                   ("Rp as implanted", f"{rp * 1e3:.1f} nm"), ("Total Dt", _sci(dt) + " cm²")]
    return fig
