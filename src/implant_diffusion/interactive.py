"""Plot functions for the notebooks (examples/notebooks/) and for quick looks: each takes plain slider values and
returns a matplotlib Figure. Needs the `plot` or `interactive` extra; matplotlib is imported inside the functions, so
importing this module costs nothing and the rest of the package never needs matplotlib (D-29).

The figures use the settings in `paperstyle.py` without LaTeX, so they draw quickly when a slider moves and need
nothing installed beyond matplotlib. Calling a function applies those settings to matplotlib globally.

Every number drawn is computed by the package with the named parameter set shown in the figure. A combination the
package refuses (an energy outside Table 8.1, a Pearson point below the bell floor, a diffusivity set outside its
temperature range) returns a figure that states the refusal instead of raising, so a slider can be dragged anywhere.
Warnings the package raises (a placeholder, a value past a fit's validity bound) are written under the plot.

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
from .predep import gaussian_drivein_profile
from .profiles import build_profile, classify_pearson_type, gaussian_profile
from .range_tables import (
    build_implant_profile,
    build_implant_profile_edgeworth,
    build_implant_profile_joined,
    range_statistics,
)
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
FUNCTIONS = ("implant_profile", "pearson_shape", "masked_implant", "diffusivity_sets", "ted_anneal",
             "solver_startup", "electrical_readout")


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
    return fig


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
    ax.set_title(f"{species} {float(energy_kev):g} keV, {dose:.2g} cm$^{{-2}}$: $R_p = {rp * 1e3:.1f}$ nm, "
                 f"$\\Delta R_p = {drp * 1e3:.1f}$ nm")
    ax.legend(loc="upper right", fontsize=7)
    fig.tight_layout()
    fig.profile = (x, c)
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
    return fig


@_styled
def diffusivity_sets(species="boron", temp_c=1000.0):
    """Intrinsic diffusivity of one species from every named set that has it, 800 to 1200 C, with the values at
    the chosen temperature. A set is drawn only over its own range; sets that refuse the temperature are listed."""
    t = np.linspace(800.0, 1200.0, 161)
    tc = float(temp_c)
    fig, ax = _figure()
    ax = ax[0, 0]
    refused, at_t = [], []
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
    if not at_t and not refused:
        raise ValueError(f"no diffusivity set has {species!r}; sets: {', '.join(DIFFUSIVITY_SETS)}")
    ax.axvline(tc, color=GREY, lw=0.8, ls=":")
    ax.set_yscale("log")
    ax.set_xlim(800, 1200)
    ax.set_xlabel(f"Temperature $T$ ({DEG}C)")
    ax.set_ylabel("Intrinsic diffusivity $D$ (cm$^2$/s)")
    ax.set_title(f"{species}: intrinsic $D$ from each named set, never mixed")
    ax.legend(loc="lower right", fontsize=7, title=TX(f"at {tc:g} {DEG}C: " + ", ".join(at_t)) if at_t else None,
              title_fontsize=7)
    fig.tight_layout()
    fig.notes = refused
    fig.refused = refused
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
    ax.plot(x * 1e3, c0, color=GREY, ls=":", label=f"as implanted: {species} {e:g} keV, {dose:.2g} cm$^{{-2}}$")
    level = 1e17
    for tc, ts, color, c, info in runs:
        dt = info["dt_enhanced_cm2"] + info["dt_normal_cm2"]
        xj = _crossing(x, c, level)
        ax.plot(x * 1e3, c, color=color,
                label=f"{tc:g} {DEG}C, {ts:g} s: total $Dt$ {dt:.3g} cm$^2$, $10^{{17}}$ at {xj * 1e3:.0f} nm")
    ax.axhline(level, color=GREY, lw=0.8, ls="--")
    ax.set_yscale("log")
    ax.set_ylim(max(float(np.max(c0)) * 1e-4, 1e14), float(np.max(c0)) * 3.0)
    ax.set_xlim(0, x[-1] * 1e3)
    ax.set_xlabel(DEPTH_NM)
    ax.set_ylabel(CONC)
    title = f"Anneal with TED: sets diffusivity {SN('icf')}, TED {SN('icf')}"
    threshold = runs[0][4]["amorphization_dose_cm2"]
    if threshold is not None and dose >= threshold:
        title += f"\nOutside the TED model: dose reaches amorphization ({threshold:.2g} cm$^{{-2}}$ at 100 keV)"
    ax.set_title(title)
    ax.legend(loc="upper right", fontsize=7)
    fig.tight_layout()
    fig.runs = [(tc, ts, info) for tc, ts, _, _, info in runs]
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
    bx.plot(xg, c, color=BLUE, label=f"boron, dose {q:.3g} cm$^{{-2}}$")
    bx.axhline(cb, color=GREY, ls=":", lw=1.0, label=f"background {cb:.2g} cm$^{{-3}}$")
    bx.set_yscale("log")
    bx.set_ylim(cb * 0.1, cs * 3.0)
    bx.set_xlim(0, x_max)
    bx.set_xlabel(DEPTH_UM)
    bx.set_ylabel(CONC)
    bx.set_title(f"$x_j = {xj:.2f}$ $\\mu$m, $R_s = {rs:.0f}$ $\\Omega$/sq ({SN(model)})")
    bx.legend(loc="upper right", fontsize=7)
    fig.tight_layout()
    fig.result = {"xj_um": xj, "rs_ohm_sq": rs, "model": model, "dose_cm2": q}
    return fig
