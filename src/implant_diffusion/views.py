"""Views of the live page (site/): each function takes plain control values and returns one JSON-ready dictionary of
curves, points and tables (format: `viewkit`). No plotting library, so the page needs numpy and scipy only; the
notebooks keep the figures of `interactive`. Every number comes from the package with the parameter set
named in the view, and tests/test_views.py holds the two modules to the same values.

    from implant_diffusion import views
    views.implant_and_anneal(species="boron", energy_kev=40, dose_cm2=1e15)["result"]
"""
from __future__ import annotations

import functools
import math

import numpy as np

from . import reference as ref
from . import viewkit as vk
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
from .interactive import (
    JUNCTION_BACKGROUND_CM3,
    LATERAL_SOURCES,
    NIST_SPAN_UM,
    REFERENCE_STEPS,
    SPECIES,
    UM2_TO_CM2,
    _crossing,
    _junction_um,
    _span_moments,
)
from .lateral import lateral_parameter, masked_implant_2d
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
from .ted import supersaturation, tau_enhanced_s
from .ted_anneal import anneal_with_ted

view = vk.make_view(ValueError, KeyError, TypeError)
MODELS = {"gaussian": "Gaussian, ICF Table 8.1", "joined": "Joined half-Gaussians, Gibbons", "edgeworth": "Edgeworth, Gibbons",
          "pearson": "Pearson IV, Gibbons"}
RANGE_MODELS = ("icf", "gibbons")
DATASETS = ("hofker-Rp", "hofker-dRp", "hofker-skewness", "nist-Rp", "nist-dRp", "suprem-inert", "suprem-oxygen")
CONC, DEPTH = "Concentration (cm⁻³)", "Depth (nm)"
SUPREM = "SUPREM-IV.GS"
HEADROOM = 1.02          # axis limit over the largest drawn value
PAST_JUNCTION = 1.35     # depth axis over the junction depth
TAIL = 100               # the depth grid ends where the profile is this many times below the background
ICF = "Plummer and Griffin 2023 (ICF)"
HOFKER = "Hofker, Philips Res. Rep. Suppl. 8 (1975)"


def _decades(peak, floor):
    """Log-axis limits: whole decades from `floor` to just above `peak`."""
    return 10.0 ** math.floor(math.log10(floor)), 10.0 ** math.ceil(math.log10(peak * 1.2))


def _nice(v):
    """The next round number above v, for a linear axis that starts at zero."""
    e = 10.0 ** math.floor(math.log10(v))
    return next(k * e for k in (1, 1.2, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10) if k * e >= v * (1 - 1e-9))


def _implant(species, energy, dose):
    return f"{species}, {energy:g} keV, {vk.power(dose)} cm⁻²"


def _duration(s):
    return f"{s / 3600:.3g} h" if s >= 3600 else f"{s / 60:.3g} min" if s >= 60 else f"{s:.3g} s"


def _anneal(species, energy, dose, temp, seconds, ted, need_cm3):
    """(x um, as-implanted, annealed, total Dt cm2, rp um, drp um) on a grid deep enough to fall well below need_cm3,
    so that the closed end of the grid does not move the junction."""
    rp, drp = range_statistics(species, energy)
    d = intrinsic_diffusivity(species, temp)
    depth = max(0.4, rp + 10.0 * drp, rp + 8.0 * math.sqrt(drp ** 2 + 2.0 * d * seconds * 1e8))
    for _ in range(6):                          # deeper grid while the transient carries the tail past its end
        x = np.linspace(0.0, depth, int(round(depth / max(0.001, depth / 1000.0))) + 1)
        c0, _ = build_implant_profile(x, species, energy, dose)
        if ted:
            c, info = anneal_with_ted(x, c0, species, temp, seconds, rp * 1e-4, dose)
            dt = info["dt_enhanced_cm2"] + info["dt_normal_cm2"]
        else:
            c, _ = diffuse(x, c0, d, seconds)
            info, dt = {"dt_enhanced_cm2": 0.0}, d * seconds
        if TAIL * c[-1] < need_cm3:
            break
        depth += 6.0 * math.sqrt(dt) * 1e4
    return x, c0, c, dt, info, rp, drp


# --------------------------------------------------------------------------------------------- implant and anneal
@view
def implant_and_anneal(species="boron", energy_kev=40.0, dose_cm2=1e15, temp_c=1000.0, time_s=600.0, background_cm3=1e15,
                       mobility_set=DEFAULT_MOBILITY_MODEL, ted=True):
    """Gaussian implant (ICF Table 8.1), anneal with or without transient enhanced diffusion, junction depth against the
    background and sheet resistance; below, the range table against Hofker's measured boron ranges."""
    sp = vk.choice("species", species, SPECIES)
    e, dose = float(energy_kev), vk.number("dose", dose_cm2, 1e10, 1e18, "cm⁻²")
    temp, sec = float(temp_c), vk.number("time", time_s, 0.1, 1e6, "s")
    nb = vk.number("background", background_cm3, 1e12, 1e20, "cm⁻³")
    vk.choice("mobility model", mobility_set, MOBILITY_MODELS)
    x, c0, c, dt, info, rp, drp = _anneal(sp, e, dose, temp, sec, bool(ted), nb)
    has_junction = float(c.max()) > nb
    xj = float(junction_depth_on_grid(x, c, nb)) if has_junction else math.nan
    rs = float(sheet_resistance_ohm_sq(x, c, nb, mobility_model(sp, mobility_set))) if has_junction else math.nan
    y_lo, y_hi = _decades(float(max(c0.max(), c.max())), min(nb / 10.0, float(c.max()) / 1e4))
    top = _nice(min(float(x[-1]), max(PAST_JUNCTION * xj if has_junction else 0.0, rp + 6.0 * drp)) * 1e3)
    k = x * 1e3 <= top * HEADROOM
    step = max(1, int(k.sum()) // 260)
    cond = f"{temp:g} °C, {_duration(sec)}"
    plots = [vk.plot(f"Concentration against depth: {_implant(sp, e, dose)}", vk.axis(DEPTH, 0, top), vk.axis(CONC, y_lo, y_hi, "log"),
                     [vk.line(x[k][::step] * 1e3, c0[k][::step], "faint", "As implanted"),
                      vk.line(x[k][::step] * 1e3, c[k][::step], "model", f"Annealed, {cond}")],
                     hlines=[{"at": nb, "label": f"background {vk.power(nb)} cm⁻³"}],
                     mark={"x": xj * 1e3, "y": nb, "text": f"*x*_{{j}} = {vk.num(xj * 1e3, 0)} nm"} if has_junction else None)]
    tables = [vk.rows("Result", ("Sheet resistance", vk.sig(rs), "Ω/sq"), ("*R*_{p}", vk.num(rp * 1e3, 1), "nm"),
                      ("Δ*R*_{p}", vk.num(drp * 1e3, 1), "nm"), ("Total *Dt*", vk.sci(dt), "cm²"))]
    if ted:
        tables.append(vk.rows("Transient enhanced diffusion", ("Supersaturation", vk.sig(float(supersaturation(temp))), ""),
                              ("Duration", vk.sig(float(tau_enhanced_s(temp, rp * 1e-4, dose))), "s"),
                              ("Share of *Dt*", vk.num(100.0 * info["dt_enhanced_cm2"] / dt, 0), "%")))
    if sp == "boron":
        h = ref.hofker1975_moments()
        es = sorted(h)
        dev = {key: [100.0 * (range_statistics(sp, float(v))[i] / h[v][key] - 1.0) for v in es] for i, key in enumerate(("Rp_um", "dRp_um"))}
        sup = ref.suprem4gs_moments(sp)
        sdev = {key: [100.0 * (sup[v][key] / h[v][key] - 1.0) for v in es] for key in ("Rp_um", "dRp_um")}
        plots.append(vk.plot("Deviation of the range table from measured boron ranges", vk.axis("Energy (keV)", 10, 200, "log"),
                             vk.axis("Deviation (%)", -30, 30), [vk.points(es, dev["Rp_um"], "model", "*R*_{p}"), vk.points(es, dev["dRp_um"], "measured", "Δ*R*_{p}")],
                             size="sub", hlines=[{"at": 0.0}], vlines=[{"at": e, "label": f"{e:g} keV"}],
                             note="Six SIMS profiles in amorphous silicon, 30 to 200 keV, converted to crystalline density."))
        tables.append(vk.grid("Agreement with Hofker 1975", ["Median |dev.|, %", "Package", "SUPREM"], [
            [n, vk.num(vk.median_abs(dev[key])), vk.num(vk.median_abs(sdev[key]))] for n, key in (("*R*_{p}", "Rp_um"), ("Δ*R*_{p}", "dRp_um"))]))
    validity = ["Energies outside 10 to 200 keV are refused. The as-implanted shape is Gaussian and leaves out channeling."]
    if ted and dose >= 1e14:
        validity.append("The transient model has no boron clustering and overstates the enhancement at high dose (LIMITATIONS.md).")
    return {"title": f"Implant and anneal: {_implant(sp, e, dose)}, {cond}", "plots": plots, "tables": tables,
            "result": {"value": vk.num(xj * 1e3, 0) if has_junction else "none", "unit": "nm junction depth" if has_junction else "junction: peak is below the background",
                       "label": "Result"}, "validity": validity,
            "sources": [f"Ranges: {ICF}, Table 8.1. Diffusivity: set {DEFAULT_DIFFUSIVITY_SET}. Enhancement: ICF eqs 8.43 and 8.47.",
                        "Mobility: " + ("Caughey and Thomas 1967." if mobility_set.startswith("caughey") else "Masetti, Severi and Solmi 1983.")]
            + ([f"Data: {HOFKER}, Table 4.II."] if sp == "boron" else [])}


# ------------------------------------------------------------------------------------------------- range and shape
@view
def as_implanted(species="boron", energy_kev=50.0, dose_cm2=1e15, model="gaussian"):
    """As-implanted profile by the chosen model, and the projected range against energy from every source."""
    sp, e, dose = vk.choice("species", species, SPECIES), float(energy_kev), vk.number("dose", dose_cm2, 1e10, 1e18, "cm⁻²")
    vk.choice("profile model", model, tuple(MODELS))
    rp, drp = range_statistics(sp, e)
    g = gibbons_moments(sp, e)
    x = np.linspace(0.0, max(0.4, rp + 10.0 * drp), 1201)
    gauss = gaussian_profile(x, dose, rp, drp)
    if model == "gaussian":
        c, moments = build_implant_profile(x, sp, e, dose)[0], (rp, drp, 0.0)
    else:
        moments = g[:3]
        c = (build_profile(x, dose, g[0], g[1], g[2], g[3], model="pearson")[0] if model == "pearson" else
             (build_implant_profile_joined if model == "joined" else build_implant_profile_edgeworth)(x, sp, e, dose)[0])
    peak = float(c.max())
    y_lo, y_hi = _decades(peak, peak / 1e4)
    nist = sp == "boron" and e == 50.0 and abs(dose / 1e15 - 1) < 1e-9
    ser = [vk.line(x[::4] * 1e3, gauss[::4], "faint", MODELS["gaussian"])] if model != "gaussian" else []
    ser.append(vk.line(x[::4] * 1e3, c[::4], "model", MODELS[model]))
    if nist:
        xm, cm = ref.nist_srm2137()
        ser.append(vk.points(np.asarray(xm) * 1e3, cm, "measured", "NIST SRM 2137, SIMS"))
    below = np.nonzero(c > y_lo)[0]
    top = _nice(max(float(x[below[-1]]) * 1e3, 0.35e3 if nist else 0.0))
    es = np.geomspace(10, 200, 50)
    rng = [vk.line(es, [gibbons_moments(sp, v)[0] * 1e3 for v in es], "c1", "Gibbons 1975"),
           vk.line(es, [range_statistics(sp, v)[0] * 1e3 for v in es], "model", "ICF Table 8.1")]
    if sp in ("boron", "phosphorus", "arsenic"):
        s = ref.suprem4gs_moments(sp)
        k = [v for v in sorted(s) if 10 <= v <= 200]
        rng.append(vk.line(k, [s[v]["Rp_um"] * 1e3 for v in k], "suprem", SUPREM))
    if sp == "boron":
        h = ref.hofker1975_moments()
        rng.append(vk.points(sorted(h), [h[v]["Rp_um"] * 1e3 for v in sorted(h)], "measured", "Hofker 1975"))
    hi = _nice(max(v for q in rng for v in q["y"] if v) * HEADROOM)
    return {"title": f"As-implanted profile: {_implant(sp, e, dose)}", "plots": [
                vk.plot(f"As-implanted profile: {_implant(sp, e, dose)}", vk.axis(DEPTH, 0, top), vk.axis(CONC, y_lo, y_hi, "log"), ser,
                        note="Measured: ¹⁰B, noncertified SIMS table of the 2010 certificate." if nist else
                        ("Set 50 keV and 10¹⁵ cm⁻² to overlay the NIST SRM 2137 profile." if sp == "boron" else None)),
                vk.plot("Projected range against energy", vk.axis("Energy (keV)", 10, 200, "log"), vk.axis("Range (nm)", 0, hi), rng, size="sub",
                        vlines=[{"at": e, "label": f"{e:g} keV"}])],
            "result": {"value": vk.num(moments[0] * 1e3, 1), "unit": "nm projected range", "label": "Result"},
            "tables": [vk.rows("Result", ("Straggle Δ*R*_{p}", vk.num(moments[1] * 1e3, 1), "nm"), ("Skewness", vk.num(moments[2], 2, True), ""),
                               ("Peak", vk.sci(peak), "cm⁻³")),
                       vk.grid("Range by source", ["Source", "*R*_{p}, nm", "Δ*R*_{p}, nm"], [
                           ["ICF Table 8.1", vk.num(rp * 1e3, 1), vk.num(drp * 1e3, 1)], ["Gibbons 1975", vk.num(g[0] * 1e3, 1), vk.num(g[1] * 1e3, 1)]])],
            "validity": ["Energies outside 10 to 200 keV are refused. No model here includes channeling."] +
                        (["The Gaussian has no skewness; Hofker measured −0.55 at 30 keV to −2.4 at 200 keV for boron."] if sp == "boron" and model == "gaussian" else []),
            "sources": [f"Ranges: {ICF}, Table 8.1; Gibbons, Johnson and Mylroie 1975."] + ([f"Data: {HOFKER}; NIST SRM 2137."] if sp == "boron" else [])}


@view
def moments_to_shape(gamma=0.5, beta=3.5, rp_nm=100.0, drp_nm=40.0, dose_cm2=1e15):
    """A profile built from four moments through the Pearson type they select, against the Gaussian of the first two."""
    g, b = float(gamma), float(beta)
    rp, drp = vk.number("range", rp_nm, 1, 5000, "nm") * 1e-3, vk.number("straggle", drp_nm, 0.5, 2000, "nm") * 1e-3
    dose = vk.number("dose", dose_cm2, 1e10, 1e18, "cm⁻²")
    x = np.linspace(0.0, max(0.4, rp + 10.0 * drp), 1201)
    kind = classify_pearson_type(g, b)
    c, info = build_profile(x, dose, rp, drp, g, b)
    gauss, peak = gaussian_profile(x, dose, rp, drp), float(np.max(c))
    y_lo, y_hi = _decades(max(peak, float(gauss.max())), peak / 1e4)
    deep = max(float(x[np.nonzero(q > y_lo)[0][-1]]) for q in (c, gauss))
    return {"title": f"Pearson profile, type {kind}", "plots": [
                vk.plot(f"Profile with skewness {vk.num(g, 2, True)} and kurtosis {vk.num(b, 2)}", vk.axis(DEPTH, 0, _nice(deep * 1e3)),
                        vk.axis(CONC, y_lo, y_hi, "log"), [vk.line(x[::4] * 1e3, gauss[::4], "faint", "Gaussian, same range and straggle"),
                                                           vk.line(x[::4] * 1e3, c[::4], "model", f"Pearson type {kind}")])],
            "result": {"value": str(kind), "unit": "Pearson type", "label": "Result"},
            "tables": [vk.rows("Result", ("Peak", vk.sci(peak), "cm⁻³"), ("Gaussian peak", vk.sci(float(gauss.max())), "cm⁻³"),
                               ("Model used", str(info.get("model", "pearson")), ""))],
            "validity": ["Moments that no single-peaked profile can have are refused."],
            "sources": ["Pearson distributions as used for implants: see PROVENANCE.md, section on profiles."]}


# ------------------------------------------------------------------------------------------------------ mask edge
@view
def mask_edge(species="phosphorus", energy_kev=50.0, dose_cm2=1e15, lateral_source="gibbons1975", opening_nm=0.0, z_over_rp=1.0):
    """The implant in two dimensions at an opaque mask edge (opening 0) or through a window of that width."""
    sp, e = vk.choice("species", species, SPECIES), float(energy_kev)
    src = vk.choice("lateral source", lateral_source, LATERAL_SOURCES)
    dose, half = vk.number("dose", dose_cm2, 1e10, 1e18, "cm⁻²"), vk.number("opening", opening_nm, 0, 5000, "nm") * 0.5e-3
    rp, drp = range_statistics(sp, e)
    y = np.linspace(0.0, rp + 5.0 * drp, 121)
    lat = lateral_parameter(src, sp, e, z_over_rp=float(z_over_rp) if src == "hobler1987" else None)
    reach = max(0.1, rp + 5.0 * drp)
    xl = np.linspace(-half - reach, half + reach, 161)
    c, info = masked_implant_2d(xl, gaussian_profile(y, dose, rp, drp), source=src, **({"a_um": half} if half > 0 else {}), **lat)
    rel = c / c.max()
    ser = [vk.image(xl * 1e3, y * 1e3, 1.0 + np.log10(np.maximum(rel, 1e-6)) / 6.0, "concentration, six decades from white to magenta")]
    shades = np.linspace(0.3, 1.0, 5)                                           # README Figure 6, 10⁻³ to 0.9 of the peak
    for level, role, name, f in ((0.5, "model", "half the peak", shades[3]), (1e-1, "c1", "10⁻¹", shades[2]),
                                 (1e-2, "c2", "10⁻²", shades[1]), (1e-3, "c3", "10⁻³", shades[0])):
        a, b = _contour(xl, y, rel, level)
        ser.append(vk.line(a * 1e3, b * 1e3, role, name, color=vk.ramp(f)))
    sig = info["sigma_x_um"]
    row = rel[int(np.argmin(np.abs(y - rp)))]
    lateral = vk.plot(f"Across the edge at the depth of the peak, {vk.num(rp * 1e3, 0)} nm", vk.axis("Lateral position (nm)", xl[0] * 1e3, xl[-1] * 1e3),
                      vk.axis("*C* / *C*_{peak}", 1e-6, 2, "log"), [vk.line(xl * 1e3, np.maximum(row, 1e-12), "model", "This package")], size="sub",
                      vlines=[{"at": -half * 1e3, "label": "mask edge"}] + ([{"at": half * 1e3, "label": ""}] if half else []))
    where = "at a mask edge" if half == 0 else f"through a {vk.num(2e3 * half, 0)} nm opening"
    return {"title": f"Implant {where}: {_implant(sp, e, dose)}", "plots": [
                vk.plot(f"Concentration relative to the peak, {where}: {_implant(sp, e, dose)}",
                        vk.axis("Lateral position (nm)", xl[0] * 1e3, xl[-1] * 1e3), {**vk.axis(DEPTH, 0, float(y[-1]) * 1e3), "reverse": True}, ser,
                        vlines=[{"at": -half * 1e3, "label": ""}] + ([{"at": half * 1e3, "label": ""}] if half else []),
                        note="The mask covers everything left of 0 nm." if half == 0 else "The mask covers both sides; the window lies between the dashed lines."),
                lateral],
            "result": {"value": vk.num(sig * 1e3, 1), "unit": "nm lateral straggle", "label": "Result"},
            "tables": [vk.rows("Result", ("*R*_{p}", vk.num(rp * 1e3, 1), "nm"), ("Δ*R*_{p}", vk.num(drp * 1e3, 1), "nm"),
                               ("Lateral / vertical", vk.num(sig / drp, 2), ""))],
            "notes": list(info.get("warnings", [])),
            "validity": [f"Lateral table status: {info['status']}. The mask is perfectly opaque and vertical."],
            "sources": ["Lateral straggle: " + {"gibbons1975": "Gibbons, Johnson and Mylroie 1975.", "furukawa1972": "Furukawa, Matsumura and Ishiwara, Jpn. J. Appl. Phys. 11 (1972) 134.",
                        "hobler1987": "Hobler, Langer and Selberherr, Solid-State Electron. 30 (1987) 445."}[src], f"Depth profile: {ICF}, Table 8.1."]}


def _contour(x, y, rel, level):
    """The contour of a field that is single-peaked along y and flat or falling toward the ends of x: its shallow side
    right to left, then its deep side back, closed at the right only where the field falls below the level there."""
    up, down = np.full(x.size, np.nan), np.full(x.size, np.nan)
    for i in range(x.size):
        c = rel[:, i]
        k = np.nonzero(c >= level)[0]
        if not k.size:
            continue
        a, b = k[0], k[-1]
        up[i] = np.nan if a == 0 else np.interp(level, [c[a - 1], c[a]], [y[a - 1], y[a]])
        down[i] = np.nan if b == y.size - 1 else np.interp(level, [c[b + 1], c[b]], [y[b + 1], y[b]])
    inside = np.nonzero(np.isfinite(down) | np.isfinite(up))[0]
    if not inside.size:
        return np.empty(0), np.empty(0)
    k = slice(inside[0], inside[-1] + 1)
    a, b = np.r_[x[k][::-1], x[k]], np.r_[up[k][::-1], down[k]]
    return (a, b) if inside[-1] == x.size - 1 else (np.r_[a, x[inside[-1]]], np.r_[b, up[inside[-1]]])


# ---------------------------------------------------------------------------------------------------- diffusivity
SET_ROLE = {"icf": "model", "fair1981": "c1", "fahey1989_suprem": "c2", "haddara2000": "c3"}
SET_SOURCE = {"icf": ICF, "fair1981": "Fair 1981, Tables 7.2 and 7.3", "fahey1989_suprem": "Fahey, Griffin and Plummer 1989, Table IV",
              "haddara2000": "Haddara et al., Appl. Phys. Lett. 77 (2000) 1976"}


@view
def diffusivity(species="boron", temp_c=1000.0):
    """Intrinsic diffusivity of one dopant from every named set that has it, each over its own range."""
    sp, temp = vk.choice("species", species, SPECIES), vk.number("temperature", temp_c, 700, 1250, "°C")
    t = np.linspace(800.0, 1200.0, 81)
    ser, body, refused, used, base = [], [], [], [], None
    for name, s in DIFFUSIVITY_SETS.items():
        if sp not in s.components:
            continue
        lo, hi = s.temp_range_c.get(sp, (t[0], t[-1]))
        tt = t[(t >= lo) & (t <= hi)]
        ser.append(vk.line(tt, [intrinsic_diffusivity(sp, v, set=name) for v in tt], SET_ROLE.get(name, "c5"), name))
        used.append(name)
        try:
            d = float(intrinsic_diffusivity(sp, temp, set=name))
        except ValueError as exc:
            refused.append(f"{name}: {exc}")
            body.append([name, "refused", "n/a"])
            continue
        base = d if name == DEFAULT_DIFFUSIVITY_SET else base
        ser.append(vk.points([temp], [d], SET_ROLE.get(name, "c5")))
        body.append([name, vk.sci(d), d])
    for r in body:
        if not isinstance(r[2], str):
            r[2] = vk.num(r[2] / base, 2) if base else "n/a"
    ys = [v for q in ser for v in q["y"] if v]
    y_lo, y_hi = 10.0 ** math.floor(math.log10(min(ys))), 10.0 ** math.ceil(math.log10(max(ys)))
    d0 = intrinsic_diffusivity(sp, temp) if base else math.nan
    return {"title": f"Intrinsic diffusivity of {sp}", "plots": [
                vk.plot(f"Intrinsic diffusivity of {sp} from each parameter set", vk.axis("Temperature (°C)", 780, 1220), vk.axis("Diffusivity (cm²/s)", y_lo, y_hi, "log"),
                        ser, vlines=[{"at": temp, "label": f"{temp:g} °C"}] if 780 <= temp <= 1220 else [], note="Each set is drawn over its own range only. Sets are never mixed.")],
            "result": {"value": vk.sci(d0) if base else "n/a", "unit": f"cm²/s, set {DEFAULT_DIFFUSIVITY_SET}", "label": "Result"},
            "tables": [vk.grid(f"At {temp:g} °C", ["Set", "cm²/s", "/ icf"], body)],
            "validity": refused or ["Lightly doped silicon in an inert gas. High doping and point defects change these values."],
            "sources": [f"{n}: {SET_SOURCE.get(n, 'see PROVENANCE.md')}." for n in used]}


# ------------------------------------------------------------------------------------------- two anneals (TED)
@view
def two_anneals(species="boron", energy_kev=10.0, dose_cm2=5e13, temp_c=800.0, time_s=120.0, compare_temp_c=1000.0, compare_time_s=10.0):
    """One implant after two anneals with transient enhanced diffusion. With the starting values the colder, longer
    anneal moves boron further (ICF figure 8.35)."""
    sp, e, dose = vk.choice("species", species, SPECIES), float(energy_kev), vk.number("dose", dose_cm2, 1e10, 1e18, "cm⁻²")
    level, runs = 1e17, []
    for tc, ts in ((float(temp_c), float(time_s)), (float(compare_temp_c), float(compare_time_s))):
        ts = vk.number("time", ts, 0.1, 1e6, "s")
        x, c0, c, dt, info, rp, drp = _anneal(sp, e, dose, tc, ts, True, level / 100.0)
        runs.append((tc, ts, x, c0, c, dt, info, _crossing(x, c, level) * 1e3))
    peak = max(float(r[3].max()) for r in runs)
    y_lo, y_hi = _decades(peak, max(peak / 1e4, 1e14))
    deep = max(float(r[2][np.nonzero(r[4] > y_lo)[0][-1]]) for r in runs) * 1e3
    top = _nice(deep)
    first = runs[0]
    ser = [vk.line(first[2] * 1e3, first[3], "faint", "As implanted")]
    ser += [vk.line(r[2][::2] * 1e3, r[4][::2], role, f"{r[0]:g} °C, {_duration(r[1])}") for r, role in zip(runs, ("model", "c1"))]
    limit = first[6].get("amorphization_dose_cm2")
    return {"title": f"Two anneals of one implant: {_implant(sp, e, dose)}", "plots": [
                vk.plot(f"One implant after two anneals: {_implant(sp, e, dose)}", vk.axis(DEPTH, 0, top), vk.axis(CONC, y_lo, y_hi, "log"), ser,
                        hlines=[{"at": level, "label": "10¹⁷ cm⁻³"}] if level > y_lo else [])],
            "result": {"value": vk.num(runs[0][7] - runs[1][7], 0, True), "unit": "nm, first minus second", "label": "Depth at 10¹⁷ cm⁻³"},
            "tables": [vk.grid("Compared", ["", f"{runs[0][0]:g} °C", f"{runs[1][0]:g} °C"], [
                ["Time", *(_duration(r[1]) for r in runs)], ["Depth, nm", *(vk.num(r[7], 0) for r in runs)],
                ["Total *Dt*, cm²", *(vk.sci(r[5], 2) for r in runs)],
                ["Enhanced part, %", *(vk.num(100 * r[6]["dt_enhanced_cm2"] / r[5], 0) for r in runs)],
                ["Supersaturation", *(vk.sig(float(supersaturation(r[0]))) for r in runs)]])],
            "validity": ["Uniform enhancement for a fixed time (box model). No boron clustering, so it overstates the effect at high dose."]
            + ([f"This dose reaches amorphization ({vk.sci(limit, 2)} cm⁻² at 100 keV), outside the model."] if limit is not None and dose >= limit else []),
            "sources": [f"Enhancement: {ICF}, eqs 8.43 and 8.47. Diffusivity: set {DEFAULT_DIFFUSIVITY_SET}."]}


# --------------------------------------------------------------------------------------------- drive-in and solver
@view
def drive_in(surface_cm3=4e17, dt_cm2=3.7e-9, background_cm3=1e15, mobility_set=DEFAULT_MOBILITY_MODEL):
    """A boron drive-in Gaussian of given surface concentration and Dt into an n-type background."""
    vk.choice("mobility model", mobility_set, MOBILITY_MODELS)
    cs, dt = vk.number("surface concentration", surface_cm3, 1e13, 1e21, "cm⁻³"), vk.number("Dt", dt_cm2, 1e-14, 1e-5, "cm²")
    cb = vk.number("background", background_cm3, 1e12, 1e20, "cm⁻³")
    if cs <= cb:
        raise ValueError("the surface concentration must exceed the background, or there is no junction")
    q = cs * math.sqrt(math.pi * dt)
    x_max = 2.0 * math.sqrt(4.0 * dt * math.log(max(cs / cb, 2.0))) * 1e4 + 0.5
    x = np.linspace(0.0, x_max, 20001)
    c = gaussian_drivein_profile(x, q, dt)
    xj = float(junction_depth_on_grid(x, c, cb))
    rs = float(sheet_resistance_ohm_sq(x, c, cb, mobility_model("boron", mobility_set)))
    other = next(m for m in MOBILITY_MODELS if m != mobility_set)
    rs2 = float(sheet_resistance_ohm_sq(x, c, cb, mobility_model("boron", other)))
    y_lo, y_hi = _decades(cs, cb / 10.0)
    n = np.geomspace(1e14, CT_VALID_MAX_CM3, 121)
    names = {"caughey_thomas1967": "Caughey and Thomas 1967", "masetti1983": "Masetti et al. 1983"}
    k = slice(None, None, 80)
    return {"title": "Boron drive-in, junction and sheet resistance", "plots": [
                vk.plot("Boron after a drive-in", vk.axis("Depth (µm)", 0, _nice(xj * 1.4)), vk.axis(CONC, y_lo, y_hi, "log"), [vk.line(x[k], c[k], "model", "Boron")],
                        hlines=[{"at": cb, "label": f"background {vk.power(cb)} cm⁻³"}], mark={"x": xj, "y": cb, "text": f"*x*_{{j}} = {vk.num(xj, 2)} µm"}),
                vk.plot("Hole mobility against doping", vk.axis("Doping (cm⁻³)", 1e14, 1e20, "log"), vk.axis("Mobility (cm²/V s)", 0, 520),
                        [vk.line(n, mobility("boron", n, model=other).mu_cm2Vs, "faint", names[other]), vk.line(n, mobility("boron", n, model=mobility_set).mu_cm2Vs, "model", names[mobility_set] + ", used")],
                        size="sub", vlines=[{"at": cs, "label": "surface"}] if 1e14 <= cs <= 1e20 else [])],
            "result": {"value": vk.sig(rs), "unit": "Ω/sq sheet resistance", "label": "Result"},
            "tables": [vk.rows("Result", ("Junction depth", vk.num(xj, 2), "µm"), ("Dose", vk.sci(q), "cm⁻²"), ("With the other model", vk.sig(rs2), "Ω/sq"))],
            "validity": ["The starting values are the well example of ICF chapter 7, whose printed answer is 900 Ω/sq."],
            "sources": [f"Sheet resistance: {ICF}, eq 7.4. Mobility: {names[mobility_set]}."]}


@functools.lru_cache(maxsize=8)
def _box_reference(d, t):
    grid = Grid.uniform(-0.5, 0.5, 200)
    c0 = np.where(np.abs(grid.centres_um) < 0.1, 1.0, 0.0)
    return grid, c0, diffuse_fvm(grid, c0, d, t, REFERENCE_STEPS)[0]


@view
def solver(n_steps=4, startup="none", d_um2_s=1.0, time_ms=1.0):
    """Crank-Nicolson on a sharp box with few large steps, with and without a damped start-up."""
    vk.choice("start-up", startup, tuple(STARTUP_HALF_STEPS))
    n = int(vk.number("steps", n_steps, 1, 1024))
    d, t = vk.number("diffusivity", d_um2_s, 1e-3, 100, "µm²/s") * UM2_TO_CM2, vk.number("time", time_ms, 1e-3, 100, "ms") * 1e-3
    grid, c0, best = _box_reference(d, t)
    c, _ = diffuse_fvm(grid, c0, d, t, n, startup=startup)
    xc = grid.centres_um
    steps = np.unique(np.geomspace(4, 256, 9).astype(int))
    err = {m: [float(np.max(np.abs(diffuse_fvm(grid, c0, d, t, int(k), startup=m)[0] - best))) for k in steps] for m in ("none", "rannacher2", "giles4")}
    ys = [v for r in err.values() for v in r if v > 0]
    r = d * 1e8 * (t / n) / (grid.widths_um[0] ** 2)
    keep = np.abs(xc) <= 0.3
    lo = min(-0.1, float(c.min()) * 1.1)
    return {"title": "Solver start-up on a sharp box", "plots": [
                vk.plot(f"A sharp box after {n} time steps", vk.axis("Position (µm)", -0.3, 0.3), vk.axis("*C* / *C*_{0}", lo, max(1.1, float(c.max()) * HEADROOM)),
                        [vk.line(xc[keep], c0[keep], "faint", "Start"), vk.line(xc[keep], best[keep], "reference", f"Reference, {REFERENCE_STEPS} steps"),
                         vk.line(xc[keep], c[keep], "model", f"{startup}, {n} steps")], hlines=[{"at": 0.0}]),
                vk.plot("Largest error against the number of steps", vk.axis("Time steps", 4, 256, "log"),
                        vk.axis("Error", 10.0 ** math.floor(math.log10(min(ys))), 10.0 ** math.ceil(math.log10(max(ys))), "log"),
                        [vk.line(steps, err["none"], "c1", "none"), vk.line(steps, err["rannacher2"], "c2", "rannacher2"), vk.line(steps, err["giles4"], "model", "giles4")],
                        size="sub", vlines=[{"at": n, "label": f"{n} steps"}] if 4 <= n <= 256 else [])],
            "result": {"value": vk.sig(float(np.max(np.abs(c - best))), 2), "unit": "largest error in *C*/*C*_{0}", "label": "Result"},
            "tables": [vk.rows("Result", ("Lowest *C*/*C*_{0}", vk.num(float(c.min()), 3, True), ""), ("*D*Δ*t*/Δ*x*²", vk.sig(r), ""))],
            "validity": ["A numerical test, not a process. A negative concentration is an artefact of the time stepping."],
            "sources": ["Damped start-up: a few backward-Euler half steps before Crank-Nicolson (see PROVENANCE.md)."]}


# ----------------------------------------------------------------------------------------------------- validation
@functools.lru_cache(maxsize=2)
def _suprem_case(case):
    """(x, as-implanted, package, SUPREM on the same depths, xj package nm, xj SUPREM nm, supersaturation) at 1000 C."""
    x0, c0 = (np.asarray(v) for v in ref.suprem4gs_profile("b30_as_implanted"))
    x = np.linspace(0.0, 3.0, 3001)
    cu = np.interp(x, x0, c0, right=0.0)
    rp = range_statistics("boron", 30.0)[0] * 1e-4
    s = None
    if case == "inert":
        c, _ = anneal_with_ted(x, cu, "boron", 1000.0, 1800.0, rp, 1e14)
        xs, cs = ref.suprem4gs_profile("inert30_twodim_damage")
        surface = 0.0
    else:
        s = float(ref.oed_handoff()["value"])
        c, _ = anneal_with_ted(x, cu, "boron", 1000.0, 3600.0, rp, 1e14, supersaturation_override=s, supersaturation_duration_s=3600.0,
                               vacancy_model="steady_state")
        xs, cs = ref.suprem4gs_profile("dry60_twodim")
        repeated = np.nonzero(np.diff(np.asarray(xs)) == 0)[0]             # the oxide interface is a doubled node
        surface = float(np.asarray(xs)[repeated[0]]) if repeated.size else 0.0
    xs, cs = np.asarray(xs), np.asarray(cs)
    k = xs > surface if surface else xs >= 0
    sup = np.where(x >= surface, np.exp(np.interp(x, xs[k], np.log(np.maximum(cs[k], 1e3)))), np.nan)
    return x, cu, c, sup, _junction_um(x, c) * 1e3, _junction_um(xs[k], cs[k]) * 1e3, s, surface * 1e3


@view
def validation(dataset="hofker-Rp", range_model="icf"):
    """Deviation from measured boron ranges and profiles, a comparison with SUPREM-IV.GS, and one set in detail."""
    vk.choice("dataset", dataset, DATASETS)
    vk.choice("range model", range_model, RANGE_MODELS)
    h, sup = ref.hofker1975_moments(), ref.suprem4gs_moments("boron")
    es = sorted(h)
    keys = {"Rp": ("Rp_um", 1e3, "Projected range *R*_{p}"), "dRp": ("dRp_um", 1e3, "Straggle Δ*R*_{p}"), "skewness": ("skewness", 1.0, "Skewness")}

    def model(e):
        return (*range_statistics("boron", float(e)), 0.0) if range_model == "icf" else gibbons_moments("boron", float(e))[:3]
    pack = {q: np.array([model(e)[i] for e in es]) * keys[q][1] for i, q in enumerate(keys)}
    meas = {q: np.array([h[e][keys[q][0]] for e in es]) * keys[q][1] for q in keys}
    supr = {q: np.array([sup[e][keys[q][0]] for e in es]) * keys[q][1] for q in keys}
    dev = {q: 100.0 * (pack[q] / meas[q] - 1.0) for q in keys}
    sdev = {q: 100.0 * (supr[q] / meas[q] - 1.0) for q in keys}
    hof = [(f"hofker-{q}", [n, len(es), vk.num(vk.median_abs(dev[q])), vk.num(vk.median_abs(sdev[q])), vk.num(vk.largest(dev[q]), 1, True)])
           for q, n in (("Rp", "Range *R*_{p}"), ("dRp", "Straggle Δ*R*_{p}"), ("skewness", "Skewness"))]
    xm, cm = (np.asarray(v) for v in ref.nist_srm2137())
    xs, cs = (np.asarray(v) for v in ref.suprem4gs_profile("nist_b50_as_implanted"))
    x = np.linspace(0.0, 0.6, 6001)
    m50 = gibbons_moments("boron", 50.0)
    c50 = gaussian_profile(x, 1e15, *range_statistics("boron", 50.0)) if range_model == "icf" else build_profile(x, 1e15, *m50[:4], model="pearson")[0]
    nm, np_, ns = (_span_moments(a, b) for a, b in ((xm, cm), (x, c50), (xs, cs)))
    nist = [(k, [n, vk.num(nm[i] * 1e3, 1), vk.num(100 * (np_[i] / nm[i] - 1), 1, True), vk.num(100 * (ns[i] / nm[i] - 1), 1, True)])
            for i, (k, n) in enumerate((("nist-Rp", "Range *R*_{p}"), ("nist-dRp", "Straggle Δ*R*_{p}")))]
    code = []
    for case, name in (("inert", "Inert, 30 min"), ("oxygen", "Dry O₂, 60 min")):
        q = _suprem_case(case)
        code.append((f"suprem-{case}", [name, vk.num(q[4], 0), vk.num(q[5], 0), vk.num(100 * (q[4] / q[5] - 1), 1, True)]))
    out = {"lead": {"title": "Comparison with measurements", "text": "Boron measured by SIMS. Deviation from the measurement in percent."},
           "datasets": [vk.dataset_table("Hofker 1975, 30 to 200 keV: median and worst", ["Quantity", "*n*", "Package", "SUPREM", "Worst"], hof),
                        vk.dataset_table("NIST SRM 2137, 50 keV, 10¹⁵ cm⁻²: deviation", ["Quantity", "NIST, nm", "Package", "SUPREM"], nist),
                        vk.dataset_table("Another code: junction after boron 30 keV, 1000 °C", ["Anneal", "Package, nm", "SUPREM, nm", "Diff., %"], code)],
           "selected": dataset,
           "caveats": ["Agreement with SUPREM-IV.GS is not validation. Its two junctions sit at 10¹⁵ cm⁻³.",
                       "The Gaussian of Table 8.1 has no skewness, so that row is −100 % by construction."] if range_model == "icf" else
                      ["Agreement with SUPREM-IV.GS is not validation. Its two junctions sit at 10¹⁵ cm⁻³.", "The anneal rows do not depend on the range model."]}
    kind, q = dataset.split("-")
    label = "This package"
    if kind == "hofker":
        key, f, name = keys[q]
        e = np.geomspace(10, 200, 50)
        i = list(keys).index(q)
        k = [v for v in sorted(sup) if 10 <= v <= 200]
        y = np.array([model(v)[i] for v in e]) * f
        hi = max(float(meas[q].max()), float(y.max()), max(sup[v][key] for v in k) * f)
        lo = min(0.0, float(meas[q].min()), float(y.min()), min(sup[v][key] for v in k) * f)
        ay = vk.axis("Skewness", math.floor(lo * 2) / 2, 1.0) if q == "skewness" else vk.axis("Range (nm)" if q == "Rp" else "Straggle (nm)", 0, _nice(hi * HEADROOM))
        digits = 2 if q == "skewness" else 1
        unit = "" if q == "skewness" else " (nm)"
        rows = [[f"{v}", vk.num(meas[q][j], digits), vk.num(pack[q][j], digits), vk.num(dev[q][j], 1, True), vk.num(supr[q][j], digits), vk.num(sdev[q][j], 1, True)] for j, v in enumerate(es)]
        out.update(title=f"{name} of boron, Hofker 1975", subtitle="SIMS in amorphous silicon, converted to crystalline density (factor 1.04).",
                   plots=[vk.plot(f"{name} of boron, Hofker 1975", vk.axis("Energy (keV)", 10, 200, "log"), ay,
                                  [vk.line(e, y, "model", label), vk.line(k, [sup[v][key] * f for v in k], "suprem", SUPREM), vk.points(es, meas[q], "measured", "Measured")])],
                   points=vk.grid("Point by point", ["Energy (keV)", "Measured" + unit, "Package" + unit, "Dev. (%)", "SUPREM" + unit, "Dev. (%)"], rows))
    elif kind == "nist":
        pk, sk = np.interp(xm, x, c50), np.exp(np.interp(xm, xs, np.log(np.maximum(cs, 1e3))))
        j = slice(None, None, 4)
        rows = [[vk.num(a * 1e3, 0), vk.sci(b), vk.sci(c), _big(c / b), vk.sci(d), _big(d / b)] for a, b, c, d in zip(xm[j], cm[j], pk[j], sk[j])]
        out.update(title="Boron profile, NIST SRM 2137", subtitle="¹⁰B, 50 keV, noncertified SIMS table of the 2010 certificate. *R*_{p} and Δ*R*_{p} are taken over "
                   f"{NIST_SPAN_UM[0] * 1e3:.0f} to {NIST_SPAN_UM[1] * 1e3:.0f} nm for every curve.",
                   plots=[vk.plot("Boron profile, NIST SRM 2137", vk.axis(DEPTH, 0, 400), vk.axis(CONC, 1e16, 1e21, "log"),
                                  [vk.line(x[:4001:16] * 1e3, c50[:4001:16], "model", label), vk.line(xs * 1e3, cs, "suprem", SUPREM), vk.points(xm * 1e3, cm, "measured", "Measured")])],
                   points=vk.grid("Point by point, every fourth of 61 points", ["Depth (nm)", "SIMS (cm⁻³)", "Package (cm⁻³)", "Ratio", "SUPREM (cm⁻³)", "Ratio"], rows))
    else:
        xx, cu, c, s, xj, xjs, S, surface = _suprem_case(q)
        j = slice(0, 1501, 6)
        rows = []
        for v in range(0, 1500, 100):
            i = v
            if c[i] < 1e14:
                break
            rows.append([f"{v}", _floor(cu[i]), _floor(c[i]), "in oxide" if np.isnan(s[i]) else _floor(s[i]), "n/a" if np.isnan(s[i]) or s[i] < 1e14 else vk.num(c[i] / s[i], 2)])
        ox = q == "oxygen"
        out.update(title="Boron 30 keV, 10¹⁴ cm⁻², after 1000 °C " + ("dry O₂, 60 min" if ox else "inert, 30 min"),
                   subtitle=(f"Oxidation-enhanced diffusion. This package takes a supersaturation of {S:.2f} from the oxidation package; SUPREM-IV.GS solves its own point "
                             f"defects. Its curve starts at the silicon surface, {surface:.0f} nm down.") if ox else "Both start from the SUPREM-IV.GS as-implanted profile.",
                   plots=[vk.plot("Boron after the anneal", vk.axis(DEPTH, 0, 1500), vk.axis(CONC, 1e14, 1e20, "log"),
                                  [vk.line(xx[j] * 1e3, np.maximum(cu[j], 1e3), "faint", "As implanted"), vk.line(xx[j] * 1e3, c[j], "model", label), vk.line(xx[j] * 1e3, s[j], "suprem", SUPREM)],
                                  hlines=[{"at": JUNCTION_BACKGROUND_CM3, "label": "junction at 10¹⁵ cm⁻³"}])],
                   points=vk.grid("Values, every 100 nm (cm⁻³)", ["Depth (nm)", "As implanted", "Package", SUPREM, "Ratio"], rows))
    out["sources"] = [f"Data: {HOFKER}; NIST SRM 2137 certificate (2010)."]
    return out


def _big(ratio):
    return vk.num(ratio, 2) if ratio < 100 else vk.sci(ratio, 2)


def _floor(v):
    return "< 10¹⁴" if v < 1e14 else vk.sci(v)


VIEWS = ("implant_and_anneal", "as_implanted", "moments_to_shape", "mask_edge", "diffusivity", "two_anneals", "drive_in", "solver", "validation")
