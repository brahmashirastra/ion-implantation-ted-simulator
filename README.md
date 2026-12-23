# Ion implantation, diffusion and TED in silicon (`implant-diffusion-sim`)

Python package for the implant stage of silicon processing: as-implanted dopant profiles, lateral spread at mask
edges, implant damage, diffusion during anneals, transient enhanced diffusion (TED), segregation at Si/SiO₂ and the
sheet resistance of the finished layer. Each model is a named parameter set from one source (Gibbons range tables,
Ashworth's Pearson criteria, Hobler, Fair, Fahey, Haddara, Stolk, Caughey and Thomas, Masetti, and the closed forms
of Plummer and Griffin's *Integrated Circuit Fabrication*, ICF). Inputs outside a source's printed range are
refused, not extrapolated. Results are compared with SIMS measurements (Hofker 1975, NIST SRM 2137) and with
SUPREM-IV.GS. The package is the implant stage of a three-repository suite (oxidation, implant, device).

<p align="center"><img src="docs/figures/demo_ted_inversion.gif" width="71%" alt="TED inversion: the colder anneal moves boron further"></p>

Boron, 10 keV, $`5\times10^{13}~\mathrm{cm^{-2}}`$, annealed at 1000 °C and at 800 °C for times with equal ordinary
$`Dt`$. Implant damage holds a larger interstitial supersaturation at the lower temperature, so the colder anneal moves
the boron further (ICF figure 8.35). Sets: diffusivity `icf`, TED `icf`.

**Live demo:** [brahmashirastra.github.io/ion-implantation-ted-simulator](https://brahmashirastra.github.io/ion-implantation-ted-simulator/).
Pyodide runs this package in the page. Each tab calls one function of `implant_diffusion.views`; the Validation tab sets every
published measurement beside the package, point by point.

<p align="center"><img src="docs/figures/live_page.png" width="100%" alt="The live page: conditions, plot, deviation from measurements and results"></p>

**Suite:** [oxidation](https://github.com/brahmashirastra/deal-grove-thermal-oxidation) ·
implant (this repository) · [device](https://github.com/brahmashirastra/drift-diffusion-tcad).

## Install

```bash
pip install git+https://github.com/brahmashirastra/ion-implantation-ted-simulator
```

Python 3.10-3.13; installs numpy, scipy, pyyaml and pint. Extras: `[plot]` (matplotlib), `[export]` (h5py, for
`structure.h5`), `[interactive]` (matplotlib, ipywidgets, for `examples/notebooks/`). From a checkout,
`pip install -e ".[dev]"` adds pytest, ruff and sympy.

## Quick start

Implant boron, then anneal hot and short, then cold and long:

```python
import numpy as np
from implant_diffusion.range_tables import build_implant_profile
from implant_diffusion.ted_anneal import anneal_with_ted

x = np.linspace(0.0, 0.4, 801)                       # depth, um
c0, info = build_implant_profile(x, "boron", 10.0, 5e13)
for temp_c, time_s in ((1000.0, 10.0), (800.0, 120.0)):
    c, ted = anneal_with_ted(x, c0, "boron", temp_c, time_s, info["Rp_um"] * 1e-4, 5e13)
    deepest = x[np.nonzero(c >= 1e17)[0][-1]] * 1e3
    print(f"{temp_c:.0f} C, {time_s:.0f} s: S = {ted['S']:.0f}, C > 1e17 down to {deepest:.0f} nm")
```

```text
1000 C, 10 s: S = 629, C > 1e17 down to 135 nm
800 C, 120 s: S = 4750, C > 1e17 down to 192 nm
```

Every model takes a named set; a set used outside its range is refused:

```python
from implant_diffusion.diffusivity import intrinsic_diffusivity
from implant_diffusion.range_tables import range_statistics

for s in ("icf", "fair1981", "fahey1989_suprem", "haddara2000"):
    print(f"{s:<17} {intrinsic_diffusivity('boron', 1000.0, set=s):.3g} cm^2/s")

for call in (lambda: intrinsic_diffusivity("boron", 1100.0, set="haddara2000"),
             lambda: range_statistics("boron", 5.0)):
    try:
        call()
    except ValueError as e:
        print("refused:", e)
```

```text
icf               1.4e-14 cm^2/s
fair1981          1.6e-14 cm^2/s
fahey1989_suprem  1.77e-14 cm^2/s
haddara2000       1.13e-14 cm^2/s
refused: set 'haddara2000' covers boron from 850 to 1000 C only; 1100 C is refused (no extrapolation)
refused: boron: 5.0 keV is outside the valid range table span.
```

Write the hand-off file for the device repository and draw a figure:

```python
import numpy as np
from implant_diffusion import interactive
from implant_diffusion.export import export_structure, structure_payload
from implant_diffusion.range_tables import build_implant_profile
from implant_diffusion.ted_anneal import anneal_with_ted

x = np.linspace(0.0, 0.4, 801)
c0, info = build_implant_profile(x, "boron", 10.0, 5e13)
c, ted = anneal_with_ted(x, c0, "boron", 1000.0, 10.0, info["Rp_um"] * 1e-4, 5e13)
res = {"x_um": x, "species": {"boron": c}, "ted": ted,
       "background": {"type": "n", "concentration_cm3": 1e15},
       "implants": {"boron": dict(info, dose_cm2=5e13)},
       "parameter_sets": {"diffusivity": "icf", "mobility": "caughey_thomas1967"}}
arrays, sidecar = structure_payload(res)        # every check of the file contract; no h5py needed
print(sidecar["schema_version"], sorted(arrays))
export_structure(res, "structure")              # structure.h5 + structure.json; needs [export]
interactive.ted_anneal().savefig("ted.png")     # needs [plot]
```

```text
1.0 ['/fields/boron', '/fields/net_doping', '/layers/oxide_thickness', '/layers/x_original_surface', '/mesh/x']
```

Units: depth in µm, time in s, concentration in $`\mathrm{cm^{-3}}`$, dose in $`\mathrm{cm^{-2}}`$, energy in keV.

## Models

[`docs/models.md`](docs/models.md) lists every module, the printed numbers it reproduces, its scope and its limits.
[`docs/parameter_sets.md`](docs/parameter_sets.md) lists every named set with source and range.
`scripts/make_figures.py` draws every figure (PNG, and PDF in `docs/figures/pdf/`); `scripts/make_demos.py` the GIFs.

### Implant profiles

Two-moment Gaussian (ICF eq 8.9):

```math
C(x) = \frac{Q}{\sqrt{2\pi}\thinspace \Delta R_p}\exp\left[-\frac{(x - R_p)^2}{2\thinspace \Delta R_p^2}\right]
```

with dose $`Q`$, projected range $`R_p`$ and straggle $`\Delta R_p`$. Four-moment profiles add skewness $`\gamma`$ and
kurtosis $`\beta`$: the Pearson type follows the Ashworth, Oven and Mundin criteria; three Gibbons moments build a
joined half-Gaussian or an Edgeworth series. Local TRIM runs cover energies below 10 keV.

| set or builder | source | range | default |
|---|---|---|---|
| Table 8.1 (`build_implant_profile`) | ICF Table 8.1 | B, P, As, Sb; 10-200 keV | yes |
| Gibbons moments (`build_implant_profile_gibbons`, `_joined`, `_edgeworth`) | Gibbons, Johnson and Mylroie | 10-1000 keV; $`\lvert\gamma\rvert \le 1.20`$ | |
| Pearson by type (`build_profile`) | Ashworth, Oven and Mundin | bell-shaped region only | |
| local TRIM runs (`trim_range_statistics`) | SRIM-2008, run locally | B 0.5-5 keV, P and As 1-10 keV | |

<p align="center"><img src="docs/figures/fig01_implant_profiles.png" width="49%" alt="Four species at 100 keV"></p>

**Figure 1.** Gaussian profiles at 100 keV, $`10^{15}~\mathrm{cm^{-2}}`$, from ICF Table 8.1 (set `icf_table_8_1`).
$`R_p`$ / $`\Delta R_p`$ in nm: B 296/86, P 127/46, Sb 77/28, As 69/26. Table 8.1 puts Sb deeper than As; Gibbons gives
Sb 46 nm and Hobler 52 nm, and an Sb $`x_j`$ moves up to 81 % between tables (open conflict C-59, PROVENANCE).
[PDF](docs/figures/pdf/fig01_implant_profiles.pdf)

<p align="center"><img src="docs/figures/fig02_pearson_plane.png" width="100%" alt="Pearson classification plane"></p>

**Figure 2.** (a) The $`\gamma`$-$`\beta`$ plane as `classify_pearson_type` divides it: Type II and V regions, Type III
line, bell-shape floor (dotted) and the four Ashworth anchors (open circles); criteria from Ashworth, Oven and
Mundin 1990 eqs 10, 13, 16. (b) Type II ($`\gamma = 0`$, $`\beta = 2.5`$) and Type V ($`\gamma = 0.5`$) profiles at
$`R_p = 800`$ nm against the Gaussian of the same $`R_p`$, $`\Delta R_p`$; own-construction moments (D-8).
[PDF](docs/figures/pdf/fig02_pearson_plane.pdf)

<p align="center"><img src="docs/figures/fig03_pearson_anchors.png" width="100%" alt="Ashworth anchors"></p>

**Figure 3.** The four Ashworth anchor implants at $`10^{15}~\mathrm{cm^{-2}}`$: (a) As 100 keV, (b) B 40 keV. Each
is built through the Pearson type its moments select (solid) against the Gaussian of the same $`R_p`$, $`\Delta R_p`$
(dashed), at 45° tilt (blue) and 0° (magenta). Moments from the Ashworth, Oven and Mundin figure captions.
[PDF](docs/figures/pdf/fig03_pearson_anchors.pdf)

<p align="center"><img src="docs/figures/fig04_three_moment_paths.png" width="100%" alt="Three-moment constructions"></p>

**Figure 4.** Boron from three Gibbons moments (*Projected Range Statistics* section 4.3, eqs 4.7-4.11). (a) 40 keV,
$`\gamma = -0.617`$: joined half-Gaussian and Edgeworth both apply. (b) 90 and 100 keV: only the Edgeworth series
remains; at 200 keV $`\lvert\gamma\rvert = 1.56 > 1.20`$ and the series is refused (not drawn).
[PDF](docs/figures/pdf/fig04_three_moment_paths.pdf)

<p align="center"><img src="docs/figures/fig05_trim_measurements.png" width="100%" alt="Local TRIM runs"></p>

**Figure 5.** Local TRIM runs (SRIM-2008) below the 10 keV table floor. (a, b) Table 8.1 extrapolated by a log-log
fit to its four lowest entries, divided by the TRIM range and straggle of B, P and As: the extrapolation misses.
(c) The Gibbons kurtosis expression (Ryssel eq 11) reads 5.7 % and 7.7 % above the two measured kurtoses.
[PDF](docs/figures/pdf/fig05_trim_measurements.pdf)

### Masking and lateral straggle

Mask thickness $`x_m = R_p + m\thinspace \Delta R_p`$ and the transmitted dose
$`Q_p = \tfrac{Q}{2}\thinspace \mathrm{erfc}\left[(x_m - R_p)/(\sqrt{2}\thinspace \Delta R_p)\right]`$ (ICF eqs 8.15-8.21). At a mask
edge the two-dimensional profile is the depth profile times a lateral factor (Furukawa 1972 eq 1):

```math
C(x, y) = C_{1D}(y)\thinspace \tfrac12\thinspace \mathrm{erfc}\left(\frac{-x}{\sqrt{2}\thinspace \sigma_x}\right)
```

| set | source | range | default |
|---|---|---|---|
| `gibbons1975` | Gibbons sheets, $`\sigma_x = \Delta R_\perp/\sqrt2`$ | 20-150 keV | yes |
| `furukawa1972` | Furukawa 1972 Table I(a) | P 40-100 keV; As, B 100 keV | |
| `hobler1987` | Hobler 1987 eq 10, $`\sigma_x(z)`$ | 10-300 keV; coefficients second-hand (C-41) | |
| `placeholder` | none: a caller value, flagged in every output | | |

<p align="center"><img src="docs/figures/fig06_masking.png" width="100%" alt="Masking"></p>

**Figure 6.** (a) As through a gate mask sized by ICF eq 8.16 ($`x_m = R_p + 4.66\thinspace \Delta R_p = 107`$ nm, shaded);
transmitted dose by eq 8.19: $`2.1\times10^{13}~\mathrm{cm^{-2}}`$ at 80 keV, $`3.1\times10^{9}`$ at 50 keV. (b) P
50 keV at an opaque edge ($`x < 0`$ masked): contours of $`C/C_\mathrm{peak}`$ = 0.001, 0.01, 0.1, 0.5, 0.9; set
`gibbons1975`, $`\sigma_x = 21.5`$ nm. [PDF](docs/figures/pdf/fig06_masking.pdf)

<p align="center"><img src="docs/figures/fig07_lateral_sources.png" width="100%" alt="Lateral sources"></p>

**Figure 7.** Lateral straggle for P at 50 keV. (a) Lateral factor at a single edge, any depth: `gibbons1975`
21.5 nm, `furukawa1972` 21.2 nm (both verified in print), `hobler1987` 23.5 nm at $`z = R_p`$ (second-hand). (b)
$`\sigma_x`$ against depth; only Hobler's fit depends on depth. [PDF](docs/figures/pdf/fig07_lateral_sources.pdf)

<p align="center"><img src="docs/figures/demo_masked_anneal_2d.gif" width="71%" alt="Masked implant under anneal"></p>

The masked P implant under an inert 1000 °C anneal (set `icf`). The 2-D solution is the exact product of two 1-D
finite-volume solutions.

### Damage

Kinchin-Pease displacements $`n = E_n/(2E_d)`$ (ICF eq 8.32), stopping time $`t = R_p/\sqrt{2E/m}`$ (eq 8.33) and the
amorphization dose $`\Phi = E_{cr}/(N S_n)`$ (eq 8.34).

<p align="center"><img src="docs/figures/fig08_damage.png" width="100%" alt="Damage"></p>

**Figure 8.** (a) Amorphization dose at 100 keV by ICF eq 8.34: B $`1.6\times10^{15}`$, P $`1.3\times10^{14}`$, As
$`3.5\times10^{13}~\mathrm{cm^{-2}}`$, against the $`5\times10^{13}`$ of the section 8.9 example (dashed). Eq 8.34 has
no dynamic annealing; for boron it gives the 77 K value of Hofker 1975 (p.11); at room temperature boron needs more
than $`10^{17}~\mathrm{cm^{-2}}`$. (b) Time scales: stopping time (eq 8.33) at 10, 100, 200 keV, cascade
recombination, anneal (section 8.8). Nuclear stopping from the Gibbons sheets (B: 31.45 keV/µm at 100 keV).
[PDF](docs/figures/pdf/fig08_damage.pdf)

### Diffusion

```math
\frac{\partial C}{\partial t} = \frac{\partial}{\partial x}\left(D\thinspace \frac{\partial C}{\partial x}\right), \qquad
D = D^0 + D^-\frac{n}{n_i} + D^{=}\left(\frac{n}{n_i}\right)^2, \qquad D^k = D^k_0\thinspace e^{-E^k_a/kT}
```

(ICF eqs 7.43-7.46; p-type: $`D = D^0 + D^+ p/n_i`$). One named set at a time; sets are never mixed. Also:
predeposition and drive-in, field-enhanced diffusion, explicit and finite-volume solvers.

| set | source | range | default |
|---|---|---|---|
| `icf` | ICF Table 7.3 | Si, B, In, As, Sb, P | yes |
| `fair1981` | Fair 1981, Tables 7.2-7.3 | B, As, Sb, P | |
| `fahey1989_suprem` | Fahey 1989, Table IV | B, As, Sb, P | |
| `haddara2000` | Haddara 2000, eq 4 | B, 850-1000 °C | |

<p align="center"><img src="docs/figures/fig09_diffusivity_sets.png" width="100%" alt="Diffusivity sets"></p>

**Figure 9.** Intrinsic diffusivity by set (ICF eq 7.45, constants mode `exact`). (a) Default set `icf` (ICF
Table 7.3) for B, P, As, Sb. (b) Each other set divided by `icf`, colours as in (a): `fair1981` (Fair 1981) and
`fahey1989_suprem` (Fahey 1989 Table IV) for B, As, Sb, P; `haddara2000` (Haddara 2000 eq 4) for B over
850-1000 °C only. P and Sb agree to 0.3 %. [PDF](docs/figures/pdf/fig09_diffusivity_sets.pdf)

<p align="center"><img src="docs/figures/fig10_predep_drivein.png" width="100%" alt="Predeposition and drive-in"></p>

**Figure 10.** The ICF well-design example (eqs 7.15, 7.26, 7.27). (a) erfc predeposition, 950 °C, 5.5 s,
$`Dt = 2.3\times10^{-14}~\mathrm{cm^2}`$. (b) Gaussian drive-in, 6.8 h at 1100 °C, $`Dt = 3.7\times10^{-9}~\mathrm{cm^2}`$, to the junction (filled circle) with a $`10^{15}~\mathrm{cm^{-3}}`$ substrate.
[PDF](docs/figures/pdf/fig10_predep_drivein.pdf)

<p align="center"><img src="docs/figures/fig11_extrinsic.png" width="100%" alt="Extrinsic diffusion"></p>

**Figure 11.** Extrinsic diffusion at 1000 °C, set `icf`, conditions of ICF figures 7.18-7.19,
$`n_i = 7.14\times10^{18}~\mathrm{cm^{-3}}`$. (a) P box, 15 min, with and without the built-in field (eq 7.41).
(b) Constant surface source with $`D`$ constant, $`D \propto n/n_i`$, $`D \propto (n/n_i)^2`$ (eqs 7.43-7.44); the $`D`$
scale and time in (b) are stated stand-ins. [PDF](docs/figures/pdf/fig11_extrinsic.pdf)

### Finite-volume solver

Graded-grid Crank-Nicolson with a backward-Euler start-up; dose conserved to $`10^{-12}`$.

| start-up | source | default |
|---|---|---|
| `giles4` | four backward-Euler half-steps, giles2006 (second-hand) | yes (C-32) |
| `rannacher2` | two backward-Euler half-steps, rannacher1984 (second-hand) | |
| `none` | plain Crank-Nicolson | |

<p align="center"><img src="docs/figures/fig12_solver_startup.png" width="100%" alt="Solver start-up"></p>

**Figure 12.** A sharp box on the graded Vol I test grid (78 cells, $`D = 1`$, $`T = 0.001`$;
`tests/fvm_reference.py`). (a) After 4 steps: `none` rings, `rannacher2` and `giles4` follow the exact semi-discrete
solution. (b) Most negative value as steps of $`T/4`$ accumulate; only `none` goes negative. (c) Max-norm time error
against step count: second order with the start-ups. [PDF](docs/figures/pdf/fig12_solver_startup.pdf)

<p align="center"><img src="docs/figures/demo_solver_startup.gif" width="71%" alt="Solver start-up demo"></p>

The same box stepped with and without the start-up, against the exact semi-discrete solution.

### Transient enhanced diffusion

Implant damage leaves about one excess interstitial per implanted ion (+1 model). While {311} clusters dissolve, the
interstitial supersaturation $`S = C_I/C_I^*`$ holds at its steady value and dopants that diffuse with interstitials
move $`S`$ times faster (ICF section 8.9):

```math
S = \frac{1}{4\pi a^3 C_{I0}}\thinspace e^{-(E_b - E_F)/kT} \quad\text{(eq 8.43)}, \qquad
\tau = \frac{4\pi a^3\thinspace R_p\thinspace Q}{d_{I0}}\thinspace e^{(E_b + E_m)/kT} \quad\text{(eq 8.47)}
```

The anneal applies $`S`$ for $`\min(t, \tau)`$ (box model of ICF figure 8.47) or with the depth profile of figure
8.39. An external supersaturation, e.g. from oxidation, enters as a number with the time it acts
(`supersaturation_override`, `supersaturation_duration_s`); it runs as its own phase beside the implant transient
and the two excesses add while they overlap. An override without a duration is refused.

| set | source | default |
|---|---|---|
| `icf` | ICF eqs 8.43, 8.47 | yes (C-29) |
| `stolk1997_E311` | Stolk 1997 eq 16 | refused on evaluation: prefactor needs $`\Gamma = e^{S_f/k}`$, not held |

<p align="center"><img src="docs/figures/fig13_ted_closed_forms.png" width="100%" alt="TED closed forms"></p>

**Figure 13.** TED closed forms, set `icf`. (a) $`S = 1.22\times10^{-2}\thinspace e^{1.19~\mathrm{eV}/kT}`$ (eq 8.43) with
the model values printed by Stolk et al. (about 4000 at 800 °C, 400 at 1000 °C; open circles) and their
experimental range at 1000 °C (bar); data in `scripts/data/stolk1997_supersaturation.csv`. (b) Transient duration
(eq 8.47) for P 100 keV, $`5\times10^{13}~\mathrm{cm^{-2}}`$: 180 s at 800 °C, 0.417 s at 1000 °C.
[PDF](docs/figures/pdf/fig13_ted_closed_forms.pdf)

<p align="center"><img src="docs/figures/fig14_ted_inversion.png" width="49%" alt="TED inversion"></p>

**Figure 14.** B 10 keV, $`5\times10^{13}~\mathrm{cm^{-2}}`$, annealed 120 s at 800 °C and 10 s at 1000 °C (sets
`icf`). The colder anneal carries the $`10^{17}~\mathrm{cm^{-3}}`$ level deeper (circles), as ICF figure 8.35
states. Total $`Dt`$: $`1.16\times10^{-11}`$ and $`1.5\times10^{-12}~\mathrm{cm^2}`$.
[PDF](docs/figures/pdf/fig14_ted_inversion.pdf)

### Segregation

Flux across the Si/SiO₂ interface $`F = h\thinspace (C_\mathrm{Si}/m - C_\mathrm{ox})`$ (ICF eq 7.49), static or advancing
interface. The transport velocity $`h`$ is a caller parameter: no source here prints it.

<p align="center"><img src="docs/figures/fig15_segregation.png" width="100%" alt="Segregation"></p>

**Figure 15.** Segregation at Si/SiO₂ (ICF eqs 7.47-7.50, shape of figure 7.21; set `icf`). (a) 30 min wet
oxidation at 1000 °C from uniform $`10^{18}~\mathrm{cm^{-3}}`$: P ($`m = 10`$) piles up at the moving interface, B
($`m = 0.3`$) is drawn into the oxide. (b) Boron dose lost at a static interface against $`h`$.
[PDF](docs/figures/pdf/fig15_segregation.pdf)

### Electrical readout

Junction depth and sheet resistance (ICF eq 7.4), with mobility from a named model:

```math
R_s = \left[q\int_0^{x_j} \bigl(N(x) - N_B\bigr)\thinspace \mu\bigl(N(x)\bigr)\thinspace dx\right]^{-1}
```

| model | source | range | default |
|---|---|---|---|
| `caughey_thomas1967` | Caughey and Thomas 1967 eq 1, Table I | clamped at $`10^{20}~\mathrm{cm^{-3}}`$ | yes |
| `masetti1983` | Masetti 1983 eqs 1, 4, Table I | warns above $`10^{20}~\mathrm{cm^{-3}}`$ | |

<p align="center"><img src="docs/figures/fig16_electrical_readout.png" width="100%" alt="Electrical readout"></p>

**Figure 16.** (a) Low-field mobility, `caughey_thomas1967` (default) and `masetti1983`. (b) The well-design boron
well: 867 Ω/sq with `caughey_thomas1967`, 571 Ω/sq with `masetti1983`; ICF prints 900 Ω/sq.
[PDF](docs/figures/pdf/fig16_electrical_readout.pdf)

## Comparison with measurements and SUPREM-IV

Measured data validate; SUPREM-IV.GS (Stanford 1993, public source `cogenda/Suprem4` `eb25a07`, compiled unchanged)
is code-against-code and shows model-form spread only. Bands were fixed before each comparison unless noted. SUPREM-IV
runs: [`validation/suprem4gs/`](validation/suprem4gs/) (`run_suprem4.py` rewrites
`src/implant_diffusion/data/reference/` and reproduces every earlier SUPREM-IV number); NIST:
[`validation/nist_srm2137/`](validation/nist_srm2137/).

| comparison | kind | result |
|---|---|---|
| Hofker SIMS [18], boron 30-200 keV | measurement | Gibbons $`R_p`$ within 3.2 %, $`\Delta R_p`$ 7-10 % low; ICF Table 8.1 $`\Delta R_p`$ 8-18 % high; skewness too small in every table |
| NIST SRM 2137, boron 50 keV | measurement | $`R_p`$, $`\Delta R_p`$ inside 10 % / 20 % for ICF, Gibbons and SUPREM-IV; ICF $`\Delta R_p`$ +18 % |
| Hofker boron diffusivity [18] | measurement | `icf` 16-34 % low, `fahey1989_suprem` within 14 % (bands chosen after the data were seen) |
| SUPREM-IV default implant table | code | Gibbons boron within 4 %; ICF boron $`\Delta R_p`$ 25-32 % wider |
| SUPREM-IV anneals, 1000 °C | code | $`x_j`$ ratio 1.00 (TED, inert 30 min), 1.23 (OED, dry 60 min); OED push 1.6× SUPREM-IV's |

<p align="center"><img src="docs/figures/fig17_moments_vs_energy.png" width="100%" alt="Moments against energy"></p>

**Figure 17.** Boron range moments against energy: Hofker 1975 SIMS (Table 4.II, amorphous Si scaled to crystalline
density by his factor 1.04), Gibbons 1975, SUPREM-IV.GS 1993 (moments of its default Pearson profile at
$`10^{14}~\mathrm{cm^{-2}}`$) and ICF Table 8.1. Ratios to Hofker over 30-200 keV: $`R_p`$ Gibbons 0.977-1.032, SUPREM-IV
0.980-1.049, ICF 0.957-1.168; $`\Delta R_p`$ Gibbons 0.903-0.935, SUPREM-IV 0.876-0.916, ICF 1.079-1.182; $`\gamma`$
Gibbons 0.65-0.90, SUPREM-IV 0.49-0.72 of Hofker's. [PDF](docs/figures/pdf/fig17_moments_vs_energy.pdf)

<p align="center"><img src="docs/figures/fig18_nist_srm2137.png" width="100%" alt="NIST SRM 2137"></p>

**Figure 18.** Boron 50 keV against the NIST SRM 2137 SIMS profile (certificate Table 1, $`^{10}`$B, implanter
energy not calibrated; read once from the page image). Moments over 20-320 nm: NIST $`R_p = 170.7`$ nm,
$`\Delta R_p = 50.0`$ nm. Ratios ($`R_p`$, $`\Delta R_p`$): ICF 1.001, 1.183; Gibbons (Pearson IV) 0.953, 0.941;
SUPREM-IV 0.966, 0.966. Models at $`10^{15}~\mathrm{cm^{-2}}`$ from $`^{11}`$B tables.
[PDF](docs/figures/pdf/fig18_nist_srm2137.pdf)

<p align="center"><img src="docs/figures/fig19_anneal_vs_suprem.png" width="100%" alt="Anneals against SUPREM-IV"></p>

**Figure 19.** B 30 keV, $`10^{14}~\mathrm{cm^{-2}}`$ into $`10^{15}~\mathrm{cm^{-3}}`$ P, 1000 °C, from SUPREM-IV's
as-implanted profile ($`x_j = 0.214`$ µm). (a) Inert 30 min: $`x_j`$ 0.426 µm (this package, intrinsic $`D`$), 0.457 µm
(TED, set `icf`), 0.455 µm (SUPREM-IV `fermi`), 0.456 µm (SUPREM-IV `two.dim` + damage). The junctions agree, but
the TED share differs: +31 nm here, +1 nm in SUPREM-IV. (b) Dry O₂ 60 min: 0.532 µm (intrinsic), 1.279 µm (OED,
$`S = 9.27`$ from the oxidation package, $`f_I = 1`$, C-49), 0.574 µm (`fermi`), 1.040 µm (`two.dim`). SUPREM-IV's
surface moves with the oxide; ours does not (about 0.01 µm). [PDF](docs/figures/pdf/fig19_anneal_vs_suprem.pdf)

Each gap is analysed in [`docs/ANALYSIS.md`](docs/ANALYSIS.md). Misses against measurements are strict expected failures in `tests/test_validation_hofker.py`, listed in
[`LIMITATIONS.md`](LIMITATIONS.md) and [`DISPUTES.md`](DISPUTES.md).

## Refusals and limits

Refused (`ValueError`):

- negative or non-finite doses, times and depths; zero range or straggle; surface concentration above the Si atom
  density; temperature at or below 0 K or above the Si melting point (1417 °C);
- energies outside a table (Table 8.1 below 10 or above 200 keV; a lateral source outside its energies);
- a Pearson point outside every type region or below the bell-shape floor; the Edgeworth series past
  $`\lvert\gamma\rvert = 1.20`$;
- a diffusivity set outside its range (`haddara2000` outside 850-1000 °C), a species a set lacks, or more than one
  set name;
- TED set `stolk1997_E311` (prefactor unsourced, C-29); a supersaturation hook together with an override;
- tilted implants; unknown mobility models, start-ups or boundary kinds; a structure file whose version, units or
  hash do not match.

`anneal_with_ted` warns (`AmorphizingDoseWarning`) at or above the amorphization dose, where the closed-form
transient does not apply: ICF eq 8.34 for P and As (nuclear stopping at 100 keV), Hofker's $`10^{17}~\mathrm{cm^{-2}}`$ room-temperature bound for B; not computed for Sb. Only `haddara2000` prints the temperature range
its fit was measured over. A lateral `placeholder` runs but every output flags it; `hobler1987` is flagged
second-hand. Not modelled: channeling tails, dose reflection at low energy, solid-solubility clipping, the boron side
of the field effect, oxidation itself (only its supersaturation and growth rate enter).
[`docs/models.md`](docs/models.md#known-limits) gives each limit and its reason.

## Repository layout

```text
src/implant_diffusion/            the library; no printing or plotting at import
src/implant_diffusion/data/       parameter sets, provenance records, example recipes, reference/ (measurements and
                                  SUPREM-IV runs used only for comparison)
src/implant_diffusion/interactive.py  plot functions for the notebooks (matplotlib inside them)
src/implant_diffusion/views.py         curves and tables of the live page (no matplotlib); viewkit.py formats them
src/implant_diffusion/paperstyle.py   figure settings, identical in the three repositories
src/implant_diffusion/solvers/    finite-volume solver
examples/                         YAML recipes (ICF figure 8.35 pair); notebooks/
scripts/make_figures.py           every figure in docs/figures/ and the V5 text report
scripts/make_demos.py             the three GIFs
scripts/make_site.py              data files of the live page; its tabs and controls are in site_config.py
site/                             live page, published by .github/workflows/pages.yml
scripts/data/                     sourced numbers plotted but not computed (Stolk's printed supersaturations)
scripts/legacy/                   the 13 standalone module scripts
validation/                       SUPREM-IV.GS runs and the NIST SRM 2137 comparison
docs/                             models.md, parameter_sets.md, figures/ (PNG, GIF; PDF in figures/pdf/)
tests/                            pytest suite; tests/data/ holds the expected figure report and measured data
specs/                            one spec per milestone (I1-I9)
```

## Testing

```bash
pip install -e ".[dev]"
ruff check .
pytest -q
```

`pytest -q` runs each module's numbered self-checks, every milestone-spec benchmark, the notebook and plot-function
tests, the reference-data checks and a regeneration of every figure. CI runs ruff and pytest on Python 3.10-3.13 and
the legacy scripts, regenerates every figure and diffs the text report against
`tests/data/figures_report_expected.txt` (gate V5; pixels are not compared):

```bash
python scripts/make_figures.py --outdir /tmp/figs > /tmp/figures_report.txt
diff tests/data/figures_report_expected.txt /tmp/figures_report.txt
```

Figures use LaTeX when installed (`PAPERSTYLE_USETEX=0` turns it off); the report is the same either way. HDF5
tests skip without h5py. Each module still runs its own checks as a script: `python scripts/legacy/<name>.py`.
Constants modes: `exact` (default; CODATA 2022 constants) and
`book_examples` (repeats the ICF worked-example arithmetic); every run prints its mode (D-4, D-12).

## Checked numbers, units and uncertainty

Each constant has a record: source, page, table cell, the text as printed and its units.
`python scripts/check_provenance.py --list` rebuilds each chain from that text to the value in use (unit conversion
with pint) and lists every untraced, mismatched, unverified or disputed number; the test suite fails on a new one.

`implant_diffusion.typed` takes and returns quantities with units; `Q_(1273.15, "K")` and `Q_(1000, "degC")` give
the same result, and a bare number or a length in place of a time is refused:

```python
from implant_diffusion.typed import diffusion_length, thermal_budget
from implant_diffusion.units import Q_
diffusion_length(thermal_budget("boron", Q_(1000, "degC"), Q_(1, "h")))     # 0.142 um
```

`implant_diffusion.uncertainty.intrinsic_diffusivity` carries each source's printed uncertainty into the result and
names inputs whose source prints none. Profile and diffusion equations are re-derived with SymPy in
`tests/derivations/`, without importing the package, and compared with it in `tests/test_derivations_vs_code.py`.

## Provenance, decisions and the suite

[`PROVENANCE.md`](PROVENANCE.md): source and status word of every constant. [`DECISIONS.md`](DECISIONS.md): every
choice a source left open, append-only. [`specs/`](specs/): the milestone specs the code implements.
[`CHANGELOG.md`](CHANGELOG.md): versions (tag v0.0.N = package 0.0.N).

```mermaid
flowchart LR
    OX["Oxidation<br/>oxide growth, OED"] -->|thermal_history.json| IMP["Implant (this repository)<br/>profiles, anneal, TED"]
    OX -->|structure.h5 + JSON| DEV["Device<br/>Poisson, drift-diffusion, C-V"]
    IMP -->|structure.h5 + JSON| DEV
```

The repositories never import each other. The oxidation repository's `thermal_history.json` supplies the growth
rate and OED supersaturation this package accepts as numbers; this package writes `structure.h5` and its JSON
sidecar (grid, each dopant, net doping, sets used, warnings) for the device repository.

Cite with [`CITATION.cff`](CITATION.cff) and cite the physics sources below and in `PROVENANCE.md`. Licence: MIT
([`LICENSE`](LICENSE)).

## References

1. J. D. Plummer and P. B. Griffin, *Integrated Circuit Fabrication:
   Science and Technology*, chapters 7 and 8 (ICF).
2. D. G. Ashworth, R. Oven and B. Mundin, "Representation of ion implantation profiles by Pearson frequency
   distribution curves," *J. Phys. D: Appl. Phys.* **23** (1990) 870-876. Pearson coefficients, type criteria,
   type I, IV and VI densities, the four anchor implants.
3. J. F. Gibbons, W. S. Johnson and S. W. Mylroie, *Projected Range Statistics*, 2nd edition. Range, straggle and
   third moment of B, P, As, Sb in Si; joined half-Gaussian; universal kurtosis expression.
4. H. Ryssel, in H. Ryssel and H. Glawischnig (eds.), *Ion Implantation Techniques*, Springer Series in
   Electrophysics vol. 10 (1982), section 3, eqs 5-12. Pearson IV closed form, type IV kurtosis floor.
5. J. F. Ziegler, J. P. Biersack and M. D. Ziegler, *SRIM*, version 2008. Range-moment definitions; the local
   range-table and Monte Carlo runs.
6. Silvaco Athena user manual. Pearson machinery; $`n_i(T)`$ form (eq 3-7) and charge neutrality (eq 3-6).
7. S. M. Sze, Y. Li and K. K. Ng, *Physics of Semiconductor Devices*, 4th edition. Section 1.4 ($`n_i`$, mass
   action); appendix H (lightly doped Si mobilities, atom density).
8. F. J. Morin and J. P. Maita, *Phys. Rev.* **96** (1954) 28. Constants of $`n_i(T)`$.
9. D. M. Caughey and R. E. Thomas, "Carrier mobilities in silicon empirically related to doping and field,"
   *Proc. IEEE* **55** (1967) 2192-2193. Figure captions swapped against their axes (see `PROVENANCE.md`).
10. J. C. Irvin, *Bell Syst. Tech. J.* **41** (1962) 387-410. Not consulted; the data Caughey and Thomas fitted.
11. G. Masetti, M. Severi and S. Solmi, *IEEE Trans. Electron Devices* **30** (1983) 764-769. Mobility model.
12. R. B. Fair, "Concentration profiles of diffused dopants in silicon," in *Impurity Doping Processes in Silicon*
    (North-Holland, 1981). Set `fair1981`.
13. P. M. Fahey, P. B. Griffin and J. D. Plummer, "Point defects and dopant diffusion in silicon," *Rev. Mod. Phys.*
    **61** (1989) 289-384. Set `fahey1989_suprem`.
14. Y. M. Haddara, B. T. Folmer, M. E. Law and T. Buyuklimanli, *Appl. Phys. Lett.* **77** (2000) 1976-1978.
    Set `haddara2000`.
15. P. A. Stolk et al., "Physical mechanisms of transient enhanced dopant diffusion in ion-implanted silicon,"
    *J. Appl. Phys.* **81** (1997) 6031-6050. TED supersaturations (Figure 13).
16. S. Furukawa, H. Matsumura and H. Ishiwara, *Jpn. J. Appl. Phys.* **11** (1972) 134-142. Lateral model, set
    `furukawa1972`.
17. G. Hobler, E. Langer and S. Selberherr, *Solid-State Electron.* **30** (1987) 445-455. Set `hobler1987`.
18. W. K. Hofker, *Implantation of Boron in Silicon*, thesis, 1975 (cited as Philips Res. Rep. Suppl. 1975 No. 8;
    citation details unverified). SIMS moments and boron diffusivities.
19. NIST Standard Reference Material 2137, certificate of analysis (issue of 5 August 2010). Boron implant SIMS
    profile.
20. SUPREM-IV.GS B.9305, Stanford University 1993; public source `github.com/cogenda/Suprem4`, commit `eb25a07`.

These are the main sources. Every source, with what it supplies: [`PROVENANCE.md`](PROVENANCE.md), section Sources.
