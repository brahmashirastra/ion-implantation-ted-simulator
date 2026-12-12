# Ion implantation, diffusion and TED in silicon (`implant-diffusion-sim`)

This Python package computes where implanted dopant comes to rest in silicon, how much damage it leaves, how it moves
during an anneal, transient enhanced diffusion (TED) included, and what the finished junction measures electrically.
The physics follows Plummer and Griffin, *Integrated Circuit Fabrication* (ICF), chapters 7 and 8, and cited sources
take over where those chapters stop. The package is written for students and engineers who want to see where each
number comes from. `PROVENANCE.md` records where constants come from, and a checker lists the ones not yet verified against the print. A model with more than one
source takes a named parameter set, and the code refuses nonsense inputs and inputs outside a printed range it carries. The package
is the implant part of a three-repository suite for process and device simulation.

![TED inversion: the colder anneal moves boron further](docs/figures/demo_ted_inversion.gif)

Boron at 10 keV and 5e13 cm⁻², annealed at 1000 °C and at 800 °C for times that give both anneals the same ordinary
Dt. The implant damage drives an interstitial supersaturation that is larger at the lower temperature, so the colder
anneal moves the boron further (ICF figure 8.35). Sets: diffusivity `icf`, TED `icf`.

## Try it in your browser

**[Open the live demo](https://brahmashirastra.github.io/ion-implantation-ted-simulator/)** and move the sliders. The page runs this package itself in your browser, so there is
nothing to install. The first visit takes a moment while Python loads; after that it comes from the cache. The
[thermal oxidation repository](https://github.com/brahmashirastra/deal-grove-thermal-oxidation) has [its own live page](https://brahmashirastra.github.io/deal-grove-thermal-oxidation/).

## Install

```bash
pip install git+https://github.com/brahmashirastra/ion-implantation-ted-simulator
```

That installs the library with numpy and scipy. Figures also need `matplotlib`, the slider notebooks in
`examples/notebooks/` need `matplotlib` and `ipywidgets`, and writing `structure.h5` needs `h5py`. From a checkout,
`pip install -e ".[dev]"` installs all of them plus pytest and ruff. The package runs on Python 3.10 to 3.13
(numpy 2.x).

## Quick start

Once installed, this example implants boron and anneals it twice, first hot and short, then
cold and long:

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

Each model takes a named parameter set, and a set used outside its range is refused:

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

The last example checks the hand-off file for the device repository, writes it and draws a figure:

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
export_structure(res, "structure")              # structure.h5 + structure.json; needs the [export] extra
interactive.ted_anneal().savefig("ted.png")     # needs the [plot] extra
```

```text
1.0 ['/fields/boron', '/fields/net_doping', '/layers/oxide_thickness', '/layers/x_original_surface', '/mesh/x']
```

## Models

[`docs/models.md`](docs/models.md) has the longer notes: every module, the printed numbers it reproduces, its scope
and its known limits. [`docs/parameter_sets.md`](docs/parameter_sets.md) lists every named set with its source and
range. `scripts/make_figures.py` makes all figures and `scripts/make_demos.py` the GIFs. Each figure also has a PDF
in `docs/figures/pdf/`. The public API works in um and s, with concentrations in cm⁻³ and doses in cm⁻².

### Implant profiles

Gaussian profiles use the range and straggle of ICF Table 8.1 (eq 8.9). Pearson types I to VII follow the Ashworth
criteria. Skewed profiles come from the three Gibbons moments, either as a joined half-Gaussian or as an Edgeworth
series, and local TRIM runs cover energies below 10 keV.

| set or builder | source | range | default? |
|---|---|---|---|
| Table 8.1 (`build_implant_profile`) | ICF Table 8.1 | B, P, As, Sb, 10-200 keV | yes |
| Gibbons moments (`build_implant_profile_gibbons`, `_joined`, `_edgeworth`) | Gibbons, Johnson and Mylroie | 10-1000 keV; skewness to 1.20 | |
| Pearson by type (`build_profile`) | Ashworth, Oven and Mundin 1990 | bell-shaped region only | |
| local TRIM runs (`trim_range_statistics`) | local SRIM-2008 runs | B 0.5-5 keV, P and As 1-10 keV; refused above 10 keV | |

![Four species at 100 keV](docs/figures/fig01_implant_profiles.png)

**Figure 1.** Gaussian profiles of B, P, As and Sb implanted at 100 keV and 1e15 cm⁻², with range and straggle from
ICF Table 8.1 (set `icf_table_8_1`, eq 8.9; `range_tables.py`, `profiles.py`). Boron goes deepest (Rp 296 nm) and
phosphorus next (127 nm). Table 8.1 puts antimony (77 nm) slightly deeper than arsenic (69 nm), the species where it
disagrees most with other tables: Gibbons gives 46 nm and Hobler 1987 52 nm, and an Sb x_j moves up to 81 % between them (conflict C-59 in tcad-plan, open; see PROVENANCE). [PDF](docs/figures/pdf/fig01_implant_profiles.pdf)

![Pearson classification plane](docs/figures/fig02_pearson_plane.png)

**Figure 2.** (a) The skewness-kurtosis plane as `classify_pearson_type` divides it, with the Type II and Type V
regions, the Type III line, the bell-shape floor (dotted) and the four Ashworth anchors (open circles). Criteria and
anchor moments come from Ashworth, Oven and Mundin 1990 (eqs 10, 13 and 16, and its figure captions). (b) A Type II
profile (γ 0, β 2.5) and a Type V profile (γ 0.5) built at Rp 800 nm against the Gaussian of the same range and
straggle. The Type II and V moments are own-construction vectors (D-8). Computed by `profiles.py` and
`range_tables.py`. [PDF](docs/figures/pdf/fig02_pearson_plane.pdf)

![Ashworth anchors](docs/figures/fig03_pearson_anchors.png)

**Figure 3.** The four Ashworth anchor implants at 1e15 cm⁻², one panel per ion: (a) As at 100 keV, (b) B at 40 keV.
Each is built through the Pearson type its moments select (solid) against the Gaussian of the same range and straggle
(dashed), at a tilt of 45° (blue) and of 0° (magenta). The four moments of each anchor are those printed in the
Ashworth, Oven and Mundin figure captions. Computed by `profiles.py` and `range_tables.py`.
[PDF](docs/figures/pdf/fig03_pearson_anchors.pdf)

![Three-moment constructions](docs/figures/fig04_three_moment_paths.png)

**Figure 4.** Boron profiles from three Gibbons moments (Gibbons, Johnson and Mylroie, *Projected Range Statistics*,
section 4.3, eqs 4.7 to 4.11). (a) At 40 keV the joined half-Gaussian and the Edgeworth series both apply. (b) At 90
and 100 keV only the Edgeworth series remains. At 200 keV the skewness passes 1.20, the package refuses the series,
and that curve is not drawn. Computed by `profiles.py` and `range_tables.py`.
[PDF](docs/figures/pdf/fig04_three_moment_paths.pdf)

![Local TRIM runs](docs/figures/fig05_trim_measurements.png)

**Figure 5.** Local TRIM runs (SRIM-2008, conditions in `range_tables.py`) as a check on the tables. Table 8.1,
extrapolated below its 10 keV floor by a log-log fit to its four lowest entries, divided by the TRIM range (a) and
straggle (b) of B, P and As; the extrapolation misses the runs. (c) The Gibbons kurtosis expression (via Ryssel eq 11)
reads 5.7 % and 7.7 % high against the two runs that measured the kurtosis. Computed by `range_tables.py` and
`profiles.py`. [PDF](docs/figures/pdf/fig05_trim_measurements.pdf)

### Masking and lateral straggle

Mask thickness and transmitted dose follow ICF eqs 8.15-8.21. A two-dimensional implant at a mask edge or opening is
the depth profile times an erfc lateral factor, with the lateral straggle taken from a named source.

| set | source | range | default? |
|---|---|---|---|
| `gibbons1975` | Gibbons sheets, lateral standard deviation (dR_perp) | 20-150 keV | yes |
| `furukawa1972` | Furukawa 1972 Table I(a) (sigma_x) | P 40-100 keV, As and B 100 keV | |
| `hobler1987` | Hobler 1987 eq 10, sigma_x(z) | 10-300 keV, coefficients second-hand (C-41) | |
| `placeholder` | none: a caller value, flagged in every output | | |

![Masking](docs/figures/fig06_masking.png)

**Figure 6.** (a) Arsenic through a gate mask sized by eq 8.16 (shaded); at 80 keV 2.1e13 cm⁻² passes the mask, at
50 keV 3.1e9 cm⁻² (eq 8.19). (b) Phosphorus at 50 keV around an opaque edge, with the mask over x < 0: contours of
C/C_peak at 0.001, 0.01, 0.1, 0.5 and 0.9, lateral set `gibbons1975` (dR_perp / sqrt 2, D-5) and the Furukawa erfc model. Source: ICF eqs 8.15-8.21
and Table 8.1. Computed by `masking.py`, `lateral.py` and `range_tables.py`.
[PDF](docs/figures/pdf/fig06_masking.pdf)

![Lateral sources](docs/figures/fig07_lateral_sources.png)

**Figure 7.** Lateral straggle sources for phosphorus at 50 keV. (a) The lateral factor under a single mask edge
(eq 1), the same at any depth, from `gibbons1975` (21.5 nm), `furukawa1972` (21.2 nm) and `hobler1987` (23.5 nm at
z = Rp). (b) The lateral sigma each source supplies against depth; only Hobler's fit has a depth dependence. Sources:
the Gibbons sheets (dR_perp, default, D-5), Furukawa Table I(a) with linear interpolation, and Hobler eq 10 with
second-hand coefficients (C-41). Computed by `lateral.py`. [PDF](docs/figures/pdf/fig07_lateral_sources.pdf)

![Masked implant under anneal](docs/figures/demo_masked_anneal_2d.gif)

The masked phosphorus implant spreads under an inert anneal at 1000 °C (diffusivity set `icf`). The two-dimensional
solution is the exact product of two one-dimensional finite-volume solutions, and the label gives the anneal time.

### Damage

The damage module computes Kinchin-Pease displacements (eq 8.32), the amorphization threshold (eq 8.34) and the
stopping time (eq 8.33).

![Damage](docs/figures/fig08_damage.png)

**Figure 8.** (a) The dose that amorphizes silicon at 100 keV by eq 8.34, 1.6e15 cm⁻² for boron, 1.3e14 for
phosphorus and 3.5e13 for arsenic. Eq 8.34 has no dynamic annealing: for boron its value is the one Hofker 1975 (p.11)
finds at 77 K, while at room temperature boron needs more than 1e17 cm⁻². Shown against the 5e13 cm⁻² of the section 8.9 example (dashed). (b) A timeline of the stages
on a log time axis: the stopping time of eq 8.33 at 10, 100 and 200 keV (left to right in each species row), then
the cascade recombination and the anneal timescales of section 8.8. Nuclear
stopping comes from the Gibbons sheets at 100 keV (31.45 keV/um for boron) and
the ranges from ICF Table 8.1. Computed by `damage.py`. [PDF](docs/figures/pdf/fig08_damage.pdf)

### Diffusion

Intrinsic and concentration-dependent diffusivity (ICF eqs 7.43-7.46) come from one named set at a time. The module
also has predeposition and drive-in, field-enhanced diffusion, and explicit and finite-volume solvers.

| set | source | range | default? |
|---|---|---|---|
| `icf` | ICF Table 7.3 | Si, B, In, As, Sb, P | yes |
| `fair1981` | Fair 1981, Tables 7.2-7.3 | B, As, Sb, P | |
| `fahey1989_suprem` | Fahey 1989, Table IV | B, As, Sb, P | |
| `haddara2000` | Haddara 2000, eq 4 | boron, 850-1000 °C | |

![Diffusivity sets](docs/figures/fig09_diffusivity_sets.png)

**Figure 9.** Intrinsic diffusivity from the named sets, never mixed (eq 7.45, constants mode `exact`). (a) The
default set `icf` (ICF Table 7.3) for boron, phosphorus, arsenic and antimony. (b) Each other set divided by `icf`,
per dopant (colours as in (a)): `fair1981` (Fair 1981 Tables 7.2-7.3) and `fahey1989_suprem` (Fahey et al. 1989
Table IV) for B, As, Sb and P, and `haddara2000` (Haddara et al. 2000 eq 4, boron only, drawn only over its 850 to
1000 °C range). Phosphorus and antimony sit at 1: the sets agree to 0.3 %. Computed by `diffusivity.py`.
[PDF](docs/figures/pdf/fig09_diffusivity_sets.pdf)

![Predeposition and drive-in](docs/figures/fig10_predep_drivein.png)

**Figure 10.** The ICF well-design worked example (eqs 7.26-7.27). (a) An erfc predeposition at 950 °C for 5.5 s.
(b) A Gaussian drive-in for 6.8 h at 1100 °C, down to the junction (filled circle) with the substrate doping.
Computed by `predep.py`. [PDF](docs/figures/pdf/fig10_predep_drivein.pdf)

![Extrinsic diffusion](docs/figures/fig11_extrinsic.png)

**Figure 11.** Extrinsic diffusion at 1000 °C with diffusivity set `icf`, in the conditions of ICF figures 7.18-7.19.
(a) A phosphorus box with and without the built-in field enhancement (eq 7.41). (b) A constant surface source with
D constant, D ∝ n/ni and D ∝ (n/ni)² (eqs 7.43-7.44), which reshapes the profile. The D scale and the time in (b)
are stated stand-ins. Computed by `extrinsic.py`. [PDF](docs/figures/pdf/fig11_extrinsic.pdf)

### Finite-volume solver

The solver is a graded-grid Crank-Nicolson scheme with a backward-Euler start-up, and it conserves dose to 1e-12.

| start-up | source | default? |
|---|---|---|
| `giles4` | four backward-Euler half-steps, giles2006 (second-hand) | yes (C-32) |
| `rannacher2` | two backward-Euler half-steps, rannacher1984 (second-hand) | |
| `none` | plain Crank-Nicolson | |

![Solver start-up](docs/figures/fig12_solver_startup.png)

**Figure 12.** A sharp box on the graded Vol I test grid (Fig F8 prototype: 78 cells, D = 1, T = 0.001; defined in
`tests/fvm_reference.py`). (a) After 4 steps, plain Crank-Nicolson (`none`) rings, while `rannacher2` and `giles4`
follow the exact semi-discrete solution. (b) The most negative value as steps of T/4 accumulate; only `none` goes
negative. (c) The max-norm time error against the number of steps; the backward-Euler start-ups damp the ringing and
keep second-order convergence. Computed by `solvers/fvm.py`. [PDF](docs/figures/pdf/fig12_solver_startup.pdf)

![Solver start-up demo](docs/figures/demo_solver_startup.gif)

The same box stepped with and without the start-up, against the exact semi-discrete solution.

### Transient enhanced diffusion

The TED module has the closed forms of ICF section 8.9, the steady supersaturation (eq 8.43) and the transient
duration (eq 8.47), and an anneal that applies them to an implant, either with the box model of figure 8.47 or with
the depth profile of figure 8.39. It also accepts a supersaturation supplied from outside, for example from
oxidation, as a number together with the time it acts (`supersaturation_override` with `supersaturation_duration_s`,
for an oxidation the oxidizing step's length). It runs as its own phase beside the implant's transient, the two
excesses adding while they overlap; an override without a duration is refused. (Before Dec 12 the override lasted
only the implant's tau, under a second at 1000 C, so it gave no oxidation-enhanced diffusion.)

| set | source | range | default? |
|---|---|---|---|
| `icf` | ICF eqs 8.43, 8.47 | | yes (C-29) |
| `stolk1997_E311` | Stolk 1997 eq 16 | refused on evaluation: the prefactor needs Gamma = exp(S_f/k), not held | |

![TED closed forms](docs/figures/fig13_ted_closed_forms.png)

**Figure 13.** The TED closed forms of ICF section 8.9 with set `icf` (default, C-29). (a) The supersaturation of
eq 8.43, with the model values printed by Stolk et al. (about 4000 at 800 °C and 400 at 1000 °C, open circles) and
their experimental range at 1000 °C (vertical range marker). These printed numbers come from
`scripts/data/stolk1997_supersaturation.csv`; the set `stolk1997_E311` is refused, so it has no curve. (b) The
transient of eq 8.47 lasts 180 s at 800 °C and 0.417 s at 1000 °C for phosphorus at 100 keV, 5e13 cm⁻². Computed by
`ted.py`. [PDF](docs/figures/pdf/fig13_ted_closed_forms.pdf)

![TED inversion](docs/figures/fig14_ted_inversion.png)

**Figure 14.** Boron at 10 keV and 5e13 cm⁻², annealed at 800 °C for 120 s and at 1000 °C for 10 s (diffusivity set
`icf`, TED set `icf`). The colder anneal carries the 1e17 cm⁻³ level deeper (circles), as ICF figure 8.35 claims. The
box model is that of ICF figure 8.47, and the implant is the repository's stated stand-in. Computed by
`ted_anneal.py`. [PDF](docs/figures/pdf/fig14_ted_inversion.pdf)

### Segregation

The segregation module exchanges dopant across a Si/SiO2 interface (ICF eqs 7.47-7.50), static or advancing. The
transport velocity h is a caller parameter, since no source here prints it.

![Segregation](docs/figures/fig15_segregation.png)

**Figure 15.** Segregation at a Si/SiO2 interface (ICF eqs 7.47-7.50, the shape of figure 7.21; diffusivity set
`icf`). (a) After 30 min of wet oxidation at 1000 °C, phosphorus piles up at the advancing interface while boron is
drawn into the oxide. (b) The boron dose lost at a static interface against h, which no source prints. Computed by
`segregation.py`. [PDF](docs/figures/pdf/fig15_segregation.pdf)

### Electrical readout

The electrical module gives junction depth and sheet resistance (ICF eqs 7.1-7.4), with the mobility from a named
model.

| model | source | range | default? |
|---|---|---|---|
| `caughey_thomas1967` | Caughey and Thomas 1967 eq 1, Table I | clamped at 1e20 cm⁻³ | yes |
| `masetti1983` | Masetti 1983 eqs 1, 4, Table I | warns above 1e20 cm⁻³ | |

![Electrical readout](docs/figures/fig16_electrical_readout.png)

**Figure 16.** (a) Low-field mobility from `caughey_thomas1967` (default; Caughey and Thomas 1967 eq 1, Table I,
clamped at 1e20) and `masetti1983` (Masetti et al. 1983 eqs 1, 4, Table I). (b) The well-design boron well:
867 ohm/sq with `caughey_thomas1967` and 571 ohm/sq with `masetti1983`, against the 900 ohm/sq that
ICF prints (eqs 7.1-7.4). Computed by `electrical.py` and `predep.py`.
[PDF](docs/figures/pdf/fig16_electrical_readout.pdf)

## Comparison with measurements

`tests/test_validation_hofker.py` compares boron results with Hofker's 1975 SIMS measurements. The pass bands were
chosen after the deviations were seen. Gibbons range and straggle are inside the table's stated accuracy at 30-200
keV; the skewness misses at 50, 150 and 200 keV. The +1 transient model is within a factor of 2.5 except at 900 °C
and 1e15 cm⁻². The default `icf` diffusivity is 16-34 % below the measurements and `fahey1989_suprem` is within
14 %. Misses are strict expected failures, listed in [`LIMITATIONS.md`](LIMITATIONS.md) and
[`DISPUTES.md`](DISPUTES.md).

## Refusals and limits

The package refuses these inputs:

- negative or non-finite doses, times and depths where they are physical quantities, a zero straggle or range, a
  surface concentration above the silicon atom density, and temperatures at or below absolute zero or above the
  silicon melting point (1417 °C);
- energies outside a table: Table 8.1 below 10 or above 200 keV, or a lateral source outside its energies;
- a Pearson point outside every type region or below the bell-shape floor, and the Edgeworth series past a skewness
  of 1.20;
- a diffusivity set outside its stated range (`haddara2000` outside 850 to 1000 °C), a species a set does not have,
  or anything other than one set name, since sets are never combined;
- the TED set `stolk1997_E311` on evaluation (its prefactor has no source, C-29), and a supersaturation hook given
  together with an override;
- tilted implants;
- unknown mobility models, start-ups or boundary kinds, and a structure file whose version, units or hash do not
  match.

`anneal_with_ted` warns (`AmorphizingDoseWarning`) when the dose reaches the amorphization dose, where the
closed-form TED transient does not apply: eq 8.34 for phosphorus and arsenic (nuclear stopping at 100 keV for every
energy), and Hofker's room-temperature bound of 1e17 cm⁻² for boron, since eq 8.34 gives boron's 77 K value. It is
not computed for antimony. Passing these checks does not mean a temperature is inside the range a diffusivity
fit was measured over: only `haddara2000` prints one.

A lateral `placeholder` runs, but every output flags it as `status: placeholder`, and `hobler1987` is flagged as
second-hand. The package does not model channeling tails, dose reflection at low energy, solid-solubility clipping,
the boron side of the field effect, or oxidation itself; it accepts only the supersaturation and growth rate that
oxidation produces. [`docs/models.md`](docs/models.md#known-limits) gives each limit and the reason for it.

## Repository layout

```text
src/implant_diffusion/       the library (no printing, no plotting at import); data/examples/ holds the example recipes
src/implant_diffusion/interactive.py   plot functions for the notebooks (matplotlib imported inside them)
src/implant_diffusion/paperstyle.py    figure settings (sizes, fonts, colours) shared with the oxidation package
src/implant_diffusion/solvers/         the finite-volume solver
examples/                    YAML recipes (Fig. 8.35 pair); notebooks/explore_implant.ipynb, explore_anneal.ipynb
scripts/make_figures.py      every figure in docs/figures/ and the V5 text report
scripts/make_demos.py        the three GIFs in docs/figures/
scripts/make_site.py         settings of the live slider page (site/panels.json)
site/                        the live slider page, published to GitHub Pages by .github/workflows/pages.yml
scripts/data/                sourced numbers plotted but not computed (Stolk's printed supersaturations)
scripts/legacy/              the 13 standalone module scripts
docs/                        models.md, parameter_sets.md, figures/ (PNG and GIF; PDFs in figures/pdf/)
tests/                       pytest suite; tests/data/ holds the expected figure report
specs/                       one spec per milestone (I1-I9)
PROVENANCE.md, DECISIONS.md, CHANGELOG.md, CITATION.cff, LICENSE
```

## Testing

```bash
pip install -e ".[dev]"
ruff check .
pytest -q
```

`pytest -q` runs every module's numbered self-test checks (one test per check), the benchmarks of each milestone
spec, the notebook and plot-function tests, and a regeneration of every figure. CI runs ruff and pytest on Python
3.10 to 3.13 and runs the legacy scripts. It also regenerates every figure and diffs the figure report against
`tests/data/figures_report_expected.txt` (gate V5); pixels are not compared:

```bash
python scripts/make_figures.py --outdir /tmp/figs > /tmp/figures_report.txt
diff tests/data/figures_report_expected.txt /tmp/figures_report.txt
```

Figures use LaTeX when it is installed (`PAPERSTYLE_USETEX=0` turns it off); the report is the same either way. The
HDF5 tests skip when h5py is missing.

Each module still prints and asserts its own checks when run as a script: `python scripts/legacy/<name>.py` (or
`python -m implant_diffusion.<name>`), for example `python scripts/legacy/diffusivity.py`. Constants have two modes:
`exact`, the default, uses CODATA 2022.
`book_examples` repeats the ICF worked-example arithmetic. Every run prints its mode (D-4, D-12).

## Checked numbers, units and uncertainty

Each constant is meant to have a record saying where it was printed: the paper or book, the page, the table cell,
the text exactly as printed and its units. `python scripts/check_provenance.py --list` rebuilds each chain from that
text to the value the code uses, converting units with pint, and lists every number that is untraced, mismatched,
unverified or disputed. The test suite fails if a new problem appears.

The functions in `implant_diffusion.typed` take and return quantities with units, so `Q_(1273.15, "K")` and
`Q_(1000, "degC")` give the same diffusivity, a dose in m^-2 equals the same dose in cm^-2, and a bare number or a
length in place of a time is refused:

```python
from implant_diffusion.typed import diffusion_length, thermal_budget
from implant_diffusion.units import Q_
diffusion_length(thermal_budget("boron", Q_(1000, "degC"), Q_(1, "h")))     # 0.142 um
```

`implant_diffusion.uncertainty.intrinsic_diffusivity` carries the uncertainty each source prints into the result and
names the inputs whose source prints none. The profile and diffusion equations and their limits are re-derived with
SymPy in `tests/derivations/`, without importing the package, and compared with it in
`tests/test_derivations_vs_code.py`.

## Provenance, decisions and the suite

[`PROVENANCE.md`](PROVENANCE.md) gives the source of every constant, with status words. [`DECISIONS.md`](DECISIONS.md)
records every choice a source left open and is append-only. [`specs/`](specs/) holds the milestone specs the code
implements.

The suite has three repositories, planned in the suite's plan (Vol I): an [oxidation repository](https://github.com/brahmashirastra/deal-grove-thermal-oxidation), this one and a device
repository. They never import each other. The oxidation repository's `thermal_history.json` supplies the growth rate
and OED supersaturation that this one accepts as numbers. This repository writes `structure.h5` with its JSON
sidecar (grid, each dopant, net doping, the sets used and every warning), and the device repository reads it.

Cite this package with [`CITATION.cff`](CITATION.cff), and cite the physics sources below and in `PROVENANCE.md`.
The licence is MIT ([`LICENSE`](LICENSE)).

## References

1. J. D. Plummer and P. B. Griffin, *Integrated Circuit Fabrication:
   Science and Technology*, chapters 7 and 8. Unqualified page,
   equation and table numbers refer to this.
2. D. G. Ashworth, R. Oven and B. Mundin, "Representation of ion
   implantation profiles by Pearson frequency distribution curves,"
   *Journal of Physics D: Applied Physics* **23** (1990) 870-876.
   ICF reference [8.7]. Source of the Pearson coefficients, the type
   classification criteria, the type I, IV and VI density functions,
   and the four anchor implants.
3. J. F. Gibbons, W. S. Johnson and S. W. Mylroie, *Projected Range
   Statistics*, 2nd edition. Range, straggle and third moment against
   energy for boron, phosphorus, arsenic and antimony in silicon; the
   joined half-Gaussian construction; the universal kurtosis
   expression.
4. H. Ryssel, in H. Ryssel and H. Glawischnig, eds., *Ion
   Implantation Techniques*, Springer Series in Electrophysics vol.
   10 (1982), section 3, "Pearson Distributions," eqs 5 to 12.
   Independent printing of the Pearson IV closed form, the type IV
   kurtosis floor, and the universal kurtosis expression.
5. J. F. Ziegler, J. P. Biersack and M. D. Ziegler, *SRIM: The
   Stopping and Range of Ions in Matter*, version 7 (2008).
   Range-moment definitions matching eqs 8.10 to 8.13, plus the local
   range-table and Monte Carlo runs used for cross-checks.
6. Silvaco Athena user manual. Third printing of the Pearson
   machinery; source of the ni(T) functional form (eq 3-7) and exact
   charge neutrality (eq 3-6).
7. S. M. Sze, Y. Li and K. K. Ng, *Physics of Semiconductor Devices*,
   4th edition. Section 1.4 for context on the ni form and the
   mass-action law; appendix H for the lightly doped silicon
   mobilities and atom density.
8. F. J. Morin and J. P. Maita, *Physical Review* **96** (1954) 28.
   Constants for the ni(T) expression.
9. D. M. Caughey and R. E. Thomas, "Carrier mobilities in silicon
   empirically related to doping and field," *Proceedings of the IEEE*
   **55** (1967) 2192-2193. Doping and field dependence of mobility,
   fitted to Irvin's resistivity curves, and so the model behind ICF
   figure 7.15. Its figure captions are swapped against their own
   axes; see `PROVENANCE.md`.
10. J. C. Irvin, "Resistivity of bulk silicon and of diffused layers
    in silicon," *Bell System Technical Journal* **41** (1962)
    387-410. Not consulted here. Named because it is the data Caughey
    and Thomas fitted and the source of ICF figure 7.15.
