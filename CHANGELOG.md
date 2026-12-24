# Changelog

All notable changes, in the [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) layout. Versions are v0.0.0, v0.0.1,
..., one per batch of updates; tag `v0.0.N` = package version 0.0.N. v0.0.0 is the code as of 2026-12-12 (main at
PR #15), whose package metadata still reads 2.0.0 from the earlier numbering (sections [2.0.0] and older below; that
number was never tagged). The structure-file schema version is separate and stored in the file (1.0 for 1D, 1.1 for
2D).

## [Unreleased]

## [v0.0.2] - 2026-12-22

### Added
- `implant_diffusion.views`: one function per tab of the live page. Each returns curves, points, tables, validity and sources as a
  plain dictionary, without matplotlib (`viewkit.py`, identical in the three repositories). `tests/test_views.py` holds
  them to the notebook figures and the README.
- Validation tab: Hofker 1975, the NIST SRM 2137 profile and, labelled as another code, two SUPREM-IV.GS anneals;
  median and worst deviation per data set, then the selected set point by point.

### Changed
- Live page redesigned as a workbench: conditions, plot with the deviation from measurements, results, validity range and
  sources. Tabs: implant and anneal, range and shape, Pearson, mask edge, diffusivity, two anneals, drive-in, solver and validation.
  Export CSV, Copy link (conditions in the URL), Cite, and the Python call that gives the same result.
- The page uses the palette, dash order and concentration map of the README figures; `tests/test_site.py` compares them.
- The page opens with every tab already computed at build time (`site/defaults.json`) and recomputes with the package
  once Pyodide has loaded. It no longer downloads matplotlib; fonts are served from `site/fonts/` (IBM Plex, OFL).
- The page draws SUPREM-IV.GS's dry O2 profile from the silicon surface (21 nm down); the earlier figure also drew the
  boron inside the grown oxide.
- Refused combinations show the package's own reason.
- Labels of horizontal lines sit below the line, clear of the marker's label.

### Fixed
- Implant and anneal: the depth grid now ends where the profile is 100 times below the background. It ended just below
  the background before, which moved the junction by up to 2.8 % (boron, 20 keV, 10 s, 10¹⁷ cm⁻³); 610 conditions now
  agree within 0.12 % with a deeper grid (own calculation, `tests/test_views.py`).

## [v0.0.1] - 2026-12-20

One release for the work first planned as three (branches v0.01 and v0.02, PRs #16 and #17, and the planned v0.03; D-50).

### Added
- Live page: four panels, `range_moments` (Rp, dRp, skewness against energy: ICF, Gibbons, SUPREM-IV.GS, Hofker),
  `nist_profile` (SRM 2137), `anneal_vs_suprem` (six anneal decks) and `implant_and_anneal` (implant then anneal in one
  panel). Every panel now has a typed input beside each slider, numeric readouts under the figure, Reset, Copy link
  (state in the URL) and PNG, and redraws at most once per drag step. TED time sliders stop at 1e3 s. The page code is
  shared with the oxidation and device repositories.
- Comparison with measurements and SUPREM-IV.GS (README section, Figures 17-19): boron range moments against energy
  (Hofker 1975 SIMS, ICF Table 8.1, Gibbons, SUPREM-IV), the NIST SRM 2137 profile, and 1000 C inert and dry anneals
  against SUPREM-IV point-defect methods. SUPREM-IV.GS (cogenda/Suprem4 `eb25a07`, compiled unchanged) is rerun by
  `validation/suprem4gs/run_suprem4.py`, which reproduces every earlier SUPREM-IV number; results ship in
  `src/implant_diffusion/data/reference/` and load through `implant_diffusion.reference`.
- `validation/nist_srm2137/`: boron against NIST SRM 2137's SIMS profile (certified-dose standard). Rp and dRp from
  ICF, Gibbons and SUPREM-IV.GS all within the pre-set bands (Rp 10 %, dRp 20 %); ICF dRp widest at +18 %.
- `validation/suprem4gs/`: range moments and anneals against SUPREM-IV.GS 1993 defaults, bands fixed before the runs.
  Gibbons boron Rp and dRp within 4 %; ICF Table 8.1 boron dRp 25-32 % wider; inert-anneal junction within 7 %.
  TED and OED junctions agree (1.00, 1.23), but the TED effect differs (+31 nm here, +1 nm in SUPREM-IV) and the OED
  push is 1.6x SUPREM-IV's, consistent with the open OED convention (C-49).
- `anneal_with_ted` accepts the oxidation repo's OED record and refuses one made under another f_I set, temperature
  or Si-consumption basis (D-40); works with the D-45 duration argument.
- `tests/test_l0_solver_order.py`: the explicit solver is second order in space (observed 2.00).
- `tests/test_reference_data.py`: shipped reference copies identical to their originals; SUPREM-IV data reproduce
  the 2026-12-18 numbers.

### Changed
- `PROVENANCE.md` Sources is now a table of every work the code, data, tests, figures and README cite (33 rows), with
  its library key and what it supplies; earlier it listed only the main sources. `tests/test_provenance_sources.py`
  fails when a data file cites a key the table lacks.
- Package version 0.0.1.
- README rewritten: terse, without the ICF-only framing; equations in LaTeX; figures shown at widths proportional to
  their physical size; a comparison section; the suite diagram; full references.
  `tests/test_figures.py` accepts `<img src>` embeds.
- GIFs rendered at 1000 px width (were 550 px).
- Export format and OED hand-off frozen for the device code (D-49, now at v0.0.1; D-50).
- `validation/nist_srm2137/nist_compare.py` reads the shipped data (same table as before).

### Fixed
- Figure 3 report caption said "vermillion" for the magenta 0-degree curves.
- Figure 13: the key covered the supersaturation curve.
- `ruff check .` failed on two 2026-12-18 files (`tests/test_l0_solver_order.py`, `nist_compare.py`), so CI on the 2026-12-18
  branch would have failed.

## [v0.0.0] - 2026-12-12 (everything below, up to PR #15)

### Fixed (referee audit, 2026-12-12)
- `anneal_with_ted` applies an external supersaturation (`supersaturation_override`) for the time given in the new, required `supersaturation_duration_s`, as its own phase beside the implant transient. Before, it lasted only tau (under a second at 1000 C), so the OED route gave no oxidation-enhanced diffusion: boron 1e14 30 keV, dry 1000 C 60 min at S 9.27, x_j 565 nm, now 1295 nm. D-45.
- `screen_oxide_profile` takes the oxide loss once (profile normalised on x >= 0 to the eq 8.19 dose) and builds the silicon-equivalent thickness from Gibbons silicon and dioxide ranges alike: As 50 keV through 20 nm, dose in Si 5.39e14 -> 7.60e14 cm^-2, Rs 156 -> 111 ohm/sq. D-47.
- Every Pearson type below the bell-shape floor is refused (only type II was); `furukawa1972` boron lateral straggle uses the B* (Eisen) row, 857 A at 100 keV, not the LSS row 1267 A; README TRIM energy row and the docs' solubility sentence corrected. D-48.
- Boron's room-temperature amorphization warning uses Hofker 1975's > 1e17 cm^-2; eq 8.34's 1.6e15 is the 77 K value (Figure 8 caption corrected). D-46.

### Added
- Provenance records for every constant and a checker that rebuilds each chain from the printed text (`scripts/check_provenance.py`); unit-typed functions in `typed.py` (pint); SymPy re-derivations in `tests/derivations/`; source uncertainties carried into results (`uncertainty.py`). New dependencies pyyaml and pint; sympy in `dev`. D-35.

- Invalid inputs (negative doses or times, zero straggle, temperatures above the silicon melting point and others) now raise `ValueError`; `anneal_with_ted` warns with `AmorphizingDoseWarning` at amorphizing doses and reports `amorphization_dose_cm2`; the live TED panel says so in its title. D-38.

### Added
- Comparison with Hofker's 1975 boron measurements (`tests/test_validation_hofker.py`), `LIMITATIONS.md`, `DISPUTES.md`. D-39.

### Fixed
- The moving-interface solver refuses a negative time, transfer coefficient or starting oxide. D-39.
- 18 cells of the Gibbons range tables now match the printed sheets; ion masses are the sheet values; the atomic mass constant is CODATA 2022. D-37.
- Boron nuclear stopping at 100 keV is the sheet value (31.45 keV/um), so the boron amorphization dose is 1.6e15 cm^-2 (was 3.4e15 in Figure 8). D-37.

### Changed
- `CLAUDE.md` and `.agent/` (notes for coding agents) removed.
- PDF copies of the figures moved to `docs/figures/pdf/`; the unused `.binder/` setup removed; README, docstrings and comments trimmed to describe what each part does.

## [2.0.0] - 2026-12-03

### Added
- A live slider page on GitHub Pages (https://brahmashirastra.github.io/ion-implantation-ted-simulator/): `site/` runs the package in the browser with Pyodide, built by `scripts/make_site.py` and `.github/workflows/pages.yml`; README links to it in place of the Colab and Binder buttons.
- Package `implant_diffusion` in `src/` with `pyproject.toml`, ruff, pytest and a CI matrix (Python 3.10 to 3.13); each module's numbered self-test checks run as pytest tests, one test per check (I1).
- Locked constants with explicit modes: `exact` (default, CODATA 2022 k_B, T + 273.15) and `book_examples` (the ICF worked-example arithmetic); the mode is printed on every run (I2).
- Named diffusivity sets `icf` (default), `fair1981`, `fahey1989_suprem` and the `haddara2000` boron overlay; terms from two sets are never combined (I3).
- Pearson types II and V from Ashworth eqs 13 and 16, with model names and refusals in `build_profile` (I4).
- `lateral.py`: two-dimensional masked implant with Gibbons (default), Furukawa and Hobler lateral sources and a flagged placeholder (I5).
- `solvers/`: graded finite-volume Crank-Nicolson solver with a backward-Euler start-up (I6).
- Named TED sets (`icf` default, `stolk1997_E311` named but refused on evaluation) and an optional caller-supplied S(t, x) hook; the Fig. 8.35 example recipes as YAML data in `examples/` (I7).
- Named mobility models `caughey_thomas1967` (default, clamped at 1e20 cm^-3) and `masetti1983`, returned with every result (I8).
- `export.py`: `export_structure` writes `structure.h5` and its JSON sidecar (constants mode, parameter sets, TED provenance, warnings, dose checks; `activation = "assumed_full"` on net doping) and `read_structure` reads it back with the version, units and hash refusals; optional extra `export` (h5py) (I9).
- `figures/make_figures.py` with a text report of what each figure plots; CI regenerates every figure from a clean checkout and diffs the report (gate V5) (I9).
- Figures 07 (lateral sources) and 12 (solver start-up), the 2D masked implant in figure 06, Stolk's printed supersaturations in figure 13 from `scripts/data/stolk1997_supersaturation.csv`; three animated demos written by `scripts/make_demos.py` (TED inversion at equal Dt, masked implant under anneal in 2D, solver start-up) (D-28).
- `implant_diffusion.interactive`: plot functions that take slider values and return a matplotlib Figure (refusals drawn as text); notebooks `examples/notebooks/explore_implant.ipynb` and `explore_anneal.ipynb` with Colab and Binder links (`.binder/`); the example recipes ship in the wheel (`implant_diffusion.examples.path`) (D-29).
- `docs/models.md` (modules, scope, known limits) and `docs/parameter_sets.md` (every named set) (D-29).
- `DECISIONS.md` (D-1 to D-29), `CITATION.cff`, this changelog.

### Changed
- Figures (D-30): journal style in Computer Modern from the shared `implant_diffusion.paperstyle` module (LaTeX when installed, matplotlib's Computer Modern otherwise), no titles or footnotes inside figures, captions in the README, every figure as PDF and PNG; the V5 report has caption and source lines instead of titles; the notebook plot functions use the same style without LaTeX; README and caption text rewritten.
- Layout (D-27): the 13 legacy wrappers moved from the root to `scripts/legacy/` (same names, byte-identical output); the figure script to `scripts/make_figures.py`, its PNGs to `docs/figures/`. `pyproject.toml` is the only dependency list, with extras `plot`, `export`, `interactive`, `all` and `dev`.
- Figures (D-28): one style shared with the oxidation repo, sentence-case titles, a footnote naming source, sets and module; renumbered in README order (fig01 to fig16); figure 09 draws the four named diffusivity sets, figure 16 the Caughey-Thomas and Masetti mobilities. The V5 report goes to stdout, reads values below 1e-9 of a curve's peak as 0 and sums 2D meshes.
- `figures.py` moved from the package to `figures/make_figures.py`; it starts from matplotlib's defaults with DejaVu Sans pinned, and the committed PNGs were regenerated with it (I9).
- README rewritten in the skeleton shared with the oxidation repo: install, a quick start verified from an installed wheel, one section per model with its sets and figures, refusals, layout, testing, the suite (D-29).
- README: tests run with `pytest -q` instead of the shell loop; straggle comparison stated as straggle, not variance; the oxidation repo's `thermal_history.json` and this repo's `structure.h5` described as the only coupling (I9).
- PROVENANCE: ICF edition and PDF identified by catalogue data; constants-mode table and a Register column on the open items; Fair 1981 boron and phosphorus statements relabelled (I9).
- The electrical self-test prints the mobility model first (I8); no other legacy printed output changed.

### Removed
- `requirements.txt` (D-27; `pyproject.toml` lists every dependency).
- The root `figures.py` wrapper (the script is `figures/make_figures.py`).

See `DECISIONS.md` for every choice and `PROVENANCE.md` for the source of every number.
