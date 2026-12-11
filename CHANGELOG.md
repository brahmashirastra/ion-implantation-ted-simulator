# Changelog

All notable changes to this project, in the [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) layout. Package versions follow MAJOR.MINOR.PATCH; 2.0.0 is the first tagged release. The structure-file schema version is separate from the package version and is stored in the file (1.0 for 1D, 1.1 for 2D).

## [Unreleased]

### Changed
- Provenance: uncertainty read on the page for 47 values (Masetti Table I, Fair, Fahey, Haddara, Stolk, Caughey, Furukawa, Gibbons sheets, ICF examples and appendix, CODATA). Stolk prints 3.8 +/- 0.2 eV for {311} dissolution; CODATA marks e and k exact; the rest print none. Uncertainty gaps 54 -> 7; the 7 left are the same values still unverified. No code value changed.
- Provenance: Fair 1981 Table 7.3 (PDF p.30) prints the P and Sb terms the fair1981 set carries, and Fahey 1989 Table IV (PDF p.88) prints every P and Sb term of fahey1989_suprem; Sze Appendix H mobilities read too. None differed. Unverified 15 -> 9; the rest are SRIM/TRIM runs, two Ashworth caption cells the scan clips, a figure reading, the elementary-charge copy (D-37), two Masetti literature rows and the disputed OED quote.
- Provenance: Caughey-Thomas Table II and the 1e20 bound, Ashworth Fig. 4 and 6 fitted moments, Morin-Maita ni (Green eq 21), the Haddara anneal range, Stolk's 3.57 eV and ICF's critical energy density read on their pages; none differed. Ashworth Fig. 3 beta and Fig. 5 moments sit on a caption line the library scan clips, so they stay unverified. Unverified 25 -> 15.
- Hobler 1987 Tables 1, 2 and 5 and the 10-300 keV range read on the page images (PDF p.4, 5, 8), a second reader after tcad-plan's transcription; phosphorus Table 1 a3 corrected 0.000826 -> 0.000828 (2e-6 um). D-42.
- Provenance: nine single values read on their pages (ICF eq 7.50 segregation, boron solubility at 950 C, displacement energy, plane spacing, d_I = 51 exp(-1.8/kT), Table 8.1 lowest energy; Gibbons As and P nuclear stopping at 100 keV); none differed. The silicon-consumed fraction is now the oxidation repo's own calculation (2.2e22/5.0e22 = 0.44), still disputed on purpose (C-51). Unverified 39 -> 29, incomplete 26 -> 19.
- Gibbons SiO2 range tables (B, P, As, Sb, 10 to 200 keV) read on the sheet images (PDF p.57, 39, 59, 61): nine misread digits corrected, two of them above 1 % (P at 10 keV, Rp +4.9 % and dRp +9 %; B at 10 keV, Rp +2.8 %). Unverified 43 -> 39. D-41.
- Provenance: all 124 Gibbons LSS rows the code uses (B, As, P, Sb in Si; Rp, dRp, gamma) are read on the sheets (PDF p.6, 4, 24, 2); 110 were second-hand, none differed. Unverified 153 -> 43.
- Provenance: every number now has a record (168 untraced SRIM and TRIM table entries are recorded as unverified local runs whose raw output is not archived). All 60 ICF Table 8.1 records are read on the page (PDF p.369); 40 were second-hand. Checker: 0 untraced; unverified 191 -> 153.
- `anneal_with_ted` accepts the oxidation repo's OED supersaturation record and refuses one made under another f_I set, temperature or Si-consumption basis. The wet growth rate of the pile-up example is a named, sourced constant. D-40.

### Added
- Provenance records for every constant and a checker that rebuilds each chain from the printed text (`scripts/check_provenance.py`); unit-typed functions in `typed.py` (pint); SymPy re-derivations in `tests/derivations/`; source uncertainties carried into results (`uncertainty.py`). New dependencies pyyaml and pint; sympy in `dev`. D-35.

- Nonsense inputs (negative doses or times, zero straggle, temperatures above the silicon melting point and others) now raise `ValueError`; `anneal_with_ted` warns with `AmorphizingDoseWarning` at amorphizing doses and reports `amorphization_dose_cm2`; the live TED panel says so in its title. D-38.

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
