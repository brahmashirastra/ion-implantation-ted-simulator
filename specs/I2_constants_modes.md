Milestone: I2
Status: implemented
# constants: `exact` default and `book_examples` mode

## Purpose
Replace the hard-wired `T+273.0` and `k_B=8.617e-5` (repo `diffusivity.py` `K_B_EV`) by a locked `constants.py` with two modes: `exact` (default) and `book_examples` (reproduces ICF/PDG worked examples, used by tests of printed values). Serves milestone I2, gate V2 (Vol I ch05 tab:ms-imp; ch01 tab:suite:modes; ch03 "Constants mode").

## Equations
1. Kelvin: `T_K = T_C + T0`, `T0` per mode (Vol I ch01 tab:suite:modes).
2. Arrhenius component: `D_j = D0_j exp(-E_j / (k_B T_K))` (ICF eq. 7.45 form; Vol I ch03 "Form", plummer2023icf).
3. Worked example, As at 1000 C, 1e18 cm^-3: `D = D0 + D- (n/n_i)` with ICF Table 7.3 As terms (ICF eq. 7.43; Table 7.3 example, plummer2023icf p.333; PDG worked example, plummer2000vlsi).

## Interface
- `constants.mode in {"exact", "book_examples"}`; default `exact`. `devsim_parity` is device-repo only and must raise in this repo (Vol I ch01 tab:suite:modes).
- Mode is read once per run, printed on every run and written to the sidecar `constants` block (Vol I ch05 definition of done item 5; ch01 sidecar example).
- Units: temperature C in, K only inside `adapters.py`; energies eV.
- Error: unknown mode name raises; mixing modes within one run is refused.

## Parameters
| symbol | value | unit | source key + locator | status |
| --- | --- | --- | --- | --- |
| k_B (exact) | 8.617333262e-5 | eV/K | codata2022; registry `fund.kB.eV_K.exact` | second-hand |
| T0 (exact) | 273.15 | K | Vol I ch01 tab:suite:modes; registry `fund.T0.exact` | second-hand |
| k_B (book_examples) | 8.617e-5 | eV/K | plummer2023icf via Vol I ch01 tab:suite:modes; registry `fund.kB.eV_K.book` | second-hand |
| T0 (book_examples) | 273.0 | K | Vol I ch01 tab:suite:modes; registry `fund.T0.book` | second-hand |
| As D0 prefactor, energy | 0.011, 3.44 | cm^2/s, eV | plummer2023icf Table 7.3, p.333; registry `diff.icf.t73.As.D0_*` | verified in print |
| As D- prefactor, energy | 31.0, 4.15 | cm^2/s, eV | plummer2023icf Table 7.3, p.333; registry `diff.icf.t73.As.Dminus_*` | verified in print |
| book tolerance on printed examples | 2.5 | % | repo `PROVENANCE.md` Conventions; Vol I ch05 row I2 | design choice |

## Benchmarks
| quantity | expected | tolerance | source or own-calculation script |
| --- | --- | --- | --- |
| As 1000 C 1e18, book total (book_examples mode) | 1.43e-15 cm^2/s | 2.5 % | plummer2023icf Table 7.3 example p.333 (registry `diff.icf.example.As.1e18`, verified-image); plummer2000vlsi |
| same, D0 term | 2.67e-16 cm^2/s | 2.5 % | Vol I ch05 row I2 (book), plummer2000vlsi |
| same, D- term | 1.17e-15 cm^2/s | 2.5 % | Vol I ch05 row I2 (book), plummer2000vlsi |
| repo book-mode result | 2.64e-16 + 1.15e-15 = 1.41e-15 cm^2/s | regression, exact to printed digits of repo test | repo `diffusivity.py` self-test 2 |
| same sum, exact mode | 1.42e-15 cm^2/s | TBD (not stated in Vol I) | own calc `figures/src/ch02_ch03_checks.py` |
| ICF boron D, book vs exact, 800 C | -0.7 % | TBD | own calc `figures/src/ch02_ch03_checks.py` (Vol I ch01 tab:suite:modes) |
| ICF boron D, book vs exact, 1000 C | -0.5 % | TBD | own calc `figures/src/ch02_ch03_checks.py` |
| default mode | `exact` | exact | Vol I ch01 tab:suite:modes |

## Tests
- `tests/test_constants.py::test_default_mode_is_exact`
- `tests/test_constants.py::test_devsim_parity_refused_in_implant_repo`
- `tests/test_constants.py::test_unknown_mode_raises`
- `tests/test_diffusivity.py::test_book_example_as_1000C_total_1p43e-15` (book_examples, 2.5 %)
- `tests/test_diffusivity.py::test_book_example_as_terms_2p67e-16_1p17e-15`
- `tests/test_diffusivity.py::test_exact_mode_as_1000C_1p42e-15` (skipped until tolerance set: "open T-I2-1, C-10")
- `tests/test_constants.py::test_constants_modes_book_vs_exact` (Vol I ch03 tab:imp:newtests; skipped until tolerance set, names C-10)
- `tests/test_export.py::test_sidecar_records_constants_mode` (with I9)

## Open items
- C-10 (open, decision): Vol I default `exact`, `book_examples` only for tests reproducing printed examples; awaiting maintainer confirmation.
- T-I2-1: tolerance for the exact-mode 1.42e-15 row and the -0.7 % / -0.5 % rows is not stated in Vol I; spec cannot be accepted until the maintainer sets it.
- Registry rows for k_B and T0 are `unverified` (CODATA web values not page-checked); status stays second-hand.

## Acceptance (2026-12-02)
Status set to accepted by the assistant under the maintainer's delegation, 2026-12-02 (the maintainer asked for open items to be resolved on judgement from the plan's research). Basis: every benchmark row now has a source or a named own-calculation script, and each open item above is resolved as listed here. Tolerances: rows marked TBD, not stated or blank take the class in `specs/README.md` (Tolerance classes, from tcad-plan `notes/TOLERANCES.md`); stated tolerances are unchanged.

- C-10: settled (D-4), `exact` default (kB 8.617333262e-5 eV/K, T + 273.15; CODATA 2022 card, codata2022 p1, read 2026-12-02: registry rows now verified-image).
- T-I2-1: exact-mode 1.42e-15 row and the -0.7 % / -0.5 % rows take class T2 (quoted digits); the book row keeps Vol I's 2.5 % (T3).

## Implementation (2026-12-02)
- `src/implant_diffusion/constants.py`: frozen `ConstantsSet` for `exact` (default) and `book_examples`; `resolve`, `active`, the run block `with constants.mode(name):` (another mode inside it raises: mixing refused), `banner()`, `sidecar_block()` for I9. `devsim_parity` and unknown names raise `ConstantsModeError`.
- `src/implant_diffusion/adapters.py`: `celsius_to_kelvin`, `kt_ev` (kelvin only here). `diffusivity.arrhenius`, `diffusivity.ni_intrinsic` and `ted._kT` use them; `K_B_EV` and `KELVIN_OFFSET_BOOK` are gone.
- Legacy checks that reproduce a printed example run in `book_examples` (diffusivity 2-5 and 10, ted 2 and 4, predep 3 and 5); their output is unchanged. Every other legacy line that moved under the default is listed in DECISIONS D-12. Every self-test that uses temperature prints the mode.
- Tests: `tests/test_constants.py` (default, refusals, mixing, locked values, adapters, banner and sidecar, book vs exact -0.7 % / -0.5 % T2); `tests/test_diffusivity.py::test_book_example_as_1000C_total_1p43e_15`, `::test_book_example_as_terms_2p67e_16_1p17e_15` (T3), `::test_book_mode_repo_result_regression_2p64e_16_1p15e_15` (regression), `::test_exact_mode_as_1000C_1p42e_15` (T2); `tests/test_hygiene.py::test_kb_and_kelvin_offset_only_in_constants_module`. Python test names use `_` for the spec's `-` (`1p43e_15`). `tests/test_export.py::test_sidecar_records_constants_mode` waits for I9.
- Decisions: D-12.
