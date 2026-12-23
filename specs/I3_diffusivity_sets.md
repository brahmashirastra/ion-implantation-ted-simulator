Milestone: I3
Status: implemented
# diffusivity: named sets `icf` (default), `fair1981`, `fahey1989_suprem`, Haddara overlay

## Purpose
Replace the single ICF table in `diffusivity.py` by named, immutable parameter sets from the registry, never mixed within a run: `icf` (default), `fair1981` (three-term P), `fahey1989_suprem`, and the Haddara boron/phosphorus overlay that refuses outside its fit range. Single-term phosphorus must appear nowhere. Serves milestone I3, gate V2 (Vol I ch05 tab:ms-imp; ch03 sec:imp:diffusivity; appB tab:b-diff).

## Equations
1. n-type: `D = D0 + D- (n/n_i) + D= (n/n_i)^2` (plummer2023icf eq. 7.43).
2. p-type: `D = D0 + D+ (p/n_i)` (plummer2023icf eq. 7.44).
3. Each component `D_j = D0_j exp(-E_j/kT)`; intrinsic limit sums components (plummer2023icf eq. 7.45).
4. `n_i(T) = 3.87e16 T^1.5 exp(-0.605/kT)` cm^-3, T in K (Morin-Maita fit, repo `diffusivity.py` `NI_MORIN_MAITA`; Vol I ch01 "Other locked numbers").
5. Haddara: `D_B = 7.87 exp(-3.75/kT)`; low-T `D_P = 1.71e-3 exp(-2.81/kT)` cm^2/s (haddara2000 eq. 4 and eq. 3, p.1978).

## Interface
- `effective_diffusivity(species, temp_C, carrier_ratio, set="icf")`, `intrinsic_diffusivity(species, temp_C, set=...)`; set names exactly `icf`, `fair1981`, `fahey1989_suprem`, `haddara2000`.
- Carrier ratio supplied by caller (worked-example rule or exact charge neutrality, repo `diffusivity.py`).
- Units: T in C, D in cm^2/s, n_i in cm^-3; constants mode from I2.
- Errors: unknown set name; species absent from a set; `haddara2000` boron outside 850-1000 C refuses (Vol I ch03 "The sets"); the Haddara P fit refuses outside its fit range (range not given in Vol I, see Open items); any attempt to combine components from two sets.
- Set name written to sidecar `parameter_sets.diffusivity` (I9).

## Parameters
| symbol | value | unit | source key + locator | status |
| --- | --- | --- | --- | --- |
| icf B D0 / D+ | 0.05 / 0.95, both 3.5 eV | cm^2/s | plummer2023icf Table 7.3 p.333 (`diff.icf.t73.B.*`) | verified in print |
| icf As D0 / D- | 0.011 / 3.44; 31.0 / 4.15 | cm^2/s / eV | plummer2023icf Table 7.3 p.333 | verified in print |
| icf P D0 / D- / D= | 3.85/3.66; 4.44/4.0; 44.2/4.37 | cm^2/s / eV | plummer2023icf Table 7.3 p.333 | verified in print |
| icf Sb D0 / D- | 0.214/3.65; 15.0/4.08 | cm^2/s / eV | plummer2023icf Table 7.3 p.333 | verified in print |
| icf Table 7.2 intrinsic (B, P, As, Sb, In, Si) | 1.0/3.5; 4.70/3.68; 9.17/3.99; 4.58/3.88; 1.2/3.5; 560/4.76 | cm^2/s / eV | plummer2023icf Table 7.2 p.321 (`diff.icf.t72.*`) | verified in print |
| fair1981 B D0 | 0.037 / 3.46 | cm^2/s / eV | fair1981_ch7 Table 7.2, book p.342 | second-hand |
| fair1981 B D+ prefactor | 0.76 | cm^2/s | fair1981_ch7 Table 7.2 (`diff.fair1981.B.Dplus_pre`) | verified in print |
| fair1981 B D+ energy | 3.46 | eV | fair1981_ch7 Table 7.2 | second-hand |
| fair1981 As D0 | 0.066 / 3.44 | cm^2/s / eV | fair1981_ch7 Table 7.3, book p.344 | second-hand |
| fair1981 As D- prefactor | 12.0 | cm^2/s | fair1981_ch7 Table 7.3 (`diff.fair1981.As.Dminus_pre`) | verified in print |
| fair1981 As D- energy | 4.05 | eV | fair1981_ch7 Table 7.3 | second-hand |
| fair1981 P, Sb | same terms as icf | - | fair1981_ch7 Table 7.3 (Vol I ch03 tab:imp:dsets) | second-hand |
| fahey1989_suprem B | 0.278 + 0.23, both 3.40 eV | cm^2/s | fahey1989 Table IV | second-hand |
| fahey1989_suprem As | 8.0 + 12.8, both 4.05 eV | cm^2/s | fahey1989 Table IV | second-hand |
| fahey1989_suprem P D0 (row a) | 3.84 | cm^2/s | Vol I ch03 tab:imp:dsets ("3.84 for D0") | second-hand |
| fahey1989_suprem P D0 (row b) | as Fair (3.85) | cm^2/s | Vol I appB tab:b-diff ("P and Sb as Fair") | second-hand |
| haddara B prefactor | 7.87 | cm^2/s | haddara2000 eq. 4 p.1978 (`diff.haddara.B.D0_pre`) | verified in print |
| haddara B energy | 3.75 | eV | haddara2000 eq. 4 | second-hand |
| haddara P low-T | 1.71e-3 / 2.81 | cm^2/s / eV | haddara2000 eq. 3, Fig 2 (`diff.haddara.P.lowT_*`) | verified in print |
| haddara B valid range | 850-1000 | C | Vol I ch03 "The sets"; haddara2000 | second-hand |
| n_i(1000 C) anchor | 7.14e18 | cm^-3 | plummer2023icf Table 7.3 example p.333 (`mat.ni.1000C.icf`) | verified in print |
| Morin-Maita prefactor, energy, power | 3.87e16, 0.605, 1.5 | cm^-3 K^-1.5, eV, 1 | repo `diffusivity.py`; registry `mat.ni.MM.*` (status recomputed) | second-hand |

## Benchmarks
Exact constants (`T+273.15`, `k_B=8.617333e-5`), intrinsic, unless noted.

| quantity | expected | tolerance | source or own-calculation script |
| --- | --- | --- | --- |
| D_icf at 1000 C: B, P, As, Sb | 1.397e-14, 1.338e-14, 1.423e-15, 1.822e-15 cm^2/s | TBD | own calc `figures/src/ch02_ch03_checks.py` (Vol I ch03 tab:imp:dratios) |
| D_icf B at 800, 900, 1100 C | 3.657e-17, 9.209e-16, 1.426e-13 | TBD | own calc `figures/src/ch02_ch03_checks.py` |
| Fair/ICF at 1000 C: B, As, P, Sb | 1.15, 1.90, 1.00, 1.00 | TBD | own calc `figures/src/ch02_ch03_checks.py` |
| Fair/ICF As at 800, 900, 1100 C | 3.25, 2.45, 1.54 | TBD | own calc `figures/src/ch02_ch03_checks.py` |
| Fahey/ICF at 1000 C: B, As, P | 1.26, 1.36, 1.00 | TBD | own calc `figures/src/ch02_ch03_checks.py` |
| Haddara/ICF B at 900, 1000 C | 0.66, 0.81 | TBD | own calc `figures/src/ch02_ch03_checks.py` |
| Haddara P eq. 3 / ICF at 1000 C | 0.96 | TBD | own calc `figures/src/ch02_ch03_checks.py` |
| ICF Table 7.3 sum vs Table 7.2 fit at 1000 C | B 0.0 %, P +5.2 %, As -3.3 %, Sb -9.1 % | 0.5 percentage points | Vol I ch03 tab:imp:newtests; own calc `figures/src/F7_diffusivity.py` |
| P has three terms in every set | true | exact | plummer2023icf Table 7.3; fair1981_ch7 Table 7.3 |
| fair1981 B D+ | 0.76 at 3.46 eV | exact (stored value) | fair1981_ch7 Table 7.2 |
| haddara2000 B at 1100 C | refused | exact | Vol I ch03 "The sets" |

## Tests
- `tests/test_diffusivity_sets.py::test_icf_intrinsic_1000C_four_species` (skip until T-I3-1)
- `tests/test_diffusivity_sets.py::test_fair_over_icf_ratios` and `::test_fahey_over_icf_ratios` (skip until T-I3-1; Fahey skip also names T-I3-2)
- `tests/test_diffusivity_sets.py::test_haddara_over_icf_boron` (skip until T-I3-1)
- `tests/test_diffusivity_sets.py::test_icf_table_7_3_sums_vs_table_7_2_documented_gaps`
- `tests/test_diffusivity_sets.py::test_phosphorus_three_terms_all_sets`
- `tests/test_diffusivity_sets.py::test_fair1981_boron_dplus_is_0p76`
- `tests/test_diffusivity_sets.py::test_haddara_refuses_outside_850_1000C`
- `tests/test_diffusivity_sets.py::test_sets_never_mixed` and `::test_unknown_set_raises`

## Open items
- C-05 (settled in register): Fair three-term P; B D+ 0.76 (not 0.72). Default `icf`.
- C-27 (settled): As 0.066/12.0 is `fair1981`; OCW 22.9/4.1 set is unlocated and must not be registered.
- C-21 (settled): ICF boron in both process repos.
- C-30 (settled as limitation): Haddara overlay only, no refit; default `icf`.
- C-06 (partly settled): no measured junction-depth dataset; no calibration claim.
- T-I3-1: tolerances for the own-calc D values and ratios are not stated in Vol I.
- T-I3-2 (proposed new register entry): Fahey P D0 is 3.84 in Vol I ch03 tab:imp:dsets but "as Fair" (3.85) in appB tab:b-diff; both rows kept; needs a read of fahey1989 Table IV.
- T-I3-3: the valid temperature range of the Haddara P low-T fit is not given in Vol I; refusal bounds for it are missing.
- Fair D0 values, all Fahey values and the Haddara B energy are registry `unverified`.

## Acceptance (2026-12-02)
Status set to accepted by the assistant under the maintainer's delegation, 2026-12-02 (the maintainer asked for open items to be resolved on judgement from the plan's research). Basis: every benchmark row now has a source or a named own-calculation script, and each open item above is resolved as listed here. Tolerances: rows marked TBD, not stated or blank take the class in `specs/README.md` (Tolerance classes, from tcad-plan `notes/TOLERANCES.md`); stated tolerances are unchanged.

- C-05, C-27, C-21, C-30, C-06: as listed; default `icf`.
- T-I3-1: own-calc D values and ratios take class T2.
- T-I3-2: settled by the maintainer (2026-12-01: adopt the published value, 3.84), D-2, register C-45: `fahey1989_suprem` P D0 = 3.84.
- T-I3-3: the Haddara overlay refuses outside the temperature range read on the paper's page; until that page is read in the I3 task, only the boron overlay is enabled and the P low-T fit is not exposed (D-7).
- Unverified registry values (Fair D0, Fahey, Haddara energy) are labelled second-hand in PROVENANCE; tests assert T1 against the registry digits, not a verification claim.

## Implementation (2026-12-02)
- `src/implant_diffusion/diffusivity.py`: frozen `DiffusivitySet` objects in `DIFFUSIVITY_SETS` (`icf` default, `fair1981`, `fahey1989_suprem` with P D0 3.84 per D-2, `haddara2000` boron only per D-7); `get_set`, `set_banner`; `intrinsic_diffusivity`, `effective_diffusivity` and `_component` take `set=`. Refusals raise `DiffusivitySetError` (unknown set, species absent, Haddara boron outside 850-1000 C, Haddara carrier ratio other than 1) or TypeError (anything but one set name). P has three terms in every set that carries it; Table 7.2 stays a cross-check table, not a set. `TABLE_7_3` is the icf table for extrinsic.py and predep.py.
- Tests: `tests/test_diffusivity_sets.py` (all spec test names, plus registry-digit T1 checks, species-absent and intrinsic-only refusals, `TABLE_7_3` identity). Skip: `test_haddara_phosphorus_over_icf_1000C`, open T-I3-3 / D-7 / C-30 (the paper's text gives no P low-T range; pages read, see D-13).
- Expected values reproduced by running tcad-plan `figures/src/ch02_ch03_checks.py` and `figures/src/F7_diffusivity.py` (read-only copies with local paths). No numeric legacy output changes; self-tests print the set name.
- Status words in PROVENANCE follow the registry's current verification (D-14). Decisions: D-13, D-14.
