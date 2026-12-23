Milestone: I8
Status: implemented
# electrical: Caughey-Thomas (legacy default, clamped at 1e20) and Masetti as named mobility sets

## Purpose
Make mobility a named set in `electrical.py`: `caughey_thomas1967` (legacy default, the model behind ICF Fig. 7.15 and the 867/900 check, clamped at its 1e20 validity) and `masetti1983` (new), and name the model in every output and in the structure sidecar. Serves milestone I8, gate V2 (Vol I ch05 tab:ms-imp; ch03 sec:imp:electrical and its decision box; appB device rows).

## Equations
1. `Rs = [q integral_0^xj mu(N(x)) (N(x) - N_B) dx]^-1` (plummer2023icf eq. 7.4; eq. 7.3 for a uniform layer).
2. Caughey-Thomas: `mu = mu_min + (mu_max - mu_min) / [1 + (N/N_ref)^alpha]` (caughey1967 eq. 1, Table I).
3. Masetti electrons (As, P): `mu_n = mu0 + (mu_max - mu0)/[1 + (n/C_r)^alpha] - mu1/[1 + (C_s/n)^beta]` (masetti1983 eq. 1).
4. Masetti holes (B): `mu_p = mu0 exp(-p_c/p) + mu_max/[1 + (p/C_r)^alpha] - mu1/[1 + (C_s/p)^beta]`; hole mu_max not reduced by mu0 (masetti1983 eq. 4).

## Interface
- `mobility(species_or_carrier, N_cm3, model="caughey_thomas1967"|"masetti1983")`; Masetti electrons need the donor species (As or P) to pick the row.
- `sheet_resistance_ohm_sq(x_um, c_cm3, background_cm3, mobility)`, `junction_depth_um(...)` unchanged.
- Units: N cm^-3, mu cm^2/Vs, x um, Rs ohm/sq.
- Errors: unknown model; Masetti electron call without donor species; N > 1e20 with CT: clamp and warning into the sidecar (repo behaviour, `CT_VALID_MAX_CM3`); Masetti validity bound not defined (see Open items).
- Model name returned with every result and written to sidecar `parameter_sets.mobility` (I9).

## Parameters
| symbol | value | unit | source key + locator | status |
| --- | --- | --- | --- | --- |
| CT electrons mu_max, mu_min, alpha, N_ref | 1330, 65, 0.72, 8.5e16 | cm^2/Vs, -, cm^-3 | caughey1967 Table I p.2192 (`dev.ct.elec.*`) | verified in print |
| CT holes mu_max, mu_min, alpha, N_ref | 495, 47.7, 0.76, 6.3e16 | cm^2/Vs, -, cm^-3 | caughey1967 Table I p.2192 (`dev.ct.holes.*`) | verified in print |
| CT validity / clamp | 1e20 | cm^-3 | caughey1967 (stated 10 %); repo `electrical.py` | second-hand |
| Masetti As: mu0, mu_max, mu1, C_r, C_s, alpha, beta | 52.2, 1417, 43.4, 9.68e16, 3.43e20, 0.680, 2.00 | cm^2/Vs, cm^-3 | masetti1983 Table I p.766 (`dev.masetti.elec_As.*`) | verified in print |
| Masetti P: same order | 68.5, 1414, 56.1, 9.20e16, 3.41e20, 0.711, 1.98 | cm^2/Vs, cm^-3 | masetti1983 Table I p.766 | verified in print |
| Masetti B: mu0, mu_max, mu1, C_r, C_s, beta | 44.9, 470.5, 29.0, 2.23e17, 6.10e20, 2.00 | cm^2/Vs, cm^-3 | masetti1983 Table I p.766 | verified in print |
| Masetti B alpha (glyph blotted) | 0.719 | 1 | masetti1983 Table I; inferred from 160.3 (`dev.masetti.holes.alpha`) | second-hand |
| Masetti B p_c (exponent blotted) | 9.23e16 | cm^-3 | masetti1983 Table I; inferred (`dev.masetti.holes.pc`) | second-hand |
| Masetti B C_s, competing (not default) | 5.10e20 | cm^-3 | Build Spec, OCR misreading per Vol I ch03 (C-07) | second-hand |
| Masetti As C_s, competing (not default) | 3.34e20 | cm^-3 | "not in the paper" per Vol I ch03 (C-07) | second-hand |

## Benchmarks
| quantity | expected | tolerance | source or own-calculation script |
| --- | --- | --- | --- |
| CT at 1e15: n, p | 1280.39, 476.60 cm^2/Vs | as in module | repo `electrical.py` (C-08); Vol I ch03 tab:imp:newtests |
| Masetti holes at 1e18 | 160.31 cm^2/Vs | TBD | own calc `figures/src/F14_mobility.py` (appB) |
| Masetti electrons at 1e18: As, P | 283.8, 277.0 cm^2/Vs | TBD | own calc `figures/src/F14_mobility.py` |
| CT at 1e18: holes, electrons | 96.5, 248.3 cm^2/Vs | TBD | own calc `figures/src/F14_mobility.py` |
| CT vs Masetti holes at 1e18 | -39.8 % (ratio 1.66) | TBD | own calc `figures/src/F14_mobility.py` (appB) |
| Masetti -> mu_max at low N | holes 470.5, electrons mu_max of row | TBD | masetti1983 eqs. 1, 4 (limit) |
| well-design layer Rs, CT | 867 ohm/sq (printed 900, 3.7 %) | as in module | repo `electrical.py` self-tests 4, 5; plummer2023icf |
| eq. 7.4 vs 7.3 uniform slab | 780.2710 vs 780.2747 (4.7e-6) | as in module | repo `electrical.py` self-test 1 |
| CT clamp above 1e20 | clamped, warning emitted | exact | repo `electrical.py` |
| default model | `caughey_thomas1967` | exact | Vol I ch03 decision box |

## Tests
- `tests/test_mobility.py::test_caughey_thomas_1280_476_at_1e15`
- `tests/test_mobility.py::test_masetti_hole_160p31_at_1e18` (skip until T-I8-1; names C-07)
- `tests/test_mobility.py::test_masetti_electrons_as_p_at_1e18`, `::test_ct_at_1e18_and_ratio_to_masetti` (skip until T-I8-1)
- `tests/test_mobility.py::test_masetti_low_doping_limit_mu_max`
- `tests/test_mobility.py::test_ct_clamp_warns_above_1e20`, `::test_default_model_is_caughey_thomas`, `::test_model_name_in_every_result`
- `tests/test_electrical.py::test_electrical_check_1..9` (from I1)

## Open items
- C-07 (open in register; print read per Vol I ch03): default B C_s 6.10e20, As C_s 3.43e20; boron alpha 0.719 and p_c 9.23e16 are inferences from 160.3 (alpha 0.709 gives 161.65, 0.729 gives 158.98, Vol I ch03 own calc, no script named).
- C-08 (settled): CT Table I matches repo.
- T-I8-1: tolerances for the Masetti and CT-at-1e18 own-calc rows not stated in Vol I.
- T-I8-2: Masetti validity range / clamp not given in Vol I; no bound is applied until the maintainer sets one.
- C-11, C-31: doping above 1e20 is outside the project's validity (`PROVENANCE.md` "Where the doping limits apply").

## Acceptance (2026-12-02)
Status set to accepted by the assistant under the maintainer's delegation, 2026-12-02 (the maintainer asked for open items to be resolved on judgement from the plan's research). Basis: every benchmark row now has a source or a named own-calculation script, and each open item above is resolved as listed here. Tolerances: rows marked TBD, not stated or blank take the class in `specs/README.md` (Tolerance classes, from tcad-plan `notes/TOLERANCES.md`); stated tolerances are unchanged.

- C-07: settled for this repo (D-6): Masetti boron alpha 0.719 and p_c 9.23e16 are labelled `own calculation` (inferred from the printed 160.3 because the print is blotted); B C_s 6.10e20 and As C_s 3.43e20 as listed.
- T-I8-1: Masetti and CT-at-1e18 rows take T2.
- T-I8-2 (D-6): no clamp on Masetti; a warning above 1e20 cm^-3 (project validity, C-11/C-31), same threshold as the CT clamp.
- Default model stays `caughey_thomas1967`.

## Implementation (2026-12-02)
- Code: `electrical.py`: `mobility(species_or_carrier, N, model=)` returns `MobilityResult` (mu_cm2Vs, model, carrier, row, warnings); `mobility_model()` gives a named callable for `sheet_resistance_ohm_sq` (unchanged); `MASETTI_1983` rows B, As, P; `DEFAULT_MOBILITY_MODEL = "caughey_thomas1967"`; `MobilityWarning` above 1e20 cm^-3 (CT clamped, Masetti not); `mobility_banner()` printed by the self-test. The legacy `caughey_thomas_mobility` is unchanged apart from a `.model` attribute.
- Decisions: D-23 (result type, named callable, Masetti "p" = boron row, antimony and indium refused under Masetti, competing C_s not carried, warnings returned as sidecar text, banner line).
- Tests: `tests/test_mobility.py` (the eight listed tests, none skipped: the Acceptance sets T2 for T-I8-1, plus `test_mobility_refusals` and `test_named_models_in_sheet_resistance`); `tests/test_electrical.py` checks 1-9 unchanged.
- Numbers (own calculation, this module, agreeing with `figures/src/F14_mobility.py` to the quoted digits): CT 1e15 n 1280.394, p 476.598; CT 1e18 holes 96.451, electrons 248.345; Masetti 1e18 holes 160.312, As 283.783, P 276.962; Masetti / CT holes 1.6621 (-39.84 %); low-N limits at 1e10: 470.498, 1416.976, 1413.985. Well-design layer: CT 866.5 ohm/sq (printed 900), Masetti 570.6 ohm/sq (reported, not asserted).
- Legacy printed output: one added banner line in electrical.py (listed in D-23); nothing else changed. The sidecar field `parameter_sets.mobility` is written in I9.
