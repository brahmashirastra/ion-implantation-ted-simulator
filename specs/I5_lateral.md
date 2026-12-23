Milestone: I5
Status: implemented
# lateral: 2D masked implant with Furukawa-style erfc and typed lateral parameter

## Purpose
Add `lateral.py`: the separable 2D masked-implant model (depth profile times a lateral erfc factor) with two distinct, non-interchangeable lateral parameters, `sigma_x` (Cartesian, goes into the erfc) and `dR_perp` (radial; `sigma_x = dR_perp/sqrt(2)`). The default lateral source is not settled (C-13, C-41); a placeholder value is allowed only with a `status: placeholder` flag. Serves milestone I5, gate V2 (Vol I ch05 tab:ms-imp; ch03 sec:imp:2d; appB tab:b-ted).

## Equations
1. Single edge at x=0 (mask x<0): `C(x,y) = C1D(y) * 0.5 erfc(-x / (sqrt(2) sigma_x))` (furukawa1972; Vol I ch03 eq:imp:edge; ICF eqs. 8.20-8.21 same structure, plummer2023icf).
2. Opening of half-width a: `C = C1D(y) * 0.5 [erfc((x-a)/(sqrt(2) sigma_x)) - erfc((x+a)/(sqrt(2) sigma_x))]` (Vol I ch03 eq:imp:opening).
3. `<dX> = dR_perp / sqrt(2)` (furukawa1972 p.142).
4. Hobler `sigma_x(z, E)`, `beta_x(z, E)` (hobler1987 eqs. 10-11, Tables 5-6), offered as cross-check/alternative only.
5. Standard normalised erfc (Furukawa's erfc lacks the 2/sqrt(pi) normalisation; Vol I ch03).

## Interface
- `lateral_factor(x_um, *, sigma_x=None, dR_perp=None, source, a_um=None)`; exactly one of `sigma_x`, `dR_perp`; each source declares which it supplies.
- Sources: `furukawa1972` (supplies `sigma_x` = <dX>, tabulated energies only, interpolation rule open), `hobler1987` (supplies `sigma_x(z)`), `placeholder` (caller value, flagged).
- Units: x, y, sigma in um at the API (Furukawa table data in Angstrom converted on load).
- Errors: both or neither lateral keyword; keyword not matching the source; Hobler sigma_x <= 0 (e.g. B 100 keV z'=2) refused, no extrapolation; tilt != 0 refused (recipe schema).
- Output carries the source name and, for placeholders, `status: placeholder` into the sidecar warnings (I9; 2D output is schema 1.1).

## Parameters
| symbol | value | unit | source key + locator | status |
| --- | --- | --- | --- | --- |
| <dX> P 40 keV | 175 | Angstrom | furukawa1972 Table I(a), JJAP 11 p.138 (`imp.furukawa.dX.P.40keV`) | verified in print |
| <dX> P 60 keV | 249 | Angstrom | furukawa1972 Table I(a) | verified in print |
| <dX> P 100 keV | 393 | Angstrom | furukawa1972 Table I(a) | verified in print |
| <dX> As 100 keV | 146 | Angstrom | furukawa1972 Table I(a) | verified in print |
| <dX> B 100 keV | 1267 | Angstrom | furukawa1972 Table I(a) | verified in print |
| Hobler coefficients, Tables 1, 2, 5 | as transcribed | - | hobler1987; refs/sources_C_process.md 4c (via C-41) | second-hand |
| bell-shape bound for lateral Pearson | beta_x >= 2 | 1 | bowyer1996 (Vol I ch03 open item) | second-hand |
| edge half-peak tolerance | 1e-12 | relative | Vol I ch03 "Acceptance tests" (1) | design choice |

## Benchmarks
| quantity | expected | tolerance | source or own-calculation script |
| --- | --- | --- | --- |
| C(0,y)/C1D(y) for any sigma_x | 0.5 | 1e-12 | Vol I ch03 acceptance test (1); eq. 1 |
| lateral integral over opening | equals opening width 2a | up to the mask-edge half cell | Vol I ch03 acceptance test (2) |
| 0.1/0.01/0.001 distances, P 50 keV, sigma 31 nm placeholder | 39.7, 72.1, 95.8 nm, linear in sigma | TBD | own calc `figures/src/F9_masked_implant.py` |
| `sigma_x` and `dR_perp` not interchangeable | wrong keyword raises | exact | Vol I ch03 acceptance test (4) |
| placeholder flag propagates | `status: placeholder` in output | exact | Vol I ch03 acceptance test (5) |
| furukawa1972 sigma_x at P 40/60/100 keV | 17.5 / 24.9 / 39.3 nm | exact (stored value, unit conversion) | furukawa1972 Table I(a) |
| Hobler B 100 keV z'=2 | refused (sigma negative) | exact | Vol I ch03 open item; hobler1987 |

## Tests
- `tests/test_masking.py::test_mask_edge_is_half_peak`
- `tests/test_lateral.py::test_opening_dose_conserved`
- `tests/test_masking.py::test_lateral_decades_scale_linearly_with_dRperp` (skipped until tolerance set, T-I5-3)
- `tests/test_lateral.py::test_sigma_x_vs_dRperp_not_interchangeable`
- `tests/test_lateral.py::test_placeholder_flag_in_output`
- `tests/test_lateral.py::test_furukawa_table_values_p_40_60_100keV`
- `tests/test_lateral.py::test_hobler_negative_sigma_refused`
- `tests/test_lateral.py::test_furukawa_interp_p50keV_21p2nm` and `::test_hobler_sigma_x_z1_appB_values` (both skipped, name T-I5-1/T-I5-2 and C-41)

## Open items
- C-13 (partly settled) and C-41 (open): convention and default lateral source undecided. Vol I proposal: Gibbons column 6 once its convention is known, Hobler as cross-check; until then no default, placeholder only with flag. Decision must go to `DECISIONS.md` (Vol I ch03 gate item 4).
- C-42 (open): SRIM lateral straggling definition; SRIM lateral numbers not used.
- C-33: Furukawa and Bowyer citation details per refs.bib.
- T-I5-1: Furukawa interpolated sigma_x P 50 keV = 21.2 nm (and 30.0 nm x sqrt2) is own calc with no script named, and the interpolation rule (linear, Vol I ch03) is not yet a spec decision; row cannot be a benchmark yet.
- T-I5-2: Hobler sigma_x at z'=1: B 100 = 90, P 50 = 23.5, P 100 = 40.1, As 100 = 17.5 nm; Hobler Rp(100 keV): B 0.313, P 0.129, As 0.0676 um (appB tab:b-ted, "own calc on transcribed coefficients", no script, second reader pending). Not benchmarks until a script and a second reading exist; Tables 3, 4, 6 not copied.
- T-I5-3: tolerance for the decades row not stated.
- The 31 nm "dR_perp" of the blueprint has no source; it is not a parameter of this spec, only the flagged placeholder input of the F9 figure.

## Acceptance (2026-12-02)
Status set to accepted by the assistant under the maintainer's delegation, 2026-12-02 (the maintainer asked for open items to be resolved on judgement from the plan's research). Basis: every benchmark row now has a source or a named own-calculation script, and each open item above is resolved as listed here. Tolerances: rows marked TBD, not stated or blank take the class in `specs/README.md` (Tolerance classes, from tcad-plan `notes/TOLERANCES.md`); stated tolerances are unchanged.

- C-13 and C-41: settled (D-5). The Gibbons lateral column is 1.425-1.430 x Furukawa <dX> for P at 40, 60, 100 keV (sqrt 2 within 1.1 %; gibbons1975_si_sheets p24 read from the page image 2026-12-02), so Gibbons gives the radial dR_perp; the Cartesian sigma in the erfc is dR_perp/sqrt(2) (Furukawa p.142). Default lateral source: Gibbons column / sqrt(2); Hobler is a named alternative only after a second reading of its Tables 3, 4, 6 (not part of I5 acceptance).
- C-42: SRIM lateral numbers not used.
- T-I5-1: Furukawa interpolation is linear between table energies with refusal outside them; own calculation tcad-plan `figures/src/lateral_spread.py` gives 21.2 nm (x sqrt2 30.0 nm); tolerance T2.
- T-I5-2: Hobler numbers stay a printed cross-check (second-hand coefficients), not asserted.
- T-I5-3: decades row T2.
- The 31 nm blueprint value is Gibbons' radial 30.4 nm; it is never used as a Cartesian sigma.

## Implementation (2026-12-02)
- `src/implant_diffusion/lateral.py`: `lateral_factor(x_um, *, sigma_x=None, dR_perp=None, source, a_um=None, tilt_deg=0.0)` (eq 1, or eq 2 with `a_um`) returns (factor, info); info carries source, keyword, `sigma_x_um`, `dR_perp_um`, status word and warnings (`status: placeholder ...` for a placeholder, for the I9 sidecar). `masked_implant_2d` (C1D(y) x factor), `resolve_sigma_x`, `lateral_distance_um` (eq 1 inverted). Sources: `gibbons1975` (default, `DEFAULT_LATERAL_SOURCE`; supplies dR_perp; 16 registry rows, log-log between 20-150 keV), `furukawa1972` (sigma_x, Table I(a), linear between table energies), `hobler1987` (sigma_x at a caller z', second-hand, cross-check), `placeholder` (either keyword, flagged). `lateral_parameter(source, species, E, z_over_rp=None)` returns the keyword a table supplies. Refusals: both or neither keyword, wrong keyword for the source, unknown source, non-positive value, energy outside a table, Hobler outside 10-300 keV or sigma_x <= 0, tilt != 0. `source` has no default (D-19).
- Tests: `tests/test_masking.py::test_mask_edge_is_half_peak`, `::test_lateral_decades_scale_linearly_with_dRperp` (T2, runs: T-I5-3 resolved); `tests/test_lateral.py::test_opening_dose_conserved`, `::test_sigma_x_vs_dRperp_not_interchangeable`, `::test_placeholder_flag_in_output`, `::test_furukawa_table_values_p_40_60_100keV`, `::test_furukawa_interp_p50keV_21p2nm` (T2, runs: T-I5-1 resolved), `::test_gibbons_default_source_values_and_range`, `::test_hobler_negative_sigma_refused`; `::test_hobler_sigma_x_z1_appB_values` skipped (T-I5-2, C-41).
- Numbers reproduced: Furukawa P 50 keV 21.2 nm (x sqrt2 29.98 nm); decades 39.73 / 72.12 / 95.80 nm for the 31 nm placeholder; Hobler B 100 keV z'=2 -13.3 nm refused; Hobler z'=1 cross-check 90.4 / 23.5 / 40.1 / 17.5 nm (not asserted). Gibbons P 40 / 60 keV interpolated 0.02513 / 0.03570 um against the sheet's 0.0250 / 0.0356 (D-19).
- Decisions: D-19. Legacy printed output byte-identical (no legacy module changed).
