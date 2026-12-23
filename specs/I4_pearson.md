Milestone: I4
Status: implemented
# profiles: Pearson types II and V added to I, III, IV, VI, VII

## Purpose
Add the two missing Pearson densities (Type II, Ashworth eq. 13; Type V, eq. 16) to the dispatcher so no type falls back to a Gaussian for want of a builder; keep every existing refusal and the "return the model name used" rule. Neither type is selected by an implant carried in the repo (completeness, not capability). Serves milestone I4, gate V2 (Vol I ch05 tab:ms-imp; ch03 "Pearson distributions"; appB tab:b-ted).

## Equations
1. Pearson ODE `df/dy = (y - a) f / (b0 + b1 y + b2 y^2)`, `y = x - Rp`, with `a = b1 = -gamma sigma (beta+3) C`, `b0 = -sigma^2 (4 beta - 3 gamma^2) C`, `b2 = -(2 beta - 3 gamma^2 - 6) C`, `C = [2(5 beta - 6 gamma^2 - 9)]^-1` (ashworth1990 eqs. 3-4; Vol I ch03 eq:imp:pearson).
2. Type boundaries: Gaussian gamma=0, beta=3; I: gamma!=0, gamma^2+1 <= beta < 3+1.5 gamma^2; II: gamma=0, 1 <= beta < 3; III: beta = 3+1.5 gamma^2; V: beta = [39 gamma^2 + 48 + 6 (gamma^2+4)^1.5] / (32 - gamma^2); IV: 0 < gamma^2 < 32 above V; VI between III and V; VII: gamma=0, beta>3 (ashworth1990; Vol I ch03).
3. Type II: `f = K (A^2 - y^2)^m`, `A = (-b0/b2)^0.5`, `m = 1/(2 b2)`, support |y| <= A (ashworth1990 eq. 13).
4. Type V (b1^2 = 4 b0 b2): `f = K (1 + y/A)^-p exp[A(2-p)/(y+A)]`, `p = -1/b2`, `A = b1/(2 b2)`, support 1 + y/A >= 0 (ashworth1990 eq. 16).
5. K fixed by normalising the dose on the supplied grid (repo convention for Pearson builders, `PROVENANCE.md` Conventions).

## Interface
- `build_profile(x_um, dose_cm2, rp_um, drp_um, gamma, beta, model="pearson")` returns profile and model name; `classify_pearson_type(gamma, beta)` returns one of Gaussian, I-VII.
- Units: x, Rp, sigma in um; dose cm^-2; output cm^-3.
- Errors (kept): deep boron |gamma| > 1.2 refused; points outside any type region refused; extrapolation outside range tables refused. Type V is a boundary curve: the tolerance for "on the curve" is open (T-I4-2).
- Range sets accepted: `icf_table_8_1`, `gibbons1975`, `trim_low_energy` (Vol I ch03 tab:imp:steps); infinite-range moments where the surface concentration is not negligible.

## Parameters
| symbol | value | unit | source key + locator | status |
| --- | --- | --- | --- | --- |
| Rp (Fig. 3 test set, 100 keV As, a-Si) | 6.956e-2 | um | ashworth1990 Fig. 3, J Phys D 23 p.871-873 (`imp.ashworth.fig3.Rp`) | second-hand |
| sigma | 2.583e-2 | um | ashworth1990 Fig. 3 (`imp.ashworth.fig3.sigma`) | second-hand |
| gamma | 0.4267 | 1 | ashworth1990 Fig. 3 (`imp.ashworth.fig3.gamma`) | second-hand |
| beta | 3.111 | 1 | ashworth1990 Fig. 3 (`imp.ashworth.fig3.beta`) | second-hand |
| deep-boron refusal | abs(gamma) > 1.2 | 1 | repo `PROVENANCE.md` Conventions; Vol I ch03 | second-hand |
| B 40 keV infinite-range gamma (vs TRIM surface) | -0.6856 (vs -0.3530) | 1 | repo `range_tables.py` self-tests 8, 14 | second-hand |

## Benchmarks
| quantity | expected | tolerance | source or own-calculation script |
| --- | --- | --- | --- |
| Fig. 3 anchor classification | Type I | exact (category) | ashworth1990 Fig. 3 |
| Ashworth four anchors | As 0 deg I; As 45 deg IV; B 40 keV 0 deg VI; B 45 deg IV | exact | repo `range_tables.py` self-tests 6, 7 |
| classification walk at gamma=-0.5 | I, III, VI, V, IV | exact | repo `profiles.py` self-test 3b |
| Type II moment round trip | returns input (Rp, sigma, gamma=0, beta) | TBD | test vector not in Vol I (see Open items) |
| Type V moment round trip | returns input moments | TBD | test vector not in Vol I (see Open items) |
| Type II / V no longer fall back to Gaussian | model name "pearson_II" / "pearson_V" | exact | Vol I ch03 "Add types II and V" |
| existing type round trips and Gibbons Tables 4.2, 4.3 | unchanged | as in module | repo `profiles.py` self-tests 1-5, 4a-4k |

## Tests
- `tests/test_profiles.py::test_pearson_ii_v_moment_roundtrip` (Vol I ch03 tab:imp:newtests; skipped until test vectors and tolerance set, names T-I4-1, C-14)
- `tests/test_profiles.py::test_ashworth_fig3_anchor_is_type_i`
- `tests/test_profiles.py::test_type_ii_v_have_builders_no_gaussian_fallback`
- `tests/test_profiles.py::test_classification_walk_gamma_minus_0p5`
- `tests/test_range_tables.py::test_ashworth_four_anchor_types`
- `tests/test_profiles.py::test_deep_boron_refused`

## Open items
- C-14 (register: settled, eqs. 13, 16 and Fig. 3 read from page images); the constants registry still marks the Fig. 3 moments `unverified`, so they stay second-hand here until the registry row is updated.
- T-I4-1: no Type II or Type V moment test vector and no round-trip tolerance in Vol I; ch06 rule: the spec cannot be accepted until the maintainer supplies them (or names the existing round-trip tolerance as the one to reuse).
- T-I4-2: tolerance for deciding that (gamma^2, beta) lies on the Type V curve is not stated.
- Gibbons universal kurtosis bias (+5.7 % to +7.7 %, two TRIM runs) stays an open item of Vol I ch03; not touched here.

## Acceptance (2026-12-02)
Status set to accepted by the assistant under the maintainer's delegation, 2026-12-02 (the maintainer asked for open items to be resolved on judgement from the plan's research). Basis: every benchmark row now has a source or a named own-calculation script, and each open item above is resolved as listed here. Tolerances: rows marked TBD, not stated or blank take the class in `specs/README.md` (Tolerance classes, from tcad-plan `notes/TOLERANCES.md`); stated tolerances are unchanged.

- C-14: settled; the Fig 3 moments are verified-image in the registry (VP1201b), so the Type I vector is `verified in print` (second-hand in this repo until cited by key and page).
- T-I4-1 (D-8): Type II and Type V vectors are own constructions: Type II gamma = 0, beta = 2.5; Type V a point computed on the curve from gamma = 0.5. Round trip: numerically integrated mean, variance, skewness, kurtosis of the density match the inputs to relative 1e-6 (T7), unit area to 1e-8.
- T-I4-2: a point is on the Type V curve when |b1^2 - 4 b0 b2| <= 1e-9 * max(b1^2, |4 b0 b2|) (T6-style identity, D-8).
- Gibbons kurtosis bias: unchanged open item of Vol I ch03.

## Implementation (2026-12-02)
- `src/implant_diffusion/profiles.py`: `PearsonII` (Ashworth eq 13) and `PearsonV` (eq 16), both read on the page image (ashworth1990 PDF p.4) and normalised on the supplied grid (eq 5 of this spec); `on_type_v_curve` with `TYPE_V_REL_TOL = 1e-9` (T-I4-2), used by `classify_pearson_type` and by `PearsonV`; `build_profile` dispatches all seven types, returns `pearson_ii` / `pearson_v` with `pearson_type` "II" / "V" (D-17), refuses "outside" moments and Type II below the eq 10 bell-shape floor (D-16), names the Gaussian point `gaussian` (D-17). A builder whose support leaves the grid still returns a named Gaussian (unchanged). Deep boron stays refused by the two three-moment builders (D-16).
- Tests: `tests/test_profiles.py` `test_pearson_ii_v_moment_roundtrip` (three cases: II at gamma 0, beta 2.5; V on the curve at gamma +0.5 and -0.5; not skipped, D-8, D-15), `test_ashworth_fig3_anchor_is_type_i`, `test_type_ii_v_have_builders_no_gaussian_fallback`, `test_classification_walk_gamma_minus_0p5`, `test_deep_boron_refused`, and three tests of the refusals and names (`test_outside_any_type_region_refused`, `test_type_ii_below_bell_shape_floor_refused`, `test_gaussian_point_is_named_gaussian_not_fallback`); `tests/test_range_tables.py::test_ashworth_four_anchor_types`. Existing self-tests 1-5, 4b-4k and range_tables 6, 7 unchanged and passing; legacy printed output byte-identical.
- Numbers reproduced (own calculation, D-15): Type II round trip, errors of mean, variance, skewness and kurtosis printed as 0.0e+00, closed-form area 1 - 4e-16; Type V at gamma +0.5, beta 3.4746329677677217 (= beta_type_iv_floor(0.5)), p = 68.98, A = 8.123 sigma: moments to 3e-15, area to 5e-14; Type V at gamma -0.5: moments to 6e-15, area to 5e-14. Fig. 3 test vector (Rp 6.956e-2 um, sigma 2.583e-2 um, gamma 0.4267, beta 3.111) classifies Type I, verified in print on ashworth1990 PDF p.5 in this task (D-18). Four anchors: As 0 deg I, As 45 deg IV, B 40 keV 0 deg VI, B 45 deg IV. Deep boron: 7 Gibbons entries (boron 120-1000 keV) refused by both three-moment builders.
- Decisions: D-15 (test placement, unit area), D-16 (refusals), D-17 (model names), D-18 (status words, Type V membership in code, layout split deferred).
