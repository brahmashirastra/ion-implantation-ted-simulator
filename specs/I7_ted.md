Milestone: I7
Status: implemented
# TED: ICF closed forms kept; optional caller-supplied S(t) hook with no default numbers

## Purpose
Keep the ICF transient-enhanced-diffusion closed forms (`ted.py`, `ted_anneal.py`) as the default, keep Stolk's 1.38 eV only as a named sensitivity set, and add a hook that accepts a caller-supplied `S(t, x)` multiplying the intrinsic diffusivity, with no default numbers (the blueprint's S_peak=100, tau=300 s have no source). Serves milestone I7, gate V2 (Vol I ch05 tab:ms-imp; ch03 sec:imp:ted; appB tab:b-ted).

## Equations
1. `S = C_max/C* = 1/(4 pi a^3 C_I0) exp(-(E_b - E_F)/kT) = 1.22e-2 exp(+1.19 eV/kT)` (plummer2023icf eq. 8.43, p.406; PDG eqs. 8.40-8.43 numbering, C-34).
2. `tau = 4 pi a^3 Rp Q / d_I0 exp((E_b + E_m)/kT)`; for 100 keV P, Q = 5e13: `tau = 3.08e-15 exp(3.57/kT)` s (plummer2023icf eq. 8.47 and unnumbered example p.408, Fig. 8.40).
3. `(Dt)_eff = D_A Q Rp / (f_I D_self C_Si)` (plummer2023icf eq. 8.48).
4. Per-species enhancement with f_I (plummer2023icf eq. 7.52, Table 7.4).
5. Hook: `D(t, x) = S_user(t, x) * D_intrinsic` (Vol I ch03 "The optional S(t) hook"; no equation from a source).

## Interface
- `supersaturation(temp_C, set="icf"|"stolk1997_E311")`, `tau_enhanced_s(temp_C, rp_cm, dose_cm2, depth_cm=None)`, `anneal_with_ted(..., model="box"|"depth", vacancy="frozen"|"steady_state", supersaturation_override=None, supersaturation=None)`.
- `supersaturation` hook: `{callable: f}` or `{from_file: path}`; absent means closed forms; there is no built-in S(t). Provenance label is caller-supplied text recorded in the sidecar.
- `supersaturation_override`: the number from oxidation's `thermal_history.json` (Vol I ch01), not an import.
- TED x concentration-dependent D coupling: available, off by default.
- Units: T C, t s, Rp cm (legacy signature), dose cm^-2.
- Errors: species without Table 7.4 f_I refused; mixing 1.38 eV with 3.8 eV refused; hook returning negative or non-finite S raises; hook and override together raise.

## Parameters
| symbol | value | unit | source key + locator | status |
| --- | --- | --- | --- | --- |
| S prefactor | 1.22e-2 | 1 | plummer2023icf p.406 (`ted.icf.S_pre`) | verified in print |
| S energy (default) | 1.19 | eV | plummer2023icf p.406 (`ted.icf.S_Ea`) | verified in print |
| E_F | 2.96 | eV | plummer2023icf p.406 (`ted.icf.Ef`) | verified in print |
| E_b | 1.77 | eV | plummer2023icf p.406 (`ted.icf.Eb`) | verified in print |
| tau prefactor (100 keV P, 5e13) | 3.08e-15 | s | plummer2023icf p.408 (`ted.icf.tau_pre`) | verified in print |
| tau energy E_b+E_m | 3.57 | eV | plummer2023icf / stolk1997 p.6047 (`ted.icf.tau_Ea`) | second-hand |
| a | 2.7e-8 | cm | plummer2023icf worked example (Vol I ch03) | second-hand |
| C_I0 | 33e22 | cm^-3 | plummer2023icf worked example (Vol I ch03) | second-hand |
| d_I | 51 exp(-1.8/kT) | as printed (unit not stated in Vol I) | plummer2023icf worked example (Vol I ch03) | second-hand |
| f_I self | 0.6 | 1 | plummer2023icf Table 7.4 p.343 (`diff.icf.t74.fI.Si`) | verified in print |
| f_I B, P, As, Sb | 1.0, 1.0, 0.4, 0.02 | 1 | plummer2023icf Table 7.4 (`diff.icf.t74.fI.*`) | verified in print |
| D_self | 560 exp(-4.76/kT) | cm^2/s | plummer2023icf Table 7.2 p.321 (`diff.icf.t72.Si.*`) | verified in print |
| C_Si (diffusion) | 5.0e22 | cm^-3 | plummer2023icf via Vol I ch01 (`mat.Nsi.diffusion`) | second-hand |
| E_311 (sensitivity set only) | 1.38 | eV | stolk1997 p.6047 (`ted.stolk1997.E311`) | second-hand |
| {311} dissolution activation (never mixed) | 3.8 +/- 0.2 | eV | stolk1997 p.6047 (`ted.stolk1997.dissolution`) | second-hand |

## Benchmarks
Book_examples constants mode (printed-value checks), repo tolerances.

| quantity | expected | tolerance | source or own-calculation script |
| --- | --- | --- | --- |
| S(750 C) | 8931 (text: as large as 1e4) | as in module | repo `ted.py` self-tests; plummer2023icf p.406 (`ted.icf.S.750C.text`) |
| S(1000 C) | 630 (text: order 800) | as in module | repo `ted.py`; plummer2023icf p.406 (`ted.icf.S.1000C.text`) |
| tau(800 C), tau(1000 C), 100 keV P 5e13 | 181 s, 0.42 s | as in module | repo `ted.py` self-tests 1-7 |
| tau doubles with dose | ratio 2 | as in module | repo `ted.py` |
| (Dt)_TED(800)/(Dt)_TED(1000) | 8.5 | as in module | repo `ted.py` |
| Fig. 8.35 inversion: 1e17 crossing cold / hot | 209 nm / 136 nm | as in module | repo `ted_anneal.py` self-tests 4, 9 |
| enhancement at S=630: B, P, As, Sb | 630x, 630x, 253x, 14x | as in module | repo `ted_anneal.py` self-tests 5, 6, 10 |
| box vs depth model, Rp -> 1 nm | agree to 2.6e-5 of peak | as in module | repo `ted_anneal.py` |
| frozen vs steady-state vacancies: B, As, Sb | 0.0 %, 0.2 %, 7.2 % | as in module | repo `ted_anneal.py` self-test 11 |
| hook absent | closed-form result unchanged | exact (regression) | Vol I ch03 hook policy |
| no default S(t) exists | calling hook mode without callable/file raises | exact | Vol I ch03; C-12 |

## Tests
- `tests/test_ted.py::test_ted_check_1..7`, `tests/test_ted_anneal.py::test_ted_anneal_check_1..15` (from I1)
- `tests/test_ted.py::test_prefactors_1p22e-2_and_3p08e-15_from_registry`
- `tests/test_ted.py::test_stolk_1p38_is_sensitivity_set_not_default`, `::test_1p38_never_combined_with_3p8`
- `tests/test_ted_hook.py::test_hook_absent_matches_closed_forms`, `::test_hook_has_no_default_numbers`, `::test_hook_and_override_together_raise`, `::test_hook_label_in_provenance`
- `tests/test_recipe.py::test_example_reproduces_fig_8_35_box_claims` (Vol I ch03 gate item 6)

## Open items
- C-12 (partly settled): no sourced S(t); hook only; S_peak=100, tau=300 s must not appear.
- C-29 (settled as naming): 1.19 eV default, 1.38 eV sensitivity, 3.8 eV a different quantity.
- C-34 (partly settled): equation numbers for the 3.08e-15 prefactor not rechecked; cite by page.
- C-20 (settled): f_I from ICF Table 7.4 in this repo.
- Boron durations from eq. 8.47 are a lower bound (module docstring); Stolk experiments put S(1000 C) at 20-200 against ICF 630 (stolk1997; appB tab:b-ted) — documented, not changed.
- Registry tolerances: the "as in module" rows inherit repo tolerances; if any check has none written, it must be reported (I1).

## Acceptance (2026-12-02)
Status set to accepted by the assistant under the maintainer's delegation, 2026-12-02 (the maintainer asked for open items to be resolved on judgement from the plan's research). Basis: every benchmark row now has a source or a named own-calculation script, and each open item above is resolved as listed here. Tolerances: rows marked TBD, not stated or blank take the class in `specs/README.md` (Tolerance classes, from tcad-plan `notes/TOLERANCES.md`); stated tolerances are unchanged.

- C-12, C-29, C-34, C-20: as listed; no S(t) default numbers.
- Rows "as in module" inherit the module's own tolerances; any check without one is reported in I1.

## Implementation (2026-12-02)
- Code: `ted.py` (named sets `icf` default and `stolk1997_E311`, `TedSet`, `ted_set`, `supersaturation(T, set=)`), `ted_anneal.py` (`anneal_with_ted(..., supersaturation=None)`, the hook), `solvers/fvm.py` (`d_multiplier(t)`, `Grid.vertex`). Data: `examples/example_b_10keV_ted.yaml`, `examples/example_b_10keV_ted_hot.yaml`.
- Decisions: D-21 (sets, Stolk prefactor refused, hook factor via eq 7.52, FVM multiplier and vertex grid, file format, label, keyword names, test rename), D-22 (example recipes as data, no loader, PyYAML in the dev extra).
- Interface as built: the spec's `model="box"|"depth"` and `vacancy=` are the existing `depth_dependent=` and `vacancy_model=` keywords (D-21). `supersaturation(T, set="stolk1997_E311")` raises: the eq 16 prefactor 1/(4 pi alpha Gamma) needs Gamma = exp(S_f/k), not in this spec or the registry (stolk1997 p.6047 read; C-29). The hook's S enters eq 7.52, so D = S D_A for B and P (the spec's eq 5) and f_I S + f_V C_V/C_V* for As and Sb (D-21, proposed register item).
- Tests: `tests/test_ted.py::test_prefactors_1p22em2_and_3p08em15_from_registry` (renamed from the spec's name, which is not a valid Python name), `::test_stolk_1p38_is_sensitivity_set_not_default`, `::test_1p38_never_combined_with_3p8`; `tests/test_ted_hook.py` (the four spec tests plus negative/non-finite S, file range refusals, shared refusals, constant-S and box cross-checks); `tests/test_fvm.py` (three multiplier/vertex-grid tests); `tests/test_recipe.py` (gate item 6 and the src lint). I1 self-test ports unchanged.
- Numbers: S prefactor from the constants 1.2251e-2 (printed 1.22e-2, within the stated 1 %; rounds to 1.23e-2, D-21); tau prefactor 3.0797e-15 (printed 3.08e-15, T2). Constant hook S = 50 vs solver.py 3.6e-5 (B), 8.0e-5 (As) of peak; box via the hook vs closed form, 800 C 120 s, 2.0e-5 of peak, 1e17 crossing 192.5 nm both; recipe pair 1e17 crossings 135 nm hot, 192 nm cold.
- Legacy printed output byte-identical (13-script loop compared with cmp).
