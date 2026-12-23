Milestone: I1
Status: implemented
# package and pytest port: 14 scripts into `implant_diffusion`, 13 self-test modules into pytest

## Purpose
Turn the flat repository (14 scripts, 13 self-testing modules, no pytest) into the package `implant_diffusion` of Vol I ch03 "Package tree" (sec:imp:tree), port every numbered `__main__` check to pytest one-for-one without changing an assertion or tolerance, and keep the `PROVENANCE.md` ledger. Serves milestone I1, gate V1 (Vol I ch05, tab:ms-imp, tab:build-gates). No physics changes; the benchmark is that the same checks pass before and after.

## Equations
None new. Every equation stays as ledgered in `PROVENANCE.md` "Ledger by module" (ICF ch. 7-8 equation numbers per module, Vol I ch03 tab:imp:modules).

## Interface
- Layout: `src/implant_diffusion/` with the module map of Vol I ch03 sec:imp:tree (`range_tables.py` splits into `ranges.py` + `data/*.yaml`; `profiles.py` becomes `profiles/`; `figures.py` moves to `figures/`; every other module keeps its name). As implemented (D-10): all 14 modules keep their names in I1; the `ranges.py` + YAML split, the `profiles/` subpackage and the `figures/` move are deferred to the milestone that next changes each module.
- Legacy flat scripts: kept callable until I9 (Vol I ch03 docs checklist item 3 allows thin wrappers or removal).
- Units zone: unchanged from v1 (depth um on grids, time s, concentration cm^-3, diffusivity cm^2/s; factor 1e-4 to cm at integrals) (Vol I ch01 tab:suite:units).
- Constants: the port runs every printed-value test in the `book_examples` constants mode (Vol I ch03 sec:imp:tests); the mode switch itself is I2.
- Errors: none new. Existing refusals (extrapolation outside tables, deep boron |gamma|>1.2, dopant without Table 7.4 entry) must still raise.
- No import of another suite repo (Vol I ch01).

## Parameters
| symbol | value | unit | source key + locator | status |
| --- | --- | --- | --- | --- |
| self-test modules | 13 | 1 | Vol I ch05 tab:ms-imp row I1; ch03 sec:imp:audit | second-hand |
| scripts | 14 | 1 | Vol I ch05 tab:ms-imp row I1 | second-hand |
| PROVENANCE.md length at audit | 616 | lines | Vol I ch05 tab:ms-imp row I1 | second-hand |

## Benchmarks
Each row: every numbered check of the module passes with its own printed tolerance, before and after the move (Vol I ch03 sec:imp:tests lists the ranges).

| quantity | expected | tolerance | source or own-calculation script |
| --- | --- | --- | --- |
| moments.py checks | pass (Gaussian gives gamma=0, beta=3 exactly) | as in module | repo `moments.py` `__main__` |
| profiles.py checks 1-5, 4a-4k | pass (incl. Gibbons Tables 4.2, 4.3 to 0.006 and 0.0049) | as in module | repo `profiles.py` |
| range_tables.py checks 1-23 | pass | as in module | repo `range_tables.py` |
| diffusivity.py checks 1-10 | pass | as in module | repo `diffusivity.py` |
| solver.py checks 1-3 | pass | as in module | repo `solver.py` |
| ted.py checks 1-7 | pass | as in module | repo `ted.py` |
| ted_anneal.py checks 1-15 | pass | as in module | repo `ted_anneal.py` |
| extrinsic.py checks 1-5 | pass | as in module | repo `extrinsic.py` |
| predep.py checks 1-8 | pass | as in module | repo `predep.py` |
| damage.py checks 1-10 | pass | as in module | repo `damage.py` |
| masking.py checks 1-9 | pass | as in module | repo `masking.py` |
| electrical.py checks 1-9 | pass | as in module | repo `electrical.py` |
| segregation.py checks 1-9 | pass | as in module | repo `segregation.py` |
| pytest functions per module | equal to the count of numbered checks | exact | Vol I ch03 sec:imp:tests ("no check is dropped") |
| no parameter literal outside a registry | grep finds none | exact | Vol I ch05 tab:build-gates V1 |

## Tests
- `tests/test_<module>.py` for each of the 13 modules, one function per numbered check, named `test_<module>_check_<n>` (e.g. `test_profiles_check_4f`, `test_range_tables_check_13`).
- `tests/test_port_parity.py::test_check_count_matches_legacy_main` (counts numbered checks in each legacy `__main__` against collected pytest functions).
- `tests/test_port_parity.py::test_legacy_scripts_still_exit_zero` (runs the 13 legacy scripts; V1 "before and after").
- `tests/test_hygiene.py::test_no_parameter_literals_outside_registry` (V1 condition).

## Open items
- C-10: constants mode; the port uses `book_examples` for printed-value checks (Vol I default: `exact` elsewhere, decision pending).
- C-22: no cross-repo import (settled as architecture; decision recorded upstream as open).
- Self-test counts above are copied from Vol I ch03; the count test must be written against the code, not against this table, if they differ (report, do not edit assertions).

## Acceptance (2026-12-02)
Status set to accepted by the assistant under the maintainer's delegation, 2026-12-02 (the maintainer asked for open items to be resolved on judgement from the plan's research). Basis: every benchmark row now has a source or a named own-calculation script, and each open item above is resolved as listed here. Tolerances: rows marked TBD, not stated or blank take the class in `specs/README.md` (Tolerance classes, from tcad-plan `notes/TOLERANCES.md`); stated tolerances are unchanged.

- C-10: settled (D-4): `exact` is the default; the port keeps `book_examples` only in tests that reproduce printed worked examples, with unchanged assertions.
- C-22: settled: no cross-repo import.
- Self-test counts: the count test is written against the code; any difference from the table above is reported, never edited into an assertion.
- CI matrix: Python 3.10-3.13 (D-9).
