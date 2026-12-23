Milestone: I6
Status: implemented
# solvers: legacy FTCS kept; graded FVM Crank-Nicolson with four backward-Euler half-steps

## Purpose
Keep the explicit solver (`solver.py`) as the verification reference and add `solvers/fvm.py`: cell-centred finite volumes on a graded grid, Crank-Nicolson in time, with a Rannacher start-up of four backward-Euler half-steps replacing the first two CN steps (default, C-32), two half-steps selectable. Serves milestone I6, gate V2 (Vol I ch05 tab:ms-imp; ch03 sec:imp:solvers).

## Equations
1. Explicit scheme and stability `r = D dt/dx^2 <= 1/2` (plummer2023icf eqs. 7.37-7.38).
2. FVM flux `F_{i+1/2} = -D_{i+1/2} (C_{i+1} - C_i) / Delta_{i+1/2}`, `Delta_{i+1/2} = (h_i + h_{i+1})/2`, `D_{i+1/2}` harmonic mean of neighbours (own derivation, Vol I ch03 "New solver"); zero-flux ends make `sum h_i C_i` telescope-conserved.
3. CN: `(I - dt/2 L) C^{n+1} = (I + dt/2 L) C^n` (Vol I ch03).
4. Start-up: four BE steps of dt/2 replace the first two CN steps (giles2006, JCF 9(4) 89-112); option: two BE half-steps (rannacher1984).
5. Variable D: Picard iteration on face diffusivities (Vol I ch03).
6. Constant-surface checks: `C = Cs erfc(x / 2 sqrt(Dt))`, `Q = 2 Cs sqrt(Dt/pi)` (plummer2023icf eqs. 7.26-7.27).

## Interface
- `diffuse_legacy(x_um, c0, D, t_s)` (uniform grid, mirror ends); `diffuse_fvm(grid, c0, D_or_callable, t_s, n_steps, startup="giles4"|"rannacher2"|"none", bc=...)`.
- Boundary conditions as data: `no_flux` (default), `constant_surface`, `segregation` (Robin; coupling to I-segregation).
- D enters as a face-diffusivity callable; TED/OED as a time-dependent multiplier (I7).
- Units: x um, t s, D cm^2/s, C cm^-3 (1e-4 at integrals).
- Errors: non-monotone grid; Picard not converged within the iteration cap raises (no silent return); legacy solver refuses non-uniform grids.

## Parameters
| symbol | value | unit | source key + locator | status |
| --- | --- | --- | --- | --- |
| BE half-steps at start (default) | 4 | 1 | giles2006 (C-32) | second-hand |
| BE half-steps (option) | 2 | 1 | rannacher1984 | second-hand |
| explicit stability limit r | 0.5 | 1 | plummer2023icf eq. 7.38 | second-hand |
| Picard tolerance | 1e-8 | relative | Vol I ch03 "New solver" (spec) | design choice |
| Picard max iterations | 20 | 1 | Vol I ch03 (spec) | design choice |
| prototype: D, domain, box | 1 (arb.), -0.5..0.5, C0=1 for abs(x)<0.02 (20 cells) | - | Vol I ch03 Fig F8 caption | own calculation |
| prototype grid | 78 cells, h_min 0.002, growth 1.12 | - | `figures/src/F8_rannacher.py` | own calculation |
| prototype end time T | 0.001 | arb. | `figures/src/F8_rannacher.py` | own calculation |

## Benchmarks
| quantity | expected | tolerance | source or own-calculation script |
| --- | --- | --- | --- |
| FVM dose, graded grid, no-flux | constant | 1e-12 relative | Vol I ch03 tab:imp:newtests (`test_fvm_dose_conserved`) |
| min C after n=4, four half-steps | >= -1e-12 (prototype 0.0000) | -1e-12 floor | Vol I ch03; own calc `figures/src/F8_rannacher.py` |
| min C after n=4, plain CN (guard) | about -0.035 (prototype -0.0349) | TBD | own calc `figures/src/F8_rannacher.py` |
| observed time order, four half-steps | >= 1.8 below stiff threshold (prototype 2.0 from n=8->16) | 1.8 floor | Vol I ch03 tab:imp:newtests; `F8_rannacher.py` |
| max-norm error n=1024: CN / +2 / +4 | 4.2e-8 / 1.7e-8 / 6.6e-8 | TBD | own calc `figures/src/F8_rannacher.py` (Vol I ch03 tab:imp:rannacher) |
| four- vs two-half-step error ratio, fine dt | about 3.8 | TBD | own calc `figures/src/F8_rannacher.py` |
| FVM vs explicit, constant D, uniform grid | agree | 1e-6 of peak | Vol I ch03 "Boundaries and coupling" |
| FVM constant-surface vs eqs. 7.26-7.27 | match | TBD (explicit solver: 0.01 % above 1e-3 Cs) | plummer2023icf eqs. 7.26-7.27; repo `extrinsic.py` self-test 3 |
| Gaussian spreading law | match | TBD | plummer2023icf eq. 8.9 spreading; repo `solver.py` self-test |
| legacy: dose 1.0000e14 in/out | relative 1.6e-16 | as in module | repo `solver.py` self-test 1 |
| legacy: r=0.5 positive (max 0.103); r=0.55 blows up (-2.99e3..+3.02e3) | as stated | as in module | repo `solver.py` self-test 3 |

## Tests
- `tests/test_numerics_rannacher.py::test_box_profile_min_c_nonnegative_with_four_half_steps`
- `tests/test_numerics_rannacher.py::test_plain_cn_goes_negative_guard` (skip until T-I6-1)
- `tests/test_numerics_rannacher.py::test_rannacher_error_order_two_on_graded_grid`
- `tests/test_numerics_rannacher.py::test_error_table_n1024_matches_prototype` (skip until T-I6-1)
- `tests/test_fvm.py::test_fvm_dose_conserved`, `::test_fvm_matches_explicit_constant_D`
- `tests/test_fvm.py::test_fvm_constant_surface_erfc_and_dose`, `::test_fvm_gaussian_spreading` (skip until T-I6-1)
- `tests/test_fvm.py::test_picard_nonconvergence_raises`
- `tests/test_solver.py::test_solver_check_1..3` (legacy, from I1)

## Open items
- C-32 (settled): four half-steps (giles2006) default, two (rannacher1984) as option.
- T-I6-1: tolerances not stated in Vol I for: plain-CN guard value, prototype error table, 3.8 ratio, erfc/dose match and spreading law for the FVM solver.
- The prototype is not repository code; Vol I ch03 says the engine solver "must reproduce it" but gives no reproduction tolerance (same T-I6-1).

## Acceptance (2026-12-02)
Status set to accepted by the assistant under the maintainer's delegation, 2026-12-02 (the maintainer asked for open items to be resolved on judgement from the plan's research). Basis: every benchmark row now has a source or a named own-calculation script, and each open item above is resolved as listed here. Tolerances: rows marked TBD, not stated or blank take the class in `specs/README.md` (Tolerance classes, from tcad-plan `notes/TOLERANCES.md`); stated tolerances are unchanged.

- C-32: settled, four half-steps default.
- T-I6-1: TBD rows take T2 on their quoted value ("about -0.035": -0.035 +/- 0.0005; "about 3.8": +/- 0.05); erfc and spreading-law matches take the explicit solver's stated 0.01 % above 1e-3 Cs. The n=1024 error table is reproduced by the prototype script only; the engine asserts the order and ratio rows.

## Implementation (2026-12-02)
- `src/implant_diffusion/solvers/fvm.py`: `Grid` (from strictly increasing faces in um, or `Grid.uniform`; `dose_cm2` = sum h_i C_i), `diffuse_fvm(grid, c0, D_or_callable, t_s, n_steps, startup="giles4"|"rannacher2"|"none", bc=...)` returning (C, info). D is a scalar, one value per cell, or a callable C -> per-cell D (Picard, eq 5; `PicardNotConvergedError` after 20 iterations); faces take the harmonic mean. Boundaries as data at the surface face: `no_flux` (default), `constant_surface` (`c_s_cm3`), `segregation` (`h_cm_s`, `m`, `c_oxide_cm3`; eq 7.49 Robin flux, oxide side fixed); far face no-flux. One `scipy.linalg.solve_banded` per step. `solvers/__init__.py`: `diffuse_legacy` is `solver.diffuse` (unchanged). Refusals: non-monotone grid, legacy non-uniform grid, unknown start-up, giles4 with n_steps < 2, unknown boundary, D shape or sign, c0 shape.
- Tests: `tests/test_numerics_rannacher.py` (`test_box_profile_min_c_nonnegative_with_four_half_steps`, `test_plain_cn_goes_negative_guard`, `test_rannacher_error_order_two_on_graded_grid`, `test_four_vs_two_half_step_error_ratio_fine_dt`, `test_prototype_grid_is_the_f8_grid`; `test_error_table_n1024_matches_prototype` skipped, T-I6-1 per Acceptance); `tests/test_fvm.py` (`test_fvm_dose_conserved`, `test_fvm_matches_explicit_constant_D`, `test_fvm_constant_surface_erfc_and_dose`, `test_fvm_gaussian_spreading`, `test_picard_nonconvergence_raises`, `test_grid_and_input_refusals`, `test_segregation_bc_limits`, `test_legacy_entry_point_is_solver_diffuse`); helper `tests/fvm_reference.py`; `tests/test_solver.py::test_solver_check_1..3` unchanged. The V1 hygiene test now scans subpackages.
- Numbers reproduced (engine equals the F8 prototype to the printed digits): plain CN min C at n=4 -0.03493; four / two half-steps +1.2e-11 / +6.4e-12; order 2.00 from n=8 on; ratio 3.827; n=1024 errors 4.19e-8 / 1.73e-8 / 6.60e-8 (not asserted). FVM vs explicit 6.7e-7 of peak; erfc 2.2e-5 relative above 1e-3 Cs; eq 7.27 dose 7.2e-7; spreading 1.7e-9.
- Decisions: D-20. Legacy printed output byte-identical (solver.py unchanged).
