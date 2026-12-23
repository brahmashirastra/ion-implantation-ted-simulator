# Provenance

Records the source of the constants, equations and numbers in the repository.
The machine-checked list of what is not yet verified comes from `python scripts/check_provenance.py --list`. Where the model needs a value that no source supplies, that is
said here and no code uses it; the model falls back to something
simpler instead.

Module names below (`moments.py`, `range_tables.py`, ...) are files in
`src/implant_diffusion/` since milestone I1; thin wrappers of the same
names live in `scripts/legacy/` (moved from the repository root, D-27). Self-test "test n" means numbered check n
of the module's `_selftest`, run by `tests/test_<module>.py` as
`test_<module>_check_<n>`.

Unqualified equation, table, figure and section numbers cite Plummer
and Griffin, *Integrated Circuit Fabrication: Science and Technology*
(ICF), chapters 7 and 8.

## Conventions

| Convention | Basis |
| --- | --- |
| Constants modes (I2, `constants.py`): default `exact`, k_B = 8.617333262e-5 eV/K and kelvin = Celsius + 273.15; `book_examples`, k_B = 8.617e-5 eV/K and Celsius + 273, used only by checks that reproduce a printed example (D-4, D-12) | `exact`: CODATA 2022 (codata2022 p1). `book_examples`: the book's own arithmetic, the Table 7.3 example writes k(1000 + 273); book-mode values land about one percent under printed examples and those checks allow 2.5 percent (Vol I ch05 I2). Every self-test prints its mode. See the constants.py ledger |
| Depth in um on grids; factor 1e-4 converts to cm at integrals and diffusion | Checked by dose round trips in every module that integrates. |
| numpy 2.x required; scipy for the I6 solver | The code uses np.trapezoid. scipy appears in the extrinsic.py self-test, as the reference erfc for eq 7.26, and since I6 in `solvers/fvm.py` (`scipy.linalg.solve_banded`, one tridiagonal solve per step, D-20). Tests use scipy as an independent reference. |
| Interpolation is log-log inside tabulated ranges; extrapolation refused | Keeps every returned value between printed table entries. |
| Dose normalization differs by builder | gaussian_profile keeps the analytic eq 8.9 peak Q / (sqrt(2 pi) dRp), so a shallow profile's on-grid dose falls short of Q by whatever the surface truncates (about 3 percent for boron at 10 keV, where Rp is 1.9 straggles deep). Pearson and joined half-Gaussian builders normalize on the supplied grid instead. The eq 8.16 masking arithmetic requires the analytic peak, so the split stands rather than being unified. |

Constants modes (Vol I ch01 tab:suite:modes; `constants.py`, I2):

| Mode | Values | Use here | Status | Register |
| --- | --- | --- | --- | --- |
| `exact` (default) | k_B = 8.617333262e-5 eV/K; kelvin = Celsius + 273.15 | every run unless a block selects another mode | verified in print (codata2022 p1; registry `fund.kB.eV_K.exact`) | C-10 |
| `book_examples` | k_B = 8.617e-5 eV/K; kelvin = Celsius + 273.0 | only checks that reproduce a printed ICF example; tolerance 2.5 % | verified in print (plummer2023icf; registry `fund.kB.eV_K.book`) | C-10 |
| `devsim_parity` | device-repo mode | refused here (`ConstantsModeError`) | design choice (Vol I ch01) | C-10 |

Status words and register IDs: every module ledger below has a Status
column using `verified in print`, `second-hand`, `own calculation`,
`design choice` (or `placeholder`, `regression`), and names the register
item (C-xx) in its Source or Status cell where one applies; the Open
items table carries a Register column.

## Sources

Every work the code, data, tests, figures or README cite. Keys are the planning library's `refs.bib`; records in
`src/implant_diffusion/data/provenance.yaml` carry the page and table cell of each number. "UNVERIFIED details" means
the library has not checked those citation fields against the paper; the numbers used were read from the page unless
the row says second-hand. Notes on the main sources follow the table.

| key | work | used for |
|---|---|---|
| plummer2023icf | J. D. Plummer and P. B. Griffin, *Integrated Circuit Fabrication: Science and Technology* (ICF), 1st ed., Cambridge University Press, chapters 3, 6-8 | Gaussian profiles and Table 8.1 moments, diffusivity set `icf` (Tables 7.2-7.4), TED model (eqs 8.43, 8.47), segregation, sheet resistance, n_i check |
| ashworth1990 | D. G. Ashworth, R. Oven and B. Mundin, "Representation of ion implantation profiles by Pearson frequency distribution curves," *J. Phys. D* **23** (1990) 870-876 | Pearson coefficients, type criteria, types I, IV, VI, the four anchor implants |
| gibbons1975 | J. F. Gibbons, W. S. Johnson and S. W. Mylroie, *Projected Range Statistics*, 2nd ed., Dowden, Hutchinson & Ross (1975; UNVERIFIED details) | range, straggle, third moment (B, P, As, Sb in Si and SiO2), joined half-Gaussian, universal kurtosis, lateral set `gibbons1975` |
| (no key) | H. Ryssel, in H. Ryssel and H. Glawischnig (eds.), *Ion Implantation Techniques*, Springer Series in Electrophysics vol. 10 (1982), section 3 | second printing of the Pearson IV closed form and the type IV kurtosis floor |
| ziegler2008_srim_book | J. F. Ziegler, J. P. Biersack and M. D. Ziegler, *SRIM: The Stopping and Range of Ions in Matter*, SRIM Co. (2008) | range-moment definitions; the local SRIM/TRIM runs (conditions with each run in `range_tables.py`) |
| athena_oxidation_diffusion_implant | Silvaco, *ATHENA User's Manual* (excerpts) | third printing of the Pearson machinery; n_i(T) form (eq 3-7), charge neutrality (eq 3-6) |
| (no key) | S. M. Sze, Y. Li and K. K. Ng, *Physics of Semiconductor Devices*, 4th ed., section 1.4 | n_i form and mass action (context; no code) |
| sze_ng2007 | S. M. Sze and K. K. Ng, *Physics of Semiconductor Devices*, 3rd ed., Wiley (2007), appendix H | lightly doped Si mobilities (`electrical.py`) |
| (no key) | F. J. Morin and J. P. Maita, *Phys. Rev.* **96** (1954) 28 | n_i(T) constants |
| green1990 | M. A. Green, "Intrinsic concentration, effective densities of states, and effective mass in silicon," *J. Appl. Phys.* **67** (1990) 2944-2954 (UNVERIFIED details) | eq 21, the Morin and Maita fit as Green prints it (T^1.5 power) |
| caughey1967 | D. M. Caughey and R. E. Thomas, "Carrier mobilities in silicon empirically related to doping and field," *Proc. IEEE* **55** (1967) 2192-2193 (UNVERIFIED details) | mobility set `caughey_thomas1967` (default) |
| (no key) | J. C. Irvin, *Bell Syst. Tech. J.* **41** (1962) 387-410 | not consulted; the data Caughey and Thomas fitted |
| masetti1983 | G. Masetti, M. Severi and S. Solmi, "Modeling of carrier mobility against carrier concentration in arsenic-, phosphorus-, and boron-doped silicon," *IEEE Trans. Electron Devices* **30** (1983) 764-769 | mobility set `masetti1983` |
| fair1981 | R. B. Fair, "Concentration profiles of diffused dopants in silicon," in *Impurity Doping Processes in Silicon*, North-Holland (1981) 315-442 (file key `fair1981_ch7`) | diffusivity set `fair1981` (Tables 7.2, 7.3) |
| fair1981_ch7 | alias of `fair1981` (the library file name) | as `fair1981` |
| fahey1989 | P. M. Fahey, P. B. Griffin and J. D. Plummer, "Point defects and dopant diffusion in silicon," *Rev. Mod. Phys.* **61** (1989) 289-384 (UNVERIFIED details) | diffusivity set `fahey1989_suprem` (Table IV) |
| haddara2000 | Y. M. Haddara, B. T. Folmer, M. E. Law and T. Buyuklimanli, "Accurate measurements of the intrinsic diffusivities of boron and phosphorus in silicon," *Appl. Phys. Lett.* **77** (2000) 1976-1978 | diffusivity set `haddara2000` (eq 4, boron) |
| antoniadis1982 | D. A. Antoniadis and I. Moskowitz, *J. Appl. Phys.* **53** (1982) 6788-6796 | interstitial-vacancy recombination lifetime (Table III); the OED hand-off from the oxidation repository uses its eqs 5a and 15 |
| stolk1997 | P. A. Stolk et al., "Physical mechanisms of transient enhanced dopant diffusion in ion-implanted silicon," *J. Appl. Phys.* **81** (1997) 6031-6050 (UNVERIFIED details) | TED supersaturation data (Fig. 13); set `stolk1997_E311` (refused on evaluation, C-29) |
| eaglesham1994 | D. J. Eaglesham, P. A. Stolk, H.-J. Gossmann and J. M. Poate, *Appl. Phys. Lett.* **65** (1994) 2305-2307 (UNVERIFIED details) | {311} cluster picture behind the TED hook (`ted_anneal.py`, comment) |
| cowern1999 | N. E. B. Cowern et al., "Energetics of self-interstitial clusters in Si," *Phys. Rev. Lett.* **82** (1999) 4460-4463 | cluster energetics behind the TED hook (`ted_anneal.py`, comment) |
| furukawa1972 | S. Furukawa, H. Matsumura and H. Ishiwara, "Theoretical considerations on lateral spread of implanted ions," *Jpn. J. Appl. Phys.* **11** (1972) 134-142 | lateral set `furukawa1972` (Table I(a)) |
| hobler1987 | G. Hobler, E. Langer and S. Selberherr, "Two-dimensional modeling of ion implantation with spatial moments," *Solid-State Electron.* **30** (1987) 445-455 | lateral set `hobler1987` (eq 10; coefficients second-hand, C-41) |
| bowyer1996 | M. D. J. Bowyer, D. G. Ashworth and R. Oven, *J. Phys. D* **29** (1996) 1274-1285 | lateral Pearson bound beta_x >= 2 (spec I5, second-hand) |
| rannacher1984 | R. Rannacher, "Finite element solution of diffusion problems with irregular data," *Numer. Math.* **43** (1984) 309-327 | start-up `rannacher2` (second-hand) |
| giles2006 | M. B. Giles and R. Carter, "Convergence analysis of Crank-Nicolson and Rannacher time-marching," *J. Comput. Finance* **9** (2006) 89-112 | start-up `giles4` (default, second-hand, C-32) |
| plummer2000vlsi | J. D. Plummer, M. D. Deal and P. B. Griffin, *Silicon VLSI Technology*, Prentice Hall (2000; UNVERIFIED details) | test benchmark row I2 (`tests/test_diffusivity.py`) |
| trumbore1960 | F. A. Trumbore, "Solid solubilities of impurity elements in germanium and silicon," *Bell Syst. Tech. J.* **39** (1960) 205-233 (UNVERIFIED details) | solubility question (no code consumes it) |
| vickwhittle1969 | G. L. Vick and K. M. Whittle, *J. Electrochem. Soc.* **116** (1969) 1142-1144 (UNVERIFIED details) | boron solubility curve, second-hand (Deviations section; no code) |
| codata2022 | NIST, CODATA recommended values of the fundamental physical constants: 2022, NIST SP 961 (2024) | Boltzmann constant, `exact` mode |
| hofker1975 | W. K. Hofker, *Implantation of Boron in Silicon*, Philips Res. Rep. Suppl. 1975 No. 8 (UNVERIFIED details) | SIMS boron moments and diffusivities, comparison (`reference.py`, Fig. 17) |
| (no key) | NIST Standard Reference Material 2137, certificate of analysis (5 August 2010), Table 1 | boron SIMS profile, comparison (`validation/nist_srm2137/`, Fig. 18) |
| (no key) | SUPREM-IV.GS B.9305, Stanford University 1993; public source `github.com/cogenda/Suprem4`, commit `eb25a07`, compiled unchanged | code-against-code comparison (`validation/suprem4gs/`, Figs. 17-19) |

### Notes on the main sources


1. Plummer and Griffin, ICF, chapters 7 and 8, bib key
   `plummer2023icf`: first edition, Cambridge University Press, hardback
   ISBN 978-1-009-30358-3, DOI 10.1017/9781009303606 (catalogue data,
   register C-09; no year is quoted because the online and hardback
   release dates differ). The copy read is the PDF in the planning
   library, 635 pages, sha256
   5be62f0a9ea5e79f765d66bbf70327220a0bc76ac67753a97a5e2cff4c7f9349.
   Cited throughout by equation, table, figure and section number. ICF
   Table 7.3 prints boron as 0.05 and 0.95 cm^2/s at 3.5 eV (the `icf`
   set). Fair's own 1981 chapter, the source of that table, prints boron
   D0 + D+ = 0.037 + 0.76 cm^2/s at 3.46 eV and three phosphorus terms
   (fair1981_ch7 Tables 7.2 and 7.3; the `fair1981` set, I3). Earlier
   versions of this ledger attributed "0.037 and 0.72 at 3.46 eV" to the
   older Silicon VLSI Technology printing; that printing was not re-read
   for this edit and its values are not used anywhere. Each set carries
   its own source's terms; they are never combined.
2. D. G. Ashworth, R. Oven and B. Mundin, "Representation of ion
   implantation profiles by Pearson frequency distribution curves,"
   Journal of Physics D: Applied Physics 23 (1990) 870-876. ICF
   reference [8.7]. Every Ashworth entry below has been checked
   against the paper, including eqs 3, 4, 8, 12, 13, 15, 16, 17 and
   18 (13 and 16 read on the page image, PDF p.4, in milestone I4), the
   twelve-type classification criteria, and the figure 3 to 6
   captions.
3. J. F. Gibbons, W. S. Johnson and S. W. Mylroie, "Projected Range
   Statistics," 2nd edition. The tabulation ICF figure 8.8 and the
   Ryssel chapter both cite. Source of range, straggle and third
   moment against energy for boron, phosphorus, arsenic and antimony
   in silicon; of the joined half-Gaussian construction (section
   4.3); of the universal kurtosis expression; and of the stated
   table accuracy (section 4.2). Chapters 1 to 4
   complete, plus the four silicon data sheets. Every Gibbons entry
   below has been checked against them.
4. H. Ryssel, chapter on implantation profile models, in H. Ryssel
   and H. Glawischnig, eds., "Ion Implantation Techniques," Springer
   Series in Electrophysics vol. 10 (1982), section 3, "Pearson
   Distributions," eqs 5 to 12. Independent printing of the Pearson
   IV closed form with the sign convention used here, the type IV
   kurtosis floor (eq 10), and the universal kurtosis expression
   (eq 11), which it attributes to Gibbons. Its moments come from
   Gibbons.

5. SRIM manual, Ziegler, Biersack and Ziegler, version 7 (2008).
   SRIM: the Stopping and Range of Ions in Matter. TRIM, its Monte
   Carlo component: the Transport of Ions in Matter. Range-moment
   definitions matching eqs 8.10 to 8.13; straggling theory. Also the
   source of the local range-table and Monte Carlo runs.
6. Silvaco Athena user manual, eqs 3-178 to 3-193. Carried as a
   third printing of the Pearson machinery; source of the ni(T) form
   (eq 3-7) and exact charge neutrality (eq 3-6). Its tabulated
   implant moments ship only as installation files and were not
   available.
7. Sze, Li and Ng, *Physics of Semiconductor Devices*, 4th edition,
   section 1.4, eqs 25 and 26. Ledgered as context
   for the ni functional form and the mass-action law. No code
   consumes it.
8. F. J. Morin and J. P. Maita, Physical Review 96 (1954) 28.
   Constants for the ni(T) expression.
9. D. M. Caughey and R. E. Thomas, "Carrier Mobilities in Silicon
   Empirically Related to Doping and Field," Proceedings of the IEEE
   55 (1967) 2192-2193. Eq 1 and Table I give the doping
   dependence of electron and hole mobility; eqs 2 to 4 and Table II
   give the field dependence. Both fitted to Irvin's composite
   silicon resistivity curves, which makes this the model behind ICF
   figure 7.15.

10. J. C. Irvin, "Resistivity of Bulk Silicon and of Diffused Layers
   in Silicon," Bell System Technical Journal 41 (1962) 387-410. Not
   consulted here. Named because it is the data Caughey and Thomas fitted
   and the source of ICF figure 7.15, so it stands behind the
   mobility used here at one remove.
11. D. A. Antoniadis and I. Moskowitz, "Diffusion of substitutional
   impurities in silicon at short oxidation times," J. Appl. Phys. 53,
   6788 (1982). One number is used here, the
   interstitial-vacancy recombination lifetime of Table III, which sets
   whether the vacancy population can respond during a transient.

   Its fractional interstitialcy values are not used here. Table
   III gives 0.30 for boron and 0.38 for phosphorus where ICF Table 7.4
   gives 1.0 for both; arsenic and antimony broadly agree. ICF is the
   later assessment and is this project's primary source, so f_I comes
   from Table 7.4 throughout. The Deal-Grove oxidation project uses the
   Antoniadis values instead, because there they are co-fitted with that
   paper's supersaturation and the two cannot be separated. Each project
   stays inside one source, and both say so.
12. F. A. Trumbore, "Solid Solubilities of Impurity Elements in
   Germanium and Silicon," Bell System Technical Journal 39 (1960)
   205-233. It does not settle the solubility question. Its
   numeric tables cover aluminium, gallium and antimony only. Its
   solidus curves do plot solubility against temperature for boron,
   phosphorus and arsenic, but the boron curve stops near 1150 C and
   the arsenic near 1075, so neither reaches the 900 to 1050 C band
   used here, and the phosphorus curve is printed as a lower limit.
   Boron gets a stated bound, above 1e20 over 700 to 800 C, with a
   footnote calling its own 1200 C point low by as much as a factor of
   2 to 3. No code consumes it.

## Primary and corroborating sources

Primary: ICF chapters 3, 6 and 7 to 8; Ashworth; the Gibbons silicon
and silicon dioxide data sheets with chapters 1 to 4; Caughey and
Thomas; Antoniadis and Moskowitz; Sze appendix H; Trumbore.

Ryssel and Athena are second printings of equations that also appear in
Ashworth, so the physics stands on Ashworth and they corroborate it.
Morin and Maita's constants are checked against the one ni value ICF
prints, which they reproduce to 0.9 percent.

Local SRIM and TRIM runs have no citation to give, so the conditions
stand in for one: code version, ion count, layer, density, displacement
energy and damage model appear with each run in range_tables.py.

## Ledger by module

### constants.py and adapters.py (milestone I2)

| Item | Value | Source | Status |
| --- | --- | --- | --- |
| k_B, mode `exact` (default) | 8.617333262e-5 eV/K | codata2022 p1 (CODATA 2022 card); registry `fund.kB.eV_K.exact`, VERIFIED (read 2026-12-02) | verified in print (registry verified-image) |
| T0, mode `exact` | 273.15 K | Vol I ch01 tab:suite:modes; registry `fund.T0.exact`, UNVERIFIED | second-hand |
| k_B, mode `book_examples` | 8.617e-5 eV/K | plummer2023icf (registry `fund.kB.eV_K.book`, VERIFIED, seen on ICF p612) via Vol I ch01 tab:suite:modes | verified in print (registry verified-image) |
| T0, mode `book_examples` | 273.0 K | Vol I ch01 tab:suite:modes; registry `fund.T0.book`, UNVERIFIED (the ICF Table 7.3 example writes k(1000 + 273), see diffusivity.py ledger) | second-hand |
| Book tolerance on printed examples | 2.5 % | Vol I ch05 row I2; class T3 (specs/README.md) | design choice |
| As at 1000 C, 1e18, book mode | 2.64e-16 + 1.15e-15 = 1.41e-15 cm^2/s against printed 2.67e-16 + 1.17e-15 = 1.43e-15 | plummer2023icf Table 7.3 example p.333 (registry `diff.icf.example.As.1e18`, verified-image); tests `test_book_example_*`, regression `test_book_mode_repo_result_regression_*` | verified in print (printed values); regression (repo digits) |
| As at 1000 C, exact mode | 1.4231e-15 cm^2/s (benchmark 1.42e-15, class T2) | own calc tcad-plan `figures/src/ch02_ch03_checks.py` prints 1.4231e-15 with the two As terms of ICF Table 7.3 | own calculation |
| ICF boron D, book vs exact | -0.67 % at 800 C, -0.50 % at 1000 C (benchmarks -0.7 %, -0.5 %, class T2) | own calc tcad-plan `figures/src/ch02_ch03_checks.py` (ratios 0.9933, 0.9950) | own calculation |
| Mode selection, mixing refused, `devsim_parity` refused | `with constants.mode(name):`; default `exact` | specs/I2_constants_modes.md Interface; D-12 | design choice |


### moments.py

| Item | Source | Verified against |
| --- | --- | --- |
| Rp, dRp, gamma, beta as the four moment integrals | Eqs 8.10 to 8.13 | Analytic Gaussian: Rp and dRp recovered, gamma 0, beta 3, dose exact |
| Same definitions printed five times | ICF eqs 8.10 to 8.13; Ashworth eqs 5 to 7; Athena eqs 3-184 to 3-186; Ryssel eqs 8a to 9c; the SRIM manual | All five agree; the Gaussian round trip is exact |

### profiles.py

| Item | Source | Verified against |
| --- | --- | --- |
| Gaussian profile with peak Q / (sqrt(2 pi) dRp) | Eq 8.9 with Dt = 0 | Dose conservation; moment round trip |
| Pearson coefficients a, b0, b1, b2 | Ashworth eqs 3 and 4; printed again as Athena eqs 3-180 to 3-183 and Ryssel eq 7 | Moment round trip through moments.py |
| Pearson IV closed form and exponents m, r, n | Ashworth eq 15 (see Deviations) | Round trip; rebuild of Ashworth figures 4 and 6 |
| Type IV kurtosis floor | Four independent printings: Ashworth eq 15 conditions, Ashworth classification criteria, Athena eq 3-188, Ryssel eq 10 | All four agree to machine precision (test 3) |
| Pearson type classification, types I to VI | Ashworth classification criteria | Anchors classify as the paper has them (range_tables.py test 7); beta walk selects I, III, VI, V, IV in order (test 3b; `test_classification_walk_gamma_minus_0p5`) |
| Type V membership, `TYPE_V_REL_TOL = 1e-9` in `on_type_v_curve`: abs(b1^2 - 4 b0 b2) <= 1e-9 max(b1^2, abs(4 b0 b2)) | specs/I4_pearson.md Acceptance, T-I4-2; D-8, D-18. Design choice | Points at beta_type_iv_floor(gamma) times (1 +- 1e-12) classify V, at (1 +- 1e-9) IV and VI (`test_classification_walk_gamma_minus_0p5`) |
| Type II density, f = K (A^2 - y^2)^m, A = (-b0/b2)^1/2, m = 1/(2 b2), abs(y) <= A | Ashworth eq 13, read on the page image, ashworth1990 PDF p.4 (milestone I4). Verified in print | Own-construction round trip at gamma 0, beta 2.5 (D-8, D-15): mean, variance, skewness, kurtosis back to 1e-14 or better against the relative 1e-6 bound; closed-form area to 4e-16 (`test_pearson_ii_v_moment_roundtrip`) |
| Type II refused below the bell-shape floor (beta <= 1.8 at gamma 0) | Ashworth p.4 text with eq 10: only bell-shaped curves describe implants; m < 0 below the floor. D-16, design choice | `test_type_ii_below_bell_shape_floor_refused` |
| Type V density, f = K (1 + y/A)^-p exp[A (2 - p)/(y + A)], p = -1/b2, A = b1/(2 b2), 1 + y/A >= 0 | Ashworth eq 16, read on the page image, ashworth1990 PDF p.4 (milestone I4). Verified in print | Own-construction round trips on the curve at gamma +0.5 and -0.5 (beta 3.474633, p 68.98): moments back to 6e-15 or better, closed-form area to 5e-14 (`test_pearson_ii_v_moment_roundtrip`) |
| Closed-form areas used only by the I4 tests: Type II A^(2m+1) B(1/2, m+1); Type V abs(A) Gamma(p - 1)/(p - 2)^(p - 1), p > 2 | Own derivation (D-15): Type V by t = (y + A)/A, s = 1/t, which turns the integral into a Gamma integral | Grid-normalised builders agree point for point to 1e-13 of the peak or better |
| Fig. 3 test vector, 100 keV As in a-Si, data curve and initial guess: Rp 6.956e-2 um, sigma 2.583e-2 um, gamma 0.4267, beta 3.111, Type I | ashworth1990 Fig. 3 caption, PDF p.5, read on the page image in milestone I4; registry `imp.ashworth.fig3.*` VERIFIED (VP1201b). Verified in print. Test data only, kept apart from the fitted set in `ASHWORTH_ANCHORS` | Classifies Type I and dispatches to `pearson_i` (`test_ashworth_fig3_anchor_is_type_i`) |
| I4 round-trip placement: Rp 0.40 um (II), 0.80 and 2.20 um (V), sigma 0.05 um, grids 0-0.8 and 0-3.0 um, dose 1e14 cm^-2 | Design choice, D-15: test placement only, chosen so that support and tail stay on the grid | Closed-form area on the grid within 1e-8 of 1 |
| Type VII, gamma 0 with beta above 3 | Ashworth classification criteria, named in the abstract as one of the transition types suitable for implant profiles. Its density is Ashworth eq 18 | Setting b1 = 0 in eq 15 reduces it to eq 18 exactly, with the same m and with A_IV squared equal to the eq 18 A, so the type IV builder serves it without approximation. Round trip in test 4g |
| Pearson coefficients verified against the printed page | Ashworth eqs 3 and 4, read directly | a, b0, b1, b2 and C match the implementation term for term |
| Type I and VI auxiliary relations | Ashworth eq 12 with its m1, m2, A1, A2 definitions; eq 17 with q1, q2, A1, A2 | Both match the implementation term for term |
| Four anchor implants | Ashworth figure captions 3 to 6, fitted-Pearson moments (not the initial-guess moments printed beside them) | Figures 3, 4 and 6 match the transcription to every printed digit. The figure 5 caption's final line is clipped at the page edge in the available scan; its visible fragments agree and its type label VI is legible |
| Pearson density functions, types IV, I and VI | Ashworth eqs 15, 12 and 17 | Each round-trips its moments through moments.py (tests 4, 4b, 4c); all four anchors dispatch to their type (range_tables.py test 6; `test_ashworth_four_anchor_types`) |
| Joined half-Gaussian profile, three moments only | Gibbons section 4.3, eqs 4.3 to 4.6 and Table 4.2 | Reproduces all eleven Table 4.2 columns to better than 0.006; round-trips Rp, dRp and gamma across the skew range (test 4e) |
| Edgeworth profile, three moments only | Gibbons section 4.3, eqs 4.7 to 4.11, with the kurtosis relation beta = 3 + (5/3) gamma^2 folded in as eq 4.10 prints it | Reproduces Gibbons Table 4.3 at 32 tabulated points across four skewnesses, worst error 0.005; reduces to exp(-x^2/2) exactly at gamma 0 (test 4i); round-trips range and dose across its usable range (test 4j) |
| Usable range of the Edgeworth series, abs(gamma) <= 1.20 | Gibbons warns the truncated polynomial turns oscillatory once the skewness is large enough, but prints no limit | Measured, and it is the sharpest new number in the project. Two failures appear in order: a second maximum inside the profile between gamma 1.20 and 1.22, then a detached lobe near 1.76 carrying 6 percent of the area. The first binds, since an implant at one energy has one peak. Past it the construction also stops returning its own range, which test 4j asserts both ways |
| Type III density | Ashworth eq 14, with A = b0/b1, q = -1/b1, p = -(1 + b0/b1^2) | Carried because b2 is exactly zero on the type III line, where the type IV exponent -1/(2 b2) diverges. The self-test asserts b2 = 0 there and round-trips the dedicated builder (test 4h) |
| Bell-shaped region | Ashworth eq 9, C lambda < 0, solved into the explicit beta bound of eq 10 | Returns 1.8 at gamma 0, so the Gaussian qualifies and the lower half of type II does not (test 4k) |
| Kurtosis relation beta = 3 + (5/3) gamma^2 | Gibbons section 4.3, adopted for the Edgeworth construction | Returns exactly 3 at gamma 0, which the eq 11 fit cannot (test 4f) |
| Dispatch since milestone I4: every type has a builder; "outside" refused; the Gaussian point named `gaussian` | specs/I4_pearson.md Purpose and Interface; D-16, D-17. No implant carried here selects type II or V (completeness, not capability) | `test_type_ii_v_have_builders_no_gaussian_fallback`, `test_outside_any_type_region_refused`, `test_gaussian_point_is_named_gaussian_not_fallback`. A builder whose bounded support leaves the grid still returns a named Gaussian (unchanged) |
| Deep boron refusal, abs(gamma) > 1.20 | Vol I ch03 refusals; Edgeworth `VALID_GAMMA` (measured, see above) and the joined half-Gaussian limit 1.0 | Both three-moment builders refuse the seven Gibbons boron entries 120 to 1000 keV (range_tables.py test 17; `test_deep_boron_refused`) |

### range_tables.py

| Item | Source | Verified against |
| --- | --- | --- |
| Rp and dRp for B, P, As, Sb, 10 to 200 keV, in nm | Table 8.1, transcribed verbatim | Spot checks against printed entries; worked examples in masking.py and damage.py land on their printed answers through these values |
| Rp, dRp and gamma against energy, B, P, As, Sb in silicon, 10 to 1000 keV | Gibbons silicon data sheets, transcribed; each page's electronic stopping treatment named in GIBBONS_STOPPING | Checked for all four species; spot checks, monotonicity and skew-sign physics per species (test 9); cross-source disagreement measured rather than hidden (test 10) |
| Three-moment profile coverage, 117 of 124 tabulated entries | Joined half-Gaussian to abs(gamma) = 1, Edgeworth from there to 1.20 | Test 17 counts both and names the seven neither reaches |
| Kurtosis from skewness, beta = 2.8 + 2.4 gamma^2 | Gibbons universal expression, printed as Ryssel eq 11 | Gibbons and Ashworth select the same Pearson type for the boron 40 keV anchor by independent routes (test 11); measured high against both TRIM kurtoses, boron 40 keV by 7.7 percent and arsenic 2 keV by 5.7 (test 13); consequence bounded at under 6 percent on junction depth, though it does flip the Pearson type selected for the arsenic run (test 13b) |
| Stated accuracy of the Gibbons tables | Gibbons section 4.2: about 10 percent on ranges, 20 percent on standard deviations, last printed digit not significant | Sets the bar for reading the cross-source disagreement in test 10 |
| Stated accuracy of the third moment, plus or minus 15 to 20 percent | Gibbons section 3.2, with the column titled "Third Moment Ratio Estimate" for exactly this reason: the third moment depends most sensitively on the interaction potential and is the least accurate computed quantity | The error bar that belongs on every gamma taken from GIBBONS_LSS |
| Antimony singled out for third-moment truncation error | Gibbons section 3.2 and Table 3.1: at series order s = 2 the third-moment ratio error reaches 27 percent for Sb in Si, against 2 percent for B and 8 percent for P | The species Gibbons handles worst is the species where Table 8.1 disagrees most, which is a correlation rather than a demonstration |
| Rp and dRp in silicon dioxide, B, P, As, Sb, 10 to 200 keV | Gibbons silicon dioxide data sheets, transcribed | Two moments only: the sheets print a third, but not legibly enough at the resolution available to take three decimals, and a screen-oxide calculation needs range and straggle rather than shape. Guarded by monotonicity and by the smoothness of Rp(SiO2)/Rp(Si) against energy, which a wrong digit would break (test 18). Arsenic keeps a residual 1.5 percent oscillation below 60 keV that no exclusion removes; it alternates rather than jumping, so it reads as rounding in a three-figure printed value, and section 4.2 says the last digit is not significant |
| Silicon dioxide atomic density, 0.7989e23 cm^-3 | Data sheet headers: 0.2663e23 silicon plus 0.5326e23 oxygen. Section 4.1 notes quartz density is assumed | Against 0.4995e23 for silicon |
| The oxide tables are independent rather than scaled | Gibbons "Useful Relations": the density scaling holds only between substrates of the same average atomic number. Silicon is 14, the dioxide 10 | Asserted in test 18, so that neither table is later derived from the other |
| Boron uses a different stopping treatment in the two targets | The silicon sheet names Eisen cross sections with Northcliffe constant 0.252e4; the dioxide sheet names Lindhard, Scharff and Schiott with 0.286e4. The other three species use Lindhard, Scharff and Schiott in both | Noted because boron is the one species whose range comes out slightly longer in oxide than in silicon, and the stopping model may contribute to that alongside the physics |
| Four complete four-moment implant sets | Ashworth figure captions (figures 3 to 6) | The only fully specified Pearson anchors; cross-source variance against Table 8.1 about 11 percent on boron 40 keV range (test 5) |
| Four measured moments, boron 40 keV in silicon | Local SRIM-2013 TRIM run, 50000 ions, conditions given in range_tables.py | Convergence checked mid-run; eq 11 tested against the measured kurtosis (test 13) |
| Four measured moments, arsenic 2 keV in silicon | Local SRIM-2008 TRIM run, 10000 ions | Second point on eq 11 (test 13). Uncertainty is counting statistics, about 0.05 on kurtosis at this ion count, and eq 11 misses by four of those. The 5000 A layer does not degrade it; test 21 shows the moments are accumulated rather than binned |
| Low-energy moments are accumulated rather than binned | The runs themselves | A 5000 A layer over 100 depth bins floors a histogram standard deviation near 14 A, and arsenic at 1 keV reports 11 A, so the moments cannot be coming from the histogram. All six low-energy series hold power laws in energy to 3.2 percent with no degradation at the shallow end (test 21). Worth saying because the SRIM manual is a scanned document here with no searchable text, so this had to be established from the data |
| Rp and dRp from 0.5 to 10 keV, all three species | Thirteen local SRIM-2008 TRIM runs, 10000 ions each, conditions in range_tables.py | Extends below every printed table here. Extrapolating Table 8.1 into the band misses these by up to 95 percent, which is the argument for measuring it (test 19). Species ordering holds inside the band, and each series lies on a smooth range-energy curve to 1.2 percent (test 21) |
| Backscattered fraction against energy and species | The same thirteen runs | Not used by any model. Included because it contradicts the no-flux surface every solver here assumes: boron loses 8.3 percent of incident dose at 500 eV, falling smoothly to 2.8 percent at 10 keV, phosphorus under 1 percent, arsenic none |
| Table 8.1 is weakest at its own bottom row | Five overlap points where a local run sits on a tabulated energy | Table 8.1 averages 19.5 percent range error against measurement at 10 keV and 2.5 percent above it, with the sign changing between species at the floor. The SRIM range tables track the Monte Carlo to 5.1 percent everywhere and Gibbons runs low at every point (test 23). This is why the low-energy band is measured rather than extrapolated, and a reason to treat the 10 keV entries with caution even where they are used directly |
| Table 8.1 sits nearer modern stopping than Gibbons on range | Local SRIM 2013 range tables, B, P, As in silicon | Holds for both species with all three sources; straggle splits by species, attributed to the analytic SRIM straggle by the arsenic Monte Carlo run (tests 12 and 20) |
| Arsenic straggle anomaly, resolved | Local SRIM-2008 TRIM run, arsenic 100 keV, 25000 ions | Table 8.1 lands within 4.4 percent of the measurement while the SRIM range table and Gibbons both fall 17 percent short, identifying the analytic straggle as the outlier (test 20) |

### diffusivity.py

| Item | Source | Verified against |
| --- | --- | --- |
| Arrhenius form | Eq 7.46 | Table 7.3 example |
| N-type and P-type effective D; intrinsic limit | Eqs 7.43 and 7.44; eq 7.45 | Reduction to the component sum at ratio 1 |
| Component prefactors and activation energies | Table 7.3, transcribed verbatim | All six species and all eight rows match. Printed pair 2.67e-16 + 1.17e-15 = 1.43e-15; extrinsic 1.66e-14 |
| Kelvin convention: constants.py mode (I2); `book_examples` is Celsius plus 273 | The Table 7.3 example writes the exponent denominator literally as k(1000 + 273) | Confirmed in the source, so the one percent offset of `book_examples` is the book's own arithmetic; checks 2-5 and 10 run in that mode (D-12), the rest in `exact` |
| Single-Arrhenius intrinsic fits | Table 7.2, transcribed verbatim | All six species match. The book's own 7.2 against 7.3 cross-check, 3.4 percent |
| ni = 7.14e18 cm-3 at 1000 C | Tables 7.2 and 7.3 | The single sourced ni value |
| Carrier ratio, max(C, ni) / ni | Table 7.3 example arithmetic | Ratio 14.0 for 1e20 doping |
| ni(T) functional form | Athena eq 3-7, parameters named in the MATERIAL statement, section 6.35 | Constants from Morin and Maita fit the same form; reproduces 7.14e18 at 1000 C to 0.8 percent with exact constants, 0.9 with the book's (test 8). Extrapolation, see below |
| Exact charge neutrality | Athena eq 3-6 | Limits verified in both directions; the Table 7.3 example lands inside its own tolerance under exact neutrality (tests 9 and 10) |

Named diffusivity sets (milestone I3; never combined, one name per call, default `icf`; D-13, D-14):

| Item | Value | Source | Status |
| --- | --- | --- | --- |
| `icf` | Table 7.3 above (`TABLE_7_3` is this set) | plummer2023icf Table 7.3 p.333; registry `diff.icf.t73.*` verified-image (In and Si rows: this ledger) | verified in print |
| `fair1981` B D0, D+ | 0.037 and 0.76 cm^2/s, both 3.46 eV | fair1981_ch7 Table 7.2 (book p.342); registry `diff.fair1981.B.*` verified-image | verified in print (registry verified-image) |
| `fair1981` As D0, D- | 0.066 / 3.44 and 12.0 / 4.05 (cm^2/s / eV) | fair1981_ch7 Table 7.3 (book p.344); registry `diff.fair1981.As.*` verified-image | verified in print (registry verified-image) |
| `fair1981` P, Sb | same terms as icf (three-term P) | Vol I ch03 tab:imp:dsets; no registry row | second-hand |
| `fahey1989_suprem` B | 0.278 + 0.23 cm^2/s, both 3.40 eV | fahey1989 Table IV; registry `diff.fahey1989.B.*` verified-image | verified in print (registry verified-image) |
| `fahey1989_suprem` As | 8.0 + 12.8 cm^2/s, both 4.05 eV | fahey1989 Table IV; registry `diff.fahey1989.As.*` verified-image | verified in print (registry verified-image) |
| `fahey1989_suprem` P | D0 3.84 / 3.66; D- and D= as Fair | Vol I ch03 tab:imp:dsets; D-2 (maintainer, 2026-12-01), C-45; registry note on the fahey1989 rows | second-hand |
| `fahey1989_suprem` Sb | as Fair | Vol I appB tab:b-diff; registry note | second-hand |
| `haddara2000` B | 7.87 cm^2/s, 3.75 eV, stored as an intrinsic total `Dint` | haddara2000 eq 4, PDF p.4 (printed p.1978), page image read 2026-12-02; registry `diff.haddara.B.*` verified-image | verified in print |
| `haddara2000` B range | 850 to 1000 C inclusive; refused outside | Vol I ch03 "The sets"; the paper's anneals at 850, 900, 1000 C are printed on haddara2000 PDF p.3 (printed p.1977), read 2026-12-02 | verified in print (measurement temperatures); the use as a validity range is second-hand |
| `haddara2000` P low-T fit | 1.71e-3 cm^2/s, 2.81 eV, not exposed | haddara2000 eq 3 (PDF p.4); the text states no range for it (T-I3-3, D-7, D-13) | open |
| Intrinsic D at 1000 C, icf, exact constants | B 1.397e-14, P 1.338e-14, As 1.423e-15, Sb 1.822e-15 cm^2/s; B 3.657e-17 (800 C), 9.209e-16 (900 C), 1.426e-13 (1100 C) | own calc tcad-plan `figures/src/ch02_ch03_checks.py`; tests in `tests/test_diffusivity_sets.py`, class T2 | own calculation |
| Set ratios at 1000 C | Fair/ICF B 1.148, As 1.903, P 1.000, Sb 1.000; Fair/ICF As 3.249 (800 C), 2.453 (900 C), 1.540 (1100 C); Fahey/ICF B 1.264, As 1.358, P 0.998; Haddara/ICF B 0.664 (900 C), 0.806 (1000 C) | own calc tcad-plan `figures/src/ch02_ch03_checks.py` and `figures/src/F7_diffusivity.py`; class T2 on the spec's quoted digits | own calculation |
| Table 7.3 sum over Table 7.2 fit at 1000 C | B 0.0 %, P +5.2 %, As -3.3 %, Sb -9.1 % | own calc tcad-plan `figures/src/F7_diffusivity.py`; tolerance 0.5 percentage points (spec) | own calculation |

### solver.py

| Item | Source | Verified against |
| --- | --- | --- |
| Explicit update at every interior node | Eqs 7.35 to 7.37 | Eq 8.9 spreading law, dRp squared plus 2 D t |
| Stability limit r = D dt / dx2 at or below one half | Eq 7.38 | Deliberate blow-up at r = 0.55; bounded at 0.50 |
| Mirror no-flux boundaries | Construction, documented | Exact trapezoid dose conservation |

### ted.py

| Item | Source | Verified against |
| --- | --- | --- |
| Cluster reaction and rate constants | Eqs 8.36 to 8.40 | Structure of eqs 8.43 and 8.47 |
| Steady-state supersaturation | Eq 8.43 | Printed prefactor 1.22e-2, net exponent +1.19 eV; figure 8.38 readings |
| Equilibrium interstitials, C = 33e22 exp(-2.96 / kT) | Eq 8.44 with section 8.9 example values | Eq 8.48 identity within printed-constant rounding |
| TED duration tau | Eqs 8.46 and 8.47 | Printed prefactor 3.08e-15, exponent 3.57 eV; figure 8.40 readings; dose linearity, key point 8 |
| Total TED motion | Eq 8.48 | Temperature anomaly: 8.5 times more motion at 800 C than 1000 C |
| E_b = 1.77 eV | section 8.9, the book's fit to the figure 8.37 decay data | Carried as printed |
| a = 2.7e-8 cm; d_I = 51 exp(-1.8 / kT); C_Si = 5e22 | section 8.9 example, a as half the 5.41e-8 cm lattice constant | Carried as printed |
| f_I: B 1.0, P 1.0, As 0.4, Sb 0.02, Si 0.6 | Table 7.4 | Boron's 1.0 justifies the full multiplier in ted_anneal.py |
| Amorphization and boron-complex caveats | Note under eq 8.47; section 8.9 | Documented limits; depth argument provided for the SPE case. The amorphization half is now testable through damage.py eq 8.34, and the section 8.9 example is confirmed to sit below the threshold |
| Named TED sets (I7): `icf` default, `stolk1997_E311` sensitivity only | C-29; D-21 | Selected by registered name only; `tests/test_ted.py::test_stolk_1p38_is_sensitivity_set_not_default` |
| Printed results carried for comparison: S prefactor 1.22e-2, S energy 1.19 eV, tau prefactor 3.08e-15 s, tau energy 3.57 eV | plummer2023icf p.406, p.408 (registry ted.icf.S_pre, S_Ea VERIFIED VR#7; tau_Ea VERIFIED VP1201b; tau_pre per spec, verified in print) | Recomputed 1.2251e-2 (within the stated 1 %; rounds to 1.23e-2 at a = 2.7e-8 cm, D-21) and 3.0797e-15 (T2); `test_prefactors_1p22em2_and_3p08em15_from_registry` |
| Stolk E_311 = E_f - E_b = 3.18 - 1.8 = 1.38 eV; E_evap = E_b + E_m = 3.57 eV; eq 16 form 1/(4 pi alpha Gamma) exp((E_f - E_b)/kT) | stolk1997 journal p.6047 (PDF p.18) | verified in print (stolk1997 PDF p.18, read in I7). The prefactor needs Gamma = exp(S_f/k), not printed there: the set is refused on evaluation (C-29, D-21) |
| Stolk {311} dissolution activation 3.8 +/- 0.2 eV, a different quantity | stolk1997 journal p.6035 (registry ted.stolk1997.dissolution, VERIFIED VP1201b; page not opened in I7) | second-hand here. `TedSet` refuses it as a duration energy; `test_1p38_never_combined_with_3p8` |

### ted_anneal.py

| Item | Source | Verified against |
| --- | --- | --- |
| Box model: constant supersaturation for tau, then normal D | Figure 8.47 and key points 1 to 8, section 8.9 | Both figure 8.35 statements, inversion included |
| The box is the exact solution of the printed model, not an approximation of a decay | section 8.9 states that while enough clusters remain, growth and evaporation balance and hold the supersaturation steady. Eq 8.45 then fixes the escape flux at d_I C_I_max / R_p, constant because C_I_max is, so the stored dose drains linearly and clusters exhaust abruptly at tau | Noted because the opposite was assumed at first. Substituting a decaying supersaturation would depart from these equations rather than refine them |
| Depth-dependent supersaturation, S(x) = 1 + (S_max - 1) min(x/R_p, 1) | Eq 8.45 takes its gradient over the distance R_p, which fixes the interstitial profile; figure 8.39 draws it, with the surface as a sink at equilibrium and the level reached at the range | Surface value exactly 1, range value exactly S_max, monotonic. Conserves dose to 3e-16, holds the surface below the box result, and converges on the box to 3e-5 of peak when R_p is driven small enough that the ramp vanishes (tests 5 and 6) |
| Point defect enhanced diffusivity, D_eff = D_A (f_I C_I/C_I* + f_V C_V/C_V*) | Eq 7.52, with f_I and f_V per species from Table 7.4 | Boron has f_V = 0, so its enhancement is exactly the eq 8.43 supersaturation and every earlier boron result is unchanged (test 10). Arsenic takes 0.4 of it, antimony 0.02 |
| Retardation window, f_I S^2 - S + f_V = 0 | Derived from eqs 7.52 and 7.60, not printed | A vacancy diffuser is slowed between the roots and sped up outside them. Antimony is slowed only for 1 < S < 49 and arsenic only for 1 < S < 1.5; boron and phosphorus have no window (test 14) |
| Externally supplied supersaturation | Eq 7.52 does not depend on what perturbed the point defects | The one route by which anything this project does not model reaches a profile. Test 15 quotes an oxidation supersaturation from the Deal-Grove project and anneals under it, without recomputing it. Nothing here models oxide growth |
| All Table 7.4 species accepted | Eq 7.52 | Replaces the earlier boron-only restriction, which existed because eq 7.52 had not been read. A species with no Table 7.4 entry is refused rather than assumed (test 13) |
| Vacancy ratio during the transient, C_V/C_V* = 1 | Timescale argument, not a printed value, and weaker than it first looks. Antoniadis and Moskowitz Table III gives an equilibrium recombination lifetime of order 9000 s at 1000 C, but linearising their eq 14 gives a relaxation rate of S/tau_V, so under a supersaturation the vacancies respond in tau_V/S, about 14 s at S = 630. Against tau = 0.16 s that is a factor of ninety, enough for the frozen limit but two orders of magnitude rather than five. An earlier revision of this file compared against the raw tau_V and overstated the margin by the supersaturation itself | The alternative, eq 7.60's steady state C_V/C_V* = 1/S, is the long-time limit and is offered as the other bracket. The two differ by 0 percent for boron, 0.2 for arsenic and 7.2 for antimony, so the unsourced choice is not load-bearing (test 11) |
| D_A held at its intrinsic value through both phases | The figure 8.47 box model as printed | The default, and what the printed figure 8.35 checks run against |
| Concentration coupling, optional | Stated assumption, not a sourced equation. Eqs 7.41 to 7.44 are printed and eq 8.43 is printed, but nothing says the supersaturation and the concentration dependence multiply. Off unless asked for | Reduces to the intrinsic run to 7e-8 of peak far below ni, which is the regression that says it adds nothing where it should not (test 7). Above ni it raises D up to 43 times intrinsic at 1e15 cm-2 and diffuses correspondingly further, conserving dose (test 8). The figure 8.35 inversion survives with it on (test 9) |
| Cost of the coupling | Numerical observation | With both enhancements multiplying, D reaches a few times 1e4 of intrinsic and the eq 7.38 explicit bound follows it down. That is the practical argument for an implicit solver if this path is used beyond checking |
| Optional S(t, x) hook (I7), no default numbers | Vol I ch03 "The optional S(t) hook"; C-12: no source held prints a closed-form S(t) (stolk1997, eaglesham1994, cowern1999) | Hook mode without a callable or file is refused; neither module carries a peak value or time constant for it (`test_hook_has_no_default_numbers`). Absent, the closed-form result is bit-identical to a rebuild of the pre-I7 path (`test_hook_absent_matches_closed_forms`) |
| Hook S enters eq 7.52 (f_I S + f_V C_V/C_V*) | eq 7.52, Table 7.4; D-21 (design choice; equals D = S D_A for f_I = 1) | Constant S = 50 against solver.py at the eq 7.52 D: 3.6e-5 (B), 8.0e-5 (As) of peak, tolerance 1e-4 (design choice); the figure 8.47 box handed to the hook reproduces the closed-form 800 C, 120 s run to 2.0e-5 of peak, tolerance 1e-3 (design choice), 1e17 crossing 192.5 nm both |
| Hook solver: solvers.diffuse_fvm on a vertex grid, D multiplier per step, 2000 steps by default | D-21 (numerical setting) | Dose conserved to 3e-13 relative (T6, 1e-12) |
| Hook file: JSON {label, t_s, S[, x_um]}, bilinear inside the table, refused outside | D-21 | `test_hook_file_refuses_out_of_range_and_bad_tables`; label and sha256 recorded in `info["provenance"]` for the sidecar (I9) |
| Fig. 8.35 pair as data, `examples/example_b_10keV_ted.yaml` (800 C, 120 s) and `_hot.yaml` (1000 C, 10 s) | Vol I ch03 sec:imp:recipes; stand-in implant as below; grid 0-0.4 um, 801 points (self-test grid) | Both Fig. 8.35 statements (T8) and 1e17 crossings 135 / 192 nm (regression on self-test 4, T2); `tests/test_recipe.py`, D-22 |

### extrinsic.py

| Item | Source | Verified against |
| --- | --- | --- |
| Field-enhanced flux F = -h D dC/dx | Eq 7.40 | Fig 7.18 doubling claim |
| h = 1 + C / sqrt(C2 + 4 ni2), bounded by 2 | Eq 7.41, stated not derived | Limits 1 and 2; value 1 + 1 / sqrt(5) at C = ni |
| Field effects vanish below ni | figure 7.18 (the text rounds ni to about 8e18 at 1000 C) | h behavior below ni |
| Variable-D Fick equation | Eq 7.42 | Constant-D limit matches solver.py to 5e-16 |
| Erfc solution and its dose | Eqs 7.26 and 7.27 | Fixed-surface runs land both closed forms to 0.01 percent |
| Fig 7.18 conditions: 15 min at 1000 C, doubled-D comparison, initial phosphorus box 2e20 to 0.1 um | Caption figure 7.18; box read from the figure | 1e19 crossings 270, 273, and 226 nm |
| Fig 7.19 conditions: constant surface source, Cs = 1e20, D proportional to n / ni or its square | Section 7.10 text, figure 7.19 | Shape ordering: flatness 0.41, 0.61, 0.74; front width 322, 190, 126 nm |
| Difference scheme, face-averaged D, stability against the largest D | Derived from eqs 7.42, 7.37 and 7.38, documented | Constant-D regression; runtime bound check |
| Depth-varying diffusivity through d_fixed_cm2s | Same eq 7.42 scheme with D supplied on the grid rather than through a concentration map | Used by ted_anneal.py for the figure 8.39 profile; dose conserved to 3e-16 |

### predep.py

| Item | Source | Verified against |
| --- | --- | --- |
| Limited-source Gaussian and its surface value | Eq 7.15, restated eq 7.15 | Inversion identities to machine accuracy |
| Erfc predeposition and its dose | Eqs 7.26 and 7.27 | Numerical run through extrinsic.py lands the dose to 0.2 percent |
| Example givens: 900 ohm/sq, xj = 3 um, substrate 1e15 | eq 7.15 | Average conductivity 3.7 per (ohm cm) |
| Cs = 4e17 from Irvin's curve | eq 7.15, the book's figure 7.15 reading, taken as a printed given | Drive-in chain lands every printed value |
| Printed chain: Dt = 3.7e-9 cm2, 6.8 hours at 1100 C, Q = 4.3e13 | the well-design example | Computed 3.755e-9, 6.85 h, 4.313e13 |
| Boron solid solubility 2.5e20 at 950 C | the text, the only solubility value printed | Named constant, no general table |
| Predeposition answers: 5.5 s, Dt = 2.3e-14 | the text | Computed 5.53 s, 2.324e-14 |
| D = 1.5e-13 at 1100 C and 4.2e-15 at 950 C | The book's figure 7.14 readings | Table 7.2 lands 5.3 and 10.2 percent under them; both gaps measured by the self-test |
| Intrinsic D not valid at solid solubility | The book's own the text parenthetical | Now sized rather than only noted. ni_intrinsic gives 5.32e18 at 950 C, so boron at solid solubility sits 47 times above it, eq 7.44 raises D by 45 times at the surface, and rerunning the predeposition through the eq 7.42 solver delivers the printed dose in 0.109 s (0.110 s before I2, book constants) against the intrinsic 5.5. The example's own conclusion hardens by a factor of 50 (test 8). The intrinsic path is unchanged, so the printed arithmetic still reproduces |

### electrical.py

| Item | Source | Verified against |
| --- | --- | --- |
| Conductivity, resistivity and uniform sheet resistance | Eqs 7.1 to 7.3 | A uniform slab drives eq 7.4 back onto eq 7.3 to 5e-6 (test 1) |
| Sheet resistance of a non-uniform layer | Eq 7.4, transcribed as printed, with mobility supplied by the caller | Reproduces the printed average conductivity, 3.7 per ohm cm for the 900 ohm/sq and 3 um pair (test 3) |
| Junction at the background crossing | eq 7.4, stated with eq 7.4 | Numerical crossing matches the eq 7.15 closed form to 1e-4 and the printed 3 um to 0.7 percent, the printed-Dt rounding (test 2) |
| Lightly doped silicon mobilities, 1450 and 500 cm^2/V-s | Sze appendix H, "Properties of Si and GaAs" | Carried as the zero-doping limit only, and labelled as such everywhere |
| Electronic charge 1.602e-19 C | Gibbons section 3.3 unit-conversion list | Used only in eq 7.4 |
| Doping-dependent mobility, mu = (mu_max - mu_min)/(1 + (N/N_ref)^alpha) + mu_min | Caughey and Thomas eq 1, with Table I: holes 495, 47.7, 0.76, 6.3e16; electrons 1330, 65, 0.72, 8.5e16 | Limits, monotonicity, and the exact mean-of-limits value at N_ref (test 7). Clamped at the stated 1e20 validity bound rather than extrapolated |
| Field dependence, eqs 2 to 4 and Table II | Caughey and Thomas | Ledgered rather than consumed: diffusion here runs at no applied field, and the internal field enters through eq 7.41 instead. Its low-field limit v_m / E_c reproduces the printed 487 and 1375 cm^2/V-s and agrees with the Table I mu_max within 5 percent, an independent check on Table I from a separate fit (test 6) |
| Effective mobility implied by the printed example, 162 cm^2/V-s | Derived rather than read: eq 7.4 inverted over the drive-in profile using the printed 900 ohm/sq, 3 um and 4e17 | A route from printed numbers to a mobility without digitizing a curve. Shows the lightly doped constant overstates this layer 3.1 times, landing the sheet resistance correspondingly low, 292 against 900 (test 4). Caughey and Thomas independently gives 168 for the same layer, 3.7 percent from it |
| The well-design sheet resistance, computed rather than inherited | Eq 7.4 with Caughey and Thomas eq 1 | Returns 867 ohm/sq against the printed 900, 3.7 percent, from the profile alone (test 5). See Figure readings below: this is the one inherited reading that is now closed |
| Silicon atom density 5.02e22 cm^-3 | Sze appendix H | Independent printing of the 5e22 that ted.py carries from ICF section 8.9 |
| Named mobility models (I8): `caughey_thomas1967` default, `masetti1983` alternative | Vol I ch03 decision box; D-23 | The model name travels with every `mobility()` result and `mobility_model()` callable; the self-test prints `mobility_banner()`; `tests/test_mobility.py` |
| CT Table I values (as above) | caughey1967 Table I p.2192 (registry dev.ct.*, VERIFIED VR#16; C-08) | verified in print (registry; not re-read in I8). 1e15: n 1280.394, p 476.598 (T2 on 1280.39, 476.60); 1e18: holes 96.451, electrons 248.345 (T2 on 96.5, 248.3) |
| CT validity and clamp, 1e20 cm^-3, with a MobilityWarning | caughey1967 stated 10 percent; repo `CT_VALID_MAX_CM3` | second-hand. Clamped value equals the value at 1e20 exactly; warning text returned for the sidecar (`test_ct_clamp_warns_above_1e20`) |
| Masetti electrons, eq 1: As 52.2, 1417, 43.4, 9.68e16, 3.43e20, 0.680, 2.00; P 68.5, 1414, 56.1, 9.20e16, 3.41e20, 0.711, 1.98 (mu0, mu_max, mu1, C_r, C_s, alpha, beta) | masetti1983 eq 1, Table I p.766 (registry dev.masetti.elec_*, VERIFIED VR#15) | verified in print (registry; not re-read in I8). 1e18: As 283.783, P 276.962 (T2 on 283.8, 277.0); limit at 1e10: 1416.976, 1413.985 |
| Masetti holes, eq 4 (mu_max not reduced by mu0): 44.9, 470.5, 29.0, 2.23e17, 6.10e20, beta 2.00 | masetti1983 eq 4, Table I p.766 (registry dev.masetti.holes.*, VERIFIED VR#15) | verified in print (registry). 1e18: 160.312 (T2 on 160.31); limit at 1e10: 470.498; Masetti / CT 1.6621, CT -39.84 % (T2 on 1.66, -39.8) |
| Masetti holes alpha 0.719, p_c 9.23e16 | masetti1983 Table I, digits blotted; inferred to reproduce the printed 160.3 at 1e18 (registry UNVERIFIED; C-07, D-6) | own calculation |
| Competing Masetti C_s: B 5.10e20, As 3.34e20 | Build Spec OCR misreading; "not in the paper" (Vol I ch03, C-07) | Not carried (D-23); tests assert the stored values are 6.10e20 and 3.43e20 |
| Masetti validity: no clamp; MobilityWarning above 1e20 cm^-3 | T-I8-2 (D-6): no bound in the source as read; project validity C-11, C-31 | design choice |
| Well-design layer with Masetti holes | Eq 7.4 over the predep.py drive-in profile | 570.6 ohm/sq against CT 866.5 and the printed 900; reported, not asserted (no second script) |

### segregation.py

| Item | Source | Verified against |
| --- | --- | --- |
| Interface interchange and net rate | Eqs 7.47 and 7.48 | Structure of eq 7.49 |
| Interfacial flux, F = h (C_A / m - C_B) | Eq 7.49 | Reduces to the mirror boundary at h = 0, matching solver.py to 0.0 exactly (test 2) |
| Segregation coefficients, m = C_Si / C_SiO2: boron 0.3, arsenic, antimony and phosphorus 10 | Eq 7.50, stated as approximate and usually temperature activated | Boron below one and the donors above it, which is the direction the text describes (test 1). Holding everything but m fixed, the boron value loses 5.2 times the dose of the donor value (test 5) |
| The eq 7.50 ratio as a boundary condition | the text: in steady state the flux vanishes and the concentration is discontinuous across the interface | A fast interface holds C_Si / C_ox at 0.3000 at the surface while the bulk is still settling (test 4a); a thin slab driven to equilibrium lands the closed-form partition, 23.08 percent of the dose staying in silicon (test 4b) |
| h, the mass transport velocity | Not printed. the text says only that h sets the speed at which equilibrium is reached and that both h and m may be activated; the text says process simulators carry fitted values | Caller parameter, bracketed by its two limits rather than guessed. Test 6 sweeps six decades and finds loss linear in h below 1e-10 cm/s, saturating above 1e-7 where diffusion in the silicon becomes the limiting step, so any fitted h falls between behaviours the tests already pin |
| Dose accounting across the interface | Construction | Silicon plus oxide balances the starting dose to 1e-14 (test 3) |
| Moving interface, dC/dt = D d2C/dx2 + v dC/dx | Frame fixed to the advancing boundary, with v = 0.44 dX_ox/dt from the ICF chapter 6 consumption fraction. The drift is upwinded | At zero growth it reproduces the static solver to 1e-6 of peak, differing only in time step (test 7). Dose balances against the starting dose plus what the interface sweeps in, to 3e-9 (test 9) |
| Pile-up and depletion at a growing interface | Figure 7.21: arsenic and phosphorus pile up in front of the moving interface while boron is depleted | Reproduced from eq 7.50 alone. Over 30 minutes of wet oxidation at 1000 C the interface advances 91 nm; phosphorus builds to 1.86 times the bulk over a pile-up length of 26 nm, boron falls to 0.09 times it (test 8). The spike is local and returns to the bulk value, which is the printed shape |
| Combined advection-diffusion stability, 2r + v dt/dx <= 1 | Construction. Eq 7.38's r <= 1/2 is the drift-free corner of it | The two terms share one budget rather than each taking their own; taking r = 1/2 with any drift makes the node's own weight negative and the scheme diverges. Checked at runtime |
| Semi-implicit exchange term | Numerical choice, documented | The eq 7.49 exchange is stiff on a half cell, so it is solved with the oxide box at the new time level while diffusion stays explicit under eq 7.38. The h = 0 case still reproduces solver.py exactly, which is the check that the treatment changed no physics |

### damage.py

| Item | Source | Verified against |
| --- | --- | --- |
| Displacement energy E_d, about 15 eV | section 8.8 | Eq 8.32 evaluation |
| Kinchin-Pease, n = E_n / (2 E_d) | Eq 8.32, reference [8.20] | Printed 30,000 / (2 x 15) = 1000 |
| Cascade arithmetic: 23 nm range, about 90 planes at 0.25 nm, about 333 eV each | section 8.8 | Through Table 8.1: 22.6 nm, 90 planes, 332 eV |
| Figure 8.25 observation: about 800 initial displacements at 5 keV | section 8.8 | Ratio 4.8 against the eq 8.32 estimate of 167 |
| The +1 model: one net interstitial per ion, mirroring the implant | section 8.8, reference [8.24] | The identity ted.py's eq 8.46 consumes |
| Critical energy density for amorphization, 5e23 eV/cm3 | eq 8.34, reference [8.26] | Carried as printed |
| Amorphization dose, E_cr = Phi N S_n(E) | Eq 8.34 | Reproduces the eq 8.34 worked example, 4.17e13 against the printed 4.2e13 for arsenic at 100 keV (test 5), and the text's light-ion statement, 1.59e15 for boron, from the Gibbons boron sheet value of 31.45 keV/um at 100 keV, against its "greater than 1e15" (test 7) |
| Nuclear energy loss for arsenic at 100 keV | Two printings: 1200 keV/um read off figure 8.19 by the book itself in the eq 8.34 example, and 1431 keV/um tabulated in column 9 of the Gibbons arsenic data sheet | They disagree by 19 percent, which passes straight into the dose since eq 8.34 is an inverse: 4.17e13 against 3.49e13. Both carried, neither corrected (test 6). The figure reading is the one that reproduces the printed answer |
| Nuclear energy loss for phosphorus at 100 keV, 372.2 keV/um | Gibbons phosphorus data sheet, column 9 | Settles an assumption the project had been carrying unchecked. The note under eq 8.47 restricts eq 8.46 to doses below the amorphization threshold, and the section 8.9 TED example runs 100 keV phosphorus at 5e13. Eq 8.34 puts the threshold at 1.34e14, so that example sits at 37 percent of it and may use R_p as printed. Arsenic at the same energy and dose would not (test 9) |

### masking.py

| Item | Source | Verified against |
| --- | --- | --- |
| Peak-concentration masking criterion | Eq 8.15 | Round trip: the eq 8.9 Gaussian at the computed thickness equals CB |
| Thickness, xm = Rp + m dRp | Eq 8.16 | Printed 0.107 um; computed 0.1071 |
| Transmitted dose and the erfc identity | Eqs 8.17 to 8.19 | Printed (Q / 2) erfc(1.636) = 2.1e13; computed 2.07e13; numerical tail integral within 0.06 percent |
| Example moments: 36.2 and 15.2 nm at 50 keV, 56.1 and 22 nm at 80 keV | Table 8.1, delivered by range_tables.py | Asserted equal to the printed values |
| Silicon moments applied to polysilicon | The book's own move in the example | Inherited exactly as the example does |
| Silicon-equivalent thickness of a screen oxide, t_eq = t_ox Rp_Si / Rp_ox | A stated construction, not a printed model. No source here gives a two-layer implant treatment; what is sourced is the pair of range tables underneath it. Both ranges are Gibbons (silicon and dioxide sheets) so the ratio stays within one stopping model; t_eq is then subtracted from whichever silicon range is in use (fixed 2026-12-12, referee audit finding 3: it had mixed ICF Table 8.1 silicon with Gibbons oxide) | Reduces to the bare implant as the oxide vanishes, in range to 1e-6 and in profile to 2e-8 of peak (test 8). Assumes range is lost in proportion to distance travelled, the same linear reading that makes eq 8.16 work, and ignores the extra straggle a layer boundary adds |
| Dose reaching the silicon through a screen oxide | Eq 8.19 evaluated with the oxide's own moments | At zero thickness it returns 99.87 percent rather than 100, and that shortfall is exactly the Gaussian tail above the surface, checked against the closed form in test 8. It is the dose-normalization convention above, surfacing where it should. The profile in the silicon is normalised on x >= 0 to this dose, so the oxide loss is taken once (fixed 2026-12-12, referee audit finding 2: the shifted Gaussian had dropped its x < 0 part as well, a second loss) |
| Refusing to screen through a masking thickness | Construction | An oxide past the ion's range would put the shifted peak above the surface; the screen path raises and points at the masking equations instead (test 9) |

### lateral.py (milestone I5)

| Item | Value | Source | Status |
| --- | --- | --- | --- |
| Edge and opening factors, eqs 1-2 of specs/I5_lateral.md | 0.5 erfc(-x / (sqrt 2 sigma_x)); 0.5 [erfc((x - a)/(sqrt 2 sigma_x)) - erfc((x + a)/(sqrt 2 sigma_x))] | furukawa1972 eq 8 (Vol I ch03 eq:imp:edge, eq:imp:opening; ICF eqs 8.20-8.21 same structure), standard normalised erfc | second-hand (equations via Vol I ch03; pages not opened in this task) |
| sigma_x = dR_perp / sqrt 2 | exact | furukawa1972 p.142; D-5 | second-hand (via Vol I ch03 and registry notes) |
| Furukawa <dX>, P 40, 60, 100 keV; As 100; B 100 | 175, 249, 393; 146; 1267 Angstrom | furukawa1972 Table I(a), JJAP 11 p.138; registry imp.furukawa.dX.* (VERIFIED VR#27) | verified in print (registry verified-image) |
| Furukawa interpolation, P 50 keV | 21.2 nm; x sqrt 2 = 29.98 nm (30.0) | linear between table energies (spec Acceptance T-I5-1); own calc tcad-plan `figures/src/lateral_spread.py` prints 21.2 and 30.0; `test_furukawa_interp_p50keV_21p2nm` (T2) | own calculation |
| Gibbons lateral standard deviation (radial dR_perp), B, P, As, Sb at 20, 50, 100, 150 keV | 16 values in `GIBBONS_DRPERP_UM` | gibbons1975 LSS sheets (gibbons1975_si_sheets p6 B, p24 P, p4 As); registry imp.gibbons.<ion>.<E>keV.dRperp (VERIFIED VP1201c) | verified in print (registry verified-image) |
| Gibbons interpolation | log-log inside 20-150 keV, refused outside; P 40 keV 0.02513 um and 60 keV 0.03570 um against the sheet's 0.0250 and 0.0356 (D-5) | D-19 | design choice |
| Default lateral source | gibbons1975 (dR_perp), sigma_x = column / sqrt 2 | D-5 (C-13, C-41 settled) | design choice (maintainer delegation, spec Acceptance) |
| Hobler Tables 1, 2, 5 coefficients (B, P, As, Sb), 10-300 keV validity | as in `HOBLER_RP`, `HOBLER_SIGMA_Z`, `HOBLER_SIGMA_X` | hobler1987 eqs 9a-9b, 10a-10b, p.448, p.451-452, as transcribed in tcad-plan refs/sources_C_process.md 4c (one reader) | second-hand |
| Hobler cross-check at z' = 1 (not asserted, T-I5-2) | B 100 keV 90.4 nm, P 50 keV 23.5 nm, P 100 keV 40.1 nm, As 100 keV 17.5 nm; Rp(100 keV) B 0.313, P 0.129, As 0.0676 um | own calc with `hobler_sigma_x_um`, `hobler_rp_um` on the second-hand coefficients; agrees with appB tab:b-ted | own calculation (second-hand inputs) |
| Hobler B 100 keV, z' = 2 | -13.3 nm, refused | hobler1987 fit outside validity (Vol I ch03 open item); `test_hobler_negative_sigma_refused` | own calculation |
| Lateral decades, 31 nm placeholder sigma | 0.1, 0.01, 0.001 at 39.73, 72.12, 95.80 nm under the mask (benchmark 39.7, 72.1, 95.8, T2); linear in sigma | own calc tcad-plan `figures/src/F9_masked_implant.py` (Vol I ch03 Fig F9 caption); `test_lateral_decades_scale_linearly_with_dRperp` | own calculation |
| 31 nm | placeholder input of the F9 figure only (Gibbons' radial 30.4 nm), never a Cartesian default | spec Acceptance; D-5 | placeholder |
| Half peak at the edge; opening integral 2a | 0.5 to 1e-12; 2a to half a grid cell | Vol I ch03 acceptance tests 1, 2; `test_mask_edge_is_half_peak`, `test_opening_dose_conserved` | design choice (tolerances stated in Vol I) |

### solvers/ (milestone I6)

| Item | Value | Source | Status |
| --- | --- | --- | --- |
| Explicit scheme kept as reference, `solvers.diffuse_legacy` = `solver.diffuse` | eq 7.37, limit r = D dt/dx^2 <= 0.5 (eq 7.38) | plummer2023icf eqs 7.37-7.38; see the solver.py ledger | second-hand (spec) |
| FVM flux, face spacing, harmonic-mean face D, zero-flux conservation | eq 2 of specs/I6_fvm_solver.md | own derivation, Vol I ch03 "New solver" | own calculation |
| Crank-Nicolson | (I - dt/2 L) C^{n+1} = (I + dt/2 L) C^n | Vol I ch03 | second-hand (spec) |
| BE half-steps at start, default | 4, replacing the first two CN steps | giles2006 (C-32 settled) | second-hand |
| BE half-steps, option | 2, replacing the first CN step | rannacher1984 | second-hand |
| Picard tolerance; cap | 1e-8 relative (max norm); 20 iterations | spec Parameters (Vol I ch03) | design choice |
| Picard form, boundary data, segregation Robin flux g_b (C_0 - m C_ox), g_b = a (h/m)/(a + h/m), a = 2 D_0/h_0 | | D-20; eq 7.49 flux form from the segregation.py ledger | design choice |
| F8 prototype problem | D 1 (1e-8 cm^2/s = 1 um^2/s), -0.5..0.5, box C0 = 1 for abs(x) < 0.02 (20 cells), 78 cells, h_min 0.002, growth 1.12, T 0.001 | Vol I ch03 Fig F8 caption; tcad-plan `figures/src/F8_rannacher.py`; rebuilt in `tests/fvm_reference.py` | own calculation |
| min C after n = 4: plain CN; four half-steps; two half-steps | -0.03493 (benchmark about -0.035, T2 +/- 0.0005); +1.2e-11; +6.4e-12 (floor -1e-12) | own calc `F8_rannacher.py` (prototype -0.0349, 0.0000, 0.0000); engine identical; `test_plain_cn_goes_negative_guard`, `test_box_profile_min_c_nonnegative_with_four_half_steps` | own calculation |
| Observed order, four half-steps, n = 8 -> 1024 | 2.00 at every refinement (floor 1.8, T7) | `F8_rannacher.py` (prototype 2.0 from n = 8 -> 16); `test_rannacher_error_order_two_on_graded_grid` | own calculation |
| Four- vs two-half-step error ratio, n = 512 and 1024 | 3.827 (benchmark about 3.8, T2 +/- 0.05) | `F8_rannacher.py`; `test_four_vs_two_half_step_error_ratio_fine_dt` | own calculation |
| Max-norm error n = 1024: CN / +2 / +4 | 4.19e-8 / 1.73e-8 / 6.60e-8 (engine; not asserted) | Vol I ch03 tab:imp:rannacher 4.2e-8 / 1.7e-8 / 6.6e-8; spec Acceptance: prototype only; `test_error_table_n1024_matches_prototype` skipped (T-I6-1) | own calculation |
| FVM vs explicit, boron 1000 C (icf, exact; D 1.397e-14 cm^2/s), 600 s, dx 1e-4 um | max difference 6.7e-7 of peak (tolerance 1e-6 of peak) | Vol I ch03 "Boundaries and coupling"; `test_fvm_matches_explicit_constant_D` | own calculation |
| Constant surface, Cs 1e20, D 2.5e-13, 900 s, 0-2 um, 4000 cells, 2000 steps | worst 2.2e-5 relative above 1e-3 Cs; dose 1.6926e15 cm^-2, 7.2e-7 from eq 7.27 (tolerance 1e-4 each) | plummer2023icf eqs 7.26-7.27; inputs from extrinsic.py test 3; `test_fvm_constant_surface_erfc_and_dose` | own calculation |
| Gaussian spreading, solver.py test 1 inputs, 1600 cells, 200 steps | dRp 64.626 nm against sqrt(dRp^2 + 2Dt) 64.626 nm, 1.7e-9 relative (tolerance 1e-4) | eq 8.9 spreading law; `test_fvm_gaussian_spreading` | own calculation |
| Dose conservation on the F8 grid, constant, cell-array and D(C) | relative <= 1e-12 for every start-up | spec benchmark; `test_fvm_dose_conserved` | own calculation |
| Time-dependent D multiplier (I7) | explicit CN half at t_n, implicit half at t_n+1, BE half-step at its end time | I6 spec Interface ("TED/OED as a time-dependent multiplier"); D-21 | design choice |
| Multiplier identities | constant k equals D k to 1e-12 of peak; m = 1 bit-identical to none; dose 1e-12 with m(t, x) | `test_fvm_time_multiplier_identities`, `test_fvm_time_multiplier_sees_step_times` | own calculation |
| `Grid.vertex(x)`: values on legacy nodes, half end cells, face spacing = node spacing; no-flux only | against solver.py, boron 1000 C 600 s, dx 1e-4 um: within 1e-6 of peak (I6 tolerance); at dx 5e-4 the explicit solver's own step error is 9e-6 | D-21; `test_vertex_grid_matches_legacy_semidiscretization` | own calculation |

### export.py (milestone I9)

| Item | Value | Source | Status |
| --- | --- | --- | --- |
| File layout: root attrs, /mesh/x, /fields/<species>, /fields/net_doping (activation assumed_full), /layers/oxide_thickness, /layers/x_original_surface, optional /fields/interstitial_supersaturation | as listed | Vol I ch01 tab:suite:h5; specs/I9_export.md Interface | design choice (spec) |
| Schema versions | 1.0 (1D), 1.1 (2D, fields [n_y, n_x], /mesh/y depth, /mesh/x lateral) | Vol I ch01 tab:suite:h5, ch03 sec:imp:export; axis meaning D-25 | design choice (spec; axes D-25) |
| Version rule | same MAJOR, MINOR not above the reader's (reader knows 1.1); refusal names both versions | Vol I ch01 "Versioning and refusal rules"; `test_reader_refuses_other_major` | design choice (spec) |
| net_doping consistency | 1e-12 relative | Vol I ch01 invariant 3 (spec Parameters); `test_payload_invariants_without_h5py`, `test_export_roundtrip_and_invariants` | design choice (spec) |
| Dose check on export | 1e-3 relative; raises on failure | Vol I ch03 sec:imp:export (spec Parameters); `test_gaussian_shallow_dose_shortfall_recorded` | design choice (spec) |
| Gaussian analytic-peak shortfall | 0.5 erfc(Rp / (sqrt 2 dRp)) above the surface plus 0.5 erfc((x_max - Rp) / (sqrt 2 dRp)) beyond the grid | eq 8.9 normal tails, own derivation (D-25) | own calculation |
| Example recipe (boron 10 keV, 5e13 cm^-2, 0-0.4 um, 801 points) | shortfall 2.8743 % above the surface (7.6e-46 beyond); on-grid dose 4.8563e13 cm^-2; 4.3e-6 from Q (1 - shortfall) | Table 8.1 moments via range_tables.py; `test_gaussian_shallow_dose_shortfall_recorded` | own calculation |
| Mobility validity warning | above 1e20 cm^-3, per species, for the active model | electrical.py `CT_VALID_MAX_CM3`, `MASETTI_WARN_ABOVE_CM3` (see the electrical.py ledger; D-23); `test_warnings_copied_placeholder_and_ct_validity` | second-hand (as electrical.py) |
| Integration file (writer side) | N_A 1e16, N_D 1e17 cm^-3 (spec Parameters, Vol I ch05); grid 0-2 um, 201 nodes, junction 0.995 um (D-25); doses 9.95e12 and 1.005e12 cm^-2 at T6 | `test_abrupt_junction_payload_doping_and_dose`, `test_abrupt_junction_file_for_vbi_0p77384` | design choice (inputs); own calculation (doses) |
| V_bi of that file | 0.77384 V, asserted by the device repo (T-I9-1) | Vol I ch05 "Cross-repository check", own calc `figures/src/F11_pn_equilibrium.py` (tcad-plan registry `bench.pn.Vbi`, recomputed VR#21); `test_vbi_0p77384_from_file_doping` skipped | own calculation (not asserted here) |

### interactive.py and examples.py (D-29)

`interactive.py` holds the plot functions the notebooks in `examples/notebooks/` call. Every curve comes from the
modules above with the set named in the figure; a refusal is drawn as text, and package warnings are written under
the plot. Its own numbers are slider defaults and one demonstration problem:

| Item | Value | Source | Status |
| --- | --- | --- | --- |
| Defaults of `ted_anneal` | B 10 keV, 5e13 cm-2; 800 C 120 s against 1000 C 10 s | the Fig. 8.35 pair of `examples/` and fig14 | as those (D-22) |
| Defaults of `electrical_readout` | Cs 4e17 cm-3, Dt 3.7e-9 cm2, background 1e15 cm-3; 867 ohm/sq | the well-design example (predep.py, electrical.py ledgers); `tests/test_interactive.py` | regression |
| Defaults of `implant_profile`, `masked_implant`, `pearson_shape` | B 40 keV; P 50 keV 1e15 cm-2 gibbons1975; gamma 0.5, beta 3.5, Rp 100 nm, dRp 40 nm | design choice (slider starting points inside every table) | design choice |
| `solver_startup` problem | unit box 0.2 um wide, 200 uniform cells over 1 um, D 1 um2/s, t 1 ms; reference = default start-up with 4096 steps | own construction, not the Vol I F8 grid (that one lives in `tests/fvm_reference.py`) | design choice |
| Style | `paperstyle.apply(usetex=False)`, the palette and sizes of `paperstyle.py` shared with `scripts/make_figures.py` | `tests/test_interactive.py::test_style_is_paperstyle_without_latex` | design choice (D-30) |

`examples.py` returns paths of the example recipes packaged under `implant_diffusion/data/examples/`, byte-identical
copies of `examples/` (`tests/test_examples_packaged.py`); it reads nothing and adds no loader (D-22).

### scripts/make_figures.py and scripts/make_demos.py

The figure script is `scripts/make_figures.py` and writes to `docs/figures/`
(D-27); from I9 to D-27 it was `figures/make_figures.py` (Vol I ch03 docs
item 8), before I9 `src/implant_diffusion/figures.py` with a root wrapper.
Every figure uses the settings of `paperstyle.py` (D-30) and is written
as a PNG and a PDF (the PDFs in `docs/figures/pdf/`). The README caption names the source, the parameter sets and the
computing module; the report keeps them as caption and source lines, and
`tests/test_figures.py` checks that each source line names a module. The
script writes a text report of what each figure plots, at 6 significant
digits, the same with and without LaTeX; CI diffs it against
`tests/data/figures_report_expected.txt` (gate V5, D-26, D-28, D-30).

Every curve is computed by the package. The only plotted numbers not
computed by the package are Stolk's printed supersaturations in fig13,
read from `scripts/data/stolk1997_supersaturation.csv`, whose rows carry
their own source and status. No figure traces, digitizes or redraws
printed data. Refused combinations are not drawn (D-28).

| Figure | Conditions | Source of those conditions |
| --- | --- | --- |
| fig01 species comparison | B, P, As, Sb at 100 keV, 1e15 cm-2 | Table 8.1 moments via range_tables.py |
| fig02 Pearson plane | Regions I to VI from `classify_pearson_type`, Type II and Type V curves, the bell floor, the four anchors; panel (b) Type II and Type V profiles built from Rp 0.80, dRp 0.05 um, 1e14 cm-2 | Ashworth criteria eqs 10, 13, 16 and figure captions; the Type II and V moment vectors are own constructions (D-8) |
| fig03 anchors through their type | All four anchor implants, 1e15 cm-2, each against its Gaussian | Ashworth figure captions |
| fig04 three-moment constructions | Boron 40 keV joined half-Gaussian and Edgeworth; Edgeworth at higher energies until refused (200 keV refused, not drawn) | Gibbons section 4.3, eqs 4.7-4.11 |
| fig05 local TRIM runs | 0.5 to 100 keV, three species; measured kurtoses against Gibbons eq via Ryssel eq 11 | Run conditions per entry in range_tables.py |
| fig06 masking | (a) As at 50 and 80 keV, 2e15 cm-2, CB 1e16 through the gate mask; (b) P 50 keV, 1e15 cm-2 at an opaque edge, lateral set gibbons1975 | Gate-masking example, eqs 8.15-8.21; D-5 |
| fig07 lateral sources | P 50 keV: gibbons1975 (default), furukawa1972, hobler1987 at z/Rp = 1 (second-hand, C-41); the placeholder has no source and is not drawn | lateral.py ledger |
| fig08 damage and timescales | Eq 8.34 threshold at 100 keV for three species against 5e13 cm-2; eq 8.33 stopping times | Gibbons nuclear stopping; section 8.8 times |
| fig09 diffusivity sets | 800 to 1200 C; icf, fair1981, fahey1989_suprem, haddara2000 (boron, 850 to 1000 C only), never mixed | Tables 7.2, 7.3; Fair 1981; Fahey 1989 Table IV; Haddara 2000 eq 4 |
| fig10 predeposition and drive-in | 950 C predep; Dt = 3.7e-9 cm2 drive-in; substrate 1e15 | Well-design example |
| fig11 extrinsic diffusion | 1000 C, set icf; panel (b) D scale and time are stated stand-ins | Figures 7.18 and 7.19 conditions |
| fig12 solver start-up | Graded 78-cell grid, unit box, D = 1, T = 0.001 (`tests/fvm_reference.py`); start-ups none, rannacher2, giles4 | Vol I ch03 Fig F8 prototype; rannacher1984, giles2006 (C-32) |
| fig13 TED closed forms | P 100 keV, 5e13 cm-2, 650 to 1050 C, set icf; Stolk model points 800 C ~4000 and 1000 C ~400 (verified in print, p.6047), experiment band 20-200 at 1000 C (second-hand, specs/I7_ted.md) | Section 8.9 example; `scripts/data/stolk1997_supersaturation.csv` |
| fig14 TED inversion | B 10 keV, 5e13 cm-2; 1000 C 10 s against 800 C 120 s | Figure 8.35 claims, stated stand-in implant |
| fig15 segregation | (a) uniform 1e18 cm-3 under 30 min wet oxidation at 1000 C, P and B; (b) boron 1e15 cm-2 Gaussian, 1800 s, h swept 1e-12 to 1e-6 cm/s | Figure 7.21 shape; eqs 7.49, 7.50 |
| fig16 electrical readout | Mobility 1e14 to 1e20 cm-3 for caughey_thomas1967 (default, clamped at 1e20) and masetti1983; well-design drive-in, 867 ohm/sq (CT) and 571 ohm/sq (Masetti) against the printed 900 | Caughey and Thomas eq 1, Table I; Masetti eqs 1, 4, Table I |

| Demo (scripts/make_demos.py) | Conditions | Source |
| --- | --- | --- |
| demo_ted_inversion.gif | B 10 keV, 5e13 cm-2 at 1000 C for 10 s and at 800 C for 10 s D(1000)/D(800), equal ordinary Dt; sets icf | Figure 8.35 pair (examples/), design choice of equal Dt (D-28) |
| demo_masked_anneal_2d.gif | P 50 keV, 1e15 cm-2 at an opaque edge, gibbons1975; inert anneal at 1000 C up to 1800 s, D from set icf; exact product of two 1D `diffuse_fvm` solves | D-28 |
| demo_solver_startup.gif | The fig12 problem stepped with dt = T/4: exact, none, giles4 | As fig12 |

Two figure-only notes. The concentration-dependent panel normalizes
each case to the same surface diffusivity, so it compares shapes, not
depths. The implant panels show no channeling tails, since neither a
Gaussian nor a Pearson can produce one; the book's corresponding
plots are Monte Carlo simulations into crystalline silicon.

## Machine-checked records (R1)

Every number above also has a record in `src/implant_diffusion/data/provenance.yaml` (source, page, table cell,
printed text and units, who read it on which page image, and the uncertainty the source states). Run
`python scripts/check_provenance.py --list` for the current pass and fail list; spec `specs/R1_rigor_layer.md`,
decision D-35. Where this file and a record disagree, the checker's failure list names the site. Pages read on the
image in the R1 pass (2026-12-04): plummer2023icf PDF p.321 (Table 7.2), p.333 (Table 7.3 and its example),
p.343 (Table 7.4) and p.406 (eq 8.43 values). Not recorded, so listed as untraced: `SRIM_SR_NM` and `TRIM_RUNS`
(local SRIM and TRIM runs, no printed page).

## Table numbering in the source

The prepublication text cross-references its own diffusivity tables
inconsistently, so the numbering used here was settled by finding each
table rather than by following the citations.

Table 7.2, on Table 7.2, is the single-Arrhenius intrinsic fit: silicon
self-diffusion plus five dopants, D(0) and E_A. Table 7.3, on Table 7.3,
is the concentration-dependent set, D0, D+, D- and D= by species.
This project uses those two names, and both have been checked term for
term.

Two citations in the text point elsewhere. The sanity check
reads the single-Arrhenius arsenic pair, 9.17 and 3.99, out of what
it calls Table 7.3; those numbers are in Table 7.2. The section 8.9 TED
example takes silicon self-diffusion, 560 and 4.76, from what it
calls Table 7.5; that pair appears in Table 7.2 and again in the
silicon column of Table 7.3. Neither affects a value, since the
numbers themselves are unambiguous, but a reader chasing the printed
table numbers will not find them where the text says.

## The two range sources

Two independent tabulations of range and straggle are carried.
Plummer Table 8.1 is primary: boron, phosphorus, arsenic and antimony
from 10 to 200 keV, two moments each. Gibbons, Johnson and Mylroie is
secondary: the same four species in silicon from 10 to 1000 keV, with
a third moment, which is what makes an arbitrary-energy Pearson
profile possible at all.

The two disagree. Table 8.1 straggle runs 19 to 29 percent above the
Gibbons values for arsenic and 19 to 46 percent above for boron;
projected ranges cross over, Gibbons higher at low energy and lower at
high. These are different stopping models, and each Gibbons page names
its own: Lindhard, Scharff and Schiott for arsenic and antimony, Eisen
for boron. Test 10 measures the disagreement and fails if either table
is edited without re-reading its page.

Gibbons states his own accuracy in section 4.2: about 10 percent on
ranges, 20 percent on standard deviations, with the last printed digit
not significant. That sets the bar for reading the disagreement.
Arsenic, at 19 to 29 percent on straggle, sits near it. Phosphorus,
within 8 percent, is inside it. Boron at up to 46 percent and antimony
at 63 to 133 percent are well outside, so those two cannot be the same
data rounded differently.

Gibbons' own error analysis in section 3.2 is suggestive on antimony:
it singles out antimony in silicon as the case where the third-moment
series truncation error becomes undesirably large. The species his
method handles worst is the species where Table 8.1 disagrees most.
That is a correlation rather than a demonstration, and stands as one.

Which source Table 8.1 actually follows was an open question: ICF
cites Gibbons as reference [8.5] for that very table, and the two do
not match. Nothing printed settles it. Local SRIM 2013 range tables
for boron, phosphorus and arsenic narrow it without closing it, and
test 12 asserts only the part that holds across species.

On projected range the result is consistent: for both species where
all three sources exist, Table 8.1 sits nearer SRIM than Gibbons does,
3.5 against 8.4 percent mean deviation for boron, 5.7 against 16.9
percent for arsenic.

On straggle the result splits by species. Boron puts Table 8.1 within
2.3 percent of SRIM and straddling it, against a Gibbons deficit of
21.6 percent that never changes sign, the classic signature of
Lindhard-Scharff-Schiott theory underestimating straggling. Phosphorus
agrees, at 4.2 percent. Arsenic reverses it: Table 8.1 runs 21.3
percent above SRIM while Gibbons lands within 3.3 percent.

That reversal stood unexplained for a while, with one suspect. SRIM
range tables compute straggle analytically from stopping
powers rather than by Monte Carlo, so for a heavy ion the SRIM straggle
is itself the least certain number in the comparison, and a TRIM run
was named as the thing that would decide it.

The run has since been made: arsenic at 100 keV, 25000 ions, and it
clears the question up. Measured straggle is 25.0 nm. Table 8.1 gives
26.1, high by 4.4 percent. The SRIM range table gives 20.6 and Gibbons
20.7, low by 17.6 and 17.2 percent. So the analytic straggle was the
outlier, Table 8.1 was never the problem, and Gibbons underestimates
straggling for arsenic by the same margin it does for boron. The
Lindhard-Scharff-Schiott signature holds across species after all; what
broke the pattern was the arbiter rather than the sources being judged.
Projected range is unaffected either way, with Table 8.1 3.4 percent
under the measurement. Test 20 asserts it.

Worth keeping in view: this is one Monte Carlo run at one energy
deciding between three tabulations. It is enough to identify the
outlier, since the three disagree by far more than a single run's
scatter, and not enough to calibrate anything.

Because they disagree, they are never mixed. build_implant_profile
stays on Table 8.1 and requires shape moments from the caller.
build_implant_profile_gibbons takes range, straggle and skewness from
one Gibbons page and kurtosis from equation 11, so a profile is always
internally consistent with a single stopping model.

## The ni(T) extrapolation

Chapters 7 and 8 print the intrinsic carrier concentration at exactly
one temperature, 7.14e18 cm^-3 at 1000 C, and give no functional form.
Athena eq 3-7 supplies the form,

    ni = NI.0 exp(-NI.E / kT) T^NI.POW

and section 6.35 names the three parameters, but the manual keeps
their numerical defaults in material files that were not available.
The constants used are therefore Morin and Maita's, which fit this
same form: 3.87e16, 0.605 eV, 1.5.

This is an extrapolation and is labelled one everywhere it appears.
Morin and Maita fit measurements below 700 K; the process window here
is 1073 to 1473 K. Two things support using it anyway: Athena applies
the identical form at process temperature for its own diffusion
calculations, and the result lands within 0.8 percent of the single
value ICF prints (exact constants, 7.082e18; 0.9 percent, 7.074e18, with
the book's T + 273 and 8.617e-5), inside the kelvin-rounding band this
project already carries. That one anchor is the entire available validation, and the
self-test asserts it.

Nothing that reproduces a printed answer depends on it. The pinned
1000 C constant serves those; ni_intrinsic serves temperatures the
book does not cover.

## Semi-infinite against infinite moments

The Ashworth abstract states that earlier Pearson fits to implant
profiles often failed because semi-infinite moments were used where
infinite moments were required, the substitution being valid only when
surface concentration is negligible. This project sits on both sides
of that line, and the consequences are tested rather than assumed.

moments.py integrates from zero, the wafer surface; Ashworth defines
moments from negative infinity. None of the four anchor implants has
negligible surface concentration, the boron 40 keV 45-degree case
reaching about 44 percent of peak, so measuring moments back off an
anchor profile on a wafer grid does not return the fitted values.
range_tables.py test 8 asserts exactly that. The profiles.py round
trips therefore use buried profiles, where surface concentration is
around 1e-14 of peak and the two definitions coincide; that choice is
a requirement of the source, not a convenience.

## Deviations from printed sources

One, in profiles.py, documented at the point of use.

**Pearson IV sign convention is not a deviation.** The type IV
exponent sign matches Ashworth eq 15 once the sign convention is
followed through, so it is listed here to keep it from being mistaken
for one.

Eq 15 defines A = m r b1 / n together with
n = -r b1 / sqrt(4 b0 b2 - b1^2). Substituting the second into the
first gives A = -m root, which is negative everywhere in type IV,
since b2 < 0 throughout that region. This module carries A as the
magnitude, m root, equal to root / (2 |b2|), and n therefore takes
the opposite sign to the printed one. Both flips enter only through
u = y / A - n / r, so u changes sign, and the density

    -m ln(1 + u^2) - n arctan(u)

is invariant when u and n flip together. The implemented function is
therefore identical to eq 15 as printed, written with A positive.

That identity explains, rather than excuses, the five checks the
sign already passed: moment round trip through moments.py; rebuild of
Ashworth figures 4 and 6; agreement to 1e-14 with Athena eq 3-189;
agreement to 1e-14 with Ryssel eq 5; and Ryssel printing the bracket
exponent as +1/(2 b2) with a negative arctangent term, which is the
positive-A pairing used here. Ryssel also prints
b2 = -(2 beta - 3 gamma^2 - 6)/A, confirming the coefficient as
implemented and identifying the Athena printing of b2 as defective.

**Joined half-Gaussian mode offset.** Gibbons eq 4.4a prints
R_M = R_p - 0.8 (sigma_2 - sigma_1). The subscript order is reversed
here, to R_p - 0.8 (sigma_1 - sigma_2), because the printed order
puts the mode on the wrong side of the mean. Eq 4.3a assigns
sigma_1 to the deep side, and Table 4.2 gives sigma_1 > sigma_2 for
positive skew, so a positively skewed profile must have its mode
shallower than its mean. The printed order deepens it instead.

The correction is exact rather than empirical: for a two-piece normal
the mean sits at mode + sqrt(2/pi)(sigma_1 - sigma_2), and 0.8 is
Gibbons' own rounding of sqrt(2/pi) = 0.7979. The same page's eq 4.4b
is symmetric in the difference and so carries no sign information;
expanding it reproduces the standard two-piece variance exactly,
which confirms the rest of the construction is transcribed right.
Test 4e checks the choice by round trip.

## Stated values and stand-ins

| Value | Where | Why |
| --- | --- | --- |
| Boron 10 keV, 5e13 cm-2 implant | ted_anneal.py figure 8.35 test; `examples/example_b_10keV_ted*.yaml` (I7) | The book does not print the plotted experiment's conditions; the tested claims are the text's two statements about the figure |
| D = 2.5e-13 cm2/s and t = 900 s | extrinsic.py figure 7.19 test | The anneal time is not printed; the tested claims are shape statements independent of the choice |

## Figure readings

Performed by the book and inherited as printed givens: the
diffusivities 1.5e-13 and 4.2e-15 from figure 7.14, with the Table 7.2
gaps measured at 5.3 and 10.2 percent.

One inherited reading is now closed. Cs = 4e17 came off Irvin's curve,
ICF figure 7.15, and entered as a printed given because no mobility
source was available. Caughey and Thomas fitted those same curves, so
eq 1 evaluates what the figure shows: eq 7.4 over that profile returns
867 ohm/sq against the printed 900. The reading is still inherited as
the input, but the sheet resistance it implies is now computed and
agrees, which is the check that was previously impossible. Performed in this project on the book's own figures: the
figure 7.18 initial phosphorus box, 2e20 cm^-3 to 0.1 um, and the
figure 8.38, 8.40 and 8.35 target readings quoted in the ted.py and
ted_anneal.py tests. E_b = 1.77 eV is the book's own fit to the figure
8.37 decay data and is carried as printed.

## Where the doping limits apply

Two open items are ceilings on concentration rather than missing
physics, and both sit above the doses this project models. Saying where
they start to matter keeps them from being treated as either harmless
or fatal.

Boron at 30 keV, peak concentration against the one printed solid
solubility, 2.5e20 cm^-3:

| Dose cm^-2 | Peak cm^-3 | Fraction of solubility |
| --- | --- | --- |
| 5e13 | 4.1e18 | 0.02 |
| 1e15 | 8.3e19 | 0.33 |
| 5e15 | 4.1e20 | 1.65 |
| 1e16 | 8.3e20 | 3.30 |

The crossing is near 3e15 cm^-2. Every run in this project sits one to
two decades below it, so an activation clip would change nothing today.
The Caughey and Thomas mobility bound, 1e20 cm^-3, arrives at
essentially the same place. Both limits therefore mark one boundary
rather than two: this project is valid below degenerate doping, and
source and drain implants at 1e15 to 1e16 are the first thing outside
it.

## Open items

No code consumes any value in this section. Each row names what would
unblock it.

| Item | Why it is open | What would settle it | Register |
| --- | --- | --- | --- |
| Kurtosis beyond two measured points | Two TRIM runs measure it, boron 40 keV and arsenic 2 keV, and eq 11 reads high against both by 5.7 to 7.7 percent. Two points fix a bias but not its shape against skewness | Further TRIM runs at spread skewness; the procedure and convergence check are in range_tables.py. Ion count is the thing to raise, since it sets the error bar directly at sqrt(24/N) on kurtosis | - |
| Fourth moments below 10 keV | One low-energy run returned them, arsenic at 2 keV. The other twelve are two-moment points | Re-running any of them with the shape moments read off the distribution panel. Nothing blocks it; the moments are sound at these layer thicknesses, per test 21 | - |
| Backscattering loss at low energy | Measured by the thirteen low-energy runs, up to 8.3 percent of incident dose for boron at 500 eV, and modelled nowhere. Every solver here uses a no-flux surface, so dose in equals dose kept | Nothing blocks it. A dose multiplier taken from the measured fractions would cover the implanted band, but it belongs in a scope decision rather than a sourcing question, since the effect is real and small and the runs already quantify it | - |
| Deep boron, abs(gamma) above 1.20 | Seven Gibbons entries, boron from 120 to 1000 keV, exceed the measured Edgeworth limit. The joined half-Gaussian stops at 1.0 and the Edgeworth at 1.20, so nothing sourced here builds them, and both refuse rather than return a two-peaked profile | A construction that holds at large skewness. Gibbons names Winterbon's, noting it is never negative but may still be multimodal, so it is not obviously an improvement. Otherwise a dual-Pearson fit (Tasch) or a Monte Carlo profile | - |
| Oxide growth rate and the supersaturation it produces | segregation.py's moving interface takes a growth rate and ted_anneal.py takes a supersaturation, both from the caller. Neither models oxidation | By design rather than by omission. The Deal-Grove project owns growth; the interface between the two projects is a number, not an import, and each runs standalone | C-22 |
| A fitted value for h | Eq 7.49 is implemented, but the text leaves h to process simulators | Any sourced h for Si/SiO2. Until then segregation.py takes it as a parameter and the self-tests bracket both limiting regimes | - |
| Regrowth depth for an amorphizing implant | Eq 8.34 now says when an implant amorphizes, and tau_enhanced_s accepts a depth override, but no source here prints the depth to pass it. The note under eq 8.47 asks for the solid phase epitaxy depth without giving one | A source printing amorphous layer thickness against dose and energy. Figure 8.27 shows the layer forming with increasing dose but is a set of micrographs, not a table | - |
| Nuclear energy loss against energy, all species | Only four values are transcribed: arsenic, phosphorus and boron at 100 keV plus the figure 8.19 reading | Column 9 of each Gibbons data sheet carries the full curve. Transcription rather than new physics, and it would give amorphization dose against energy for every species | - |
| Pearson types II and V have no density function here | Closed in milestone I4: both are built from Ashworth eqs 13 and 16 (read on ashworth1990 PDF p.4) and round-trip their moments; see the profiles.py ledger | Nothing open | - |
| Lateral straggle, needed for two-dimensional masking | Closed in milestone I5: `lateral.py` carries the Gibbons lateral column as the radial dR_perp (default source, D-5), Furukawa Table I(a) as sigma_x, Hobler as a second-hand cross-check; see the lateral.py ledger. Only the 16 registry Gibbons rows are transcribed | Nothing open for I5; more Gibbons energies would be transcription | C-13, C-41 |
| Nuclear stopping fraction for Kinchin-Pease | damage.py takes E_n from the caller, and the worked example assumes the full ion energy goes to nuclear collisions | Now unblocked: columns 9 and 10 of every Gibbons data sheet give specific energy loss to nuclear and electronic stopping in keV per micron | - |
| Ion masses for eq 8.33 | Closed. Chapters 7 and 8 print none, so `ION_MASS_AMU` in damage.py takes them from the Gibbons data sheet headers (B 11.000, P 30.974, As 75.000, Sb 121.000). Eq 8.33 is now implemented and holds its printed exponent across every implant carried (damage.py test 10) |  | - |
| Third moment in silicon dioxide | `GIBBONS_SIO2` carries range and straggle for all four species from the data sheets, which is what a screen-oxide calculation needs. The sheets print a third moment too, but not legibly enough at the resolution available to take three decimals | A cleaner scan of the four oxide sheets. Nothing depends on it: `sio2_range_statistics` is two-moment by design, and section 4.4 rules out deriving the oxide tables from the silicon ones, since the density scaling holds only between substrates of equal average atomic number | - |
| Mobility above 1e20 cm^-3 | Caughey and Thomas state their fit to 10 percent up to 1e20; caughey_thomas_mobility clamps there rather than extrapolating, and since I8 `mobility()` warns there for both models (Masetti unclamped, no bound read). Source and drain doping reaches past it | A mobility source stated valid at degenerate doping. The clamp is mild, since eq 1 is already near mu_min by 1e20 | C-07, C-11, C-31 |
| General solid solubility | Only boron at 950 C is printed, and the text states it as a bare value with no figure behind it. Trumbore does not settle it. His figure 2 does plot solubility against temperature for boron, phosphorus and arsenic, but the boron curve stops near 1150 C and the arsenic near 1075, neither reaching the 900 to 1050 C band used here, and the phosphorus curve is labelled a lower limit. His numeric tables cover aluminium, gallium and antimony only, and his figure 5 gives distribution coefficients at the melting point, which is a different quantity. | A source printing solubility against temperature for boron, phosphorus and arsenic as numbers in the anneal range. Until then no activation clip is implemented, since clipping at an unsourced ceiling would be worse than not clipping; the structure file says `activation = "assumed_full"` (I9, D-24). The repo's one value, boron 2.5e20 cm^-3 at 950 C (section 7.5, "approximate"), sits above the top of Vick and Whittle's boron curve, 1.6e19 at 700 C to 2.4e20 at 1151 C (vickwhittle1969, curve only; second-hand via Vol I ch03 sec:imp:predep and appB, page not opened here). Not binding at present, see below | C-11, C-31 |
| Cross-species field coupling | No printed equation | Blocks the boron side of figure 7.18; extrinsic.py treats the self-field of one species | - |
| Vacancy population during a transient, from first principles | The frozen assumption rests on comparing tau with a recombination lifetime taken from a second source, not on a printed equation for C_V(t) during TED | Antoniadis and Moskowitz eq 14 gives the time-dependent vacancy equation for oxidation and could be carried across, at the cost of importing that paper's rate constants into a chapter 8 model. The measured spread between the two limits, under 8 percent, does not currently justify it | - |
| A sourced form for the TED and concentration coupling | ted_anneal.py can now run both together, but no printed equation says they multiply, so that path is a stated assumption and is off by default | A source treating high-concentration diffusion during the transient. This is the first item on the calibrated-continuum side of the project boundary, so it may not have a printed answer at all | C-12 |
| Diffusivity sets beyond ICF | Closed in milestone I3: `fair1981`, `fahey1989_suprem` and the `haddara2000` boron overlay are named sets beside `icf`; see the diffusivity.py ledger. The Haddara phosphorus fit stays off (T-I3-3) | Nothing open for the sets; T-I3-3 waits on the maintainer | C-45 |
| TED energies: ICF 1.19 eV against Stolk's 1.38 eV and 3.8 eV | Settled as naming (I7): `icf` (1.19 eV) is the default set; `stolk1997_E311` (1.38 eV) is a named sensitivity set refused on evaluation until its prefactor has a source; 3.8 eV is Stolk's {311} dissolution energy, a different quantity, never combined with 1.38 eV; see the ted.py ledger | Gamma = exp(S_f/k) for Stolk eq 16 | C-29 |
