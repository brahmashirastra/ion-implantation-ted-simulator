# Result analyses

One entry per result that needs explaining: a gap beyond a stated band, a disagreement between this package and
another code or a measurement, or a number quoted in the README. Append only; a later entry supersedes. Causes are
marked `tested`, `plausible` or `not checked`; a cause without a test is never stated as fact.

## A-1  2026-12-20  range_tables  boron moments against Hofker 1975 SIMS: ICF straggle high, every skewness too small
Finding: ratio to Hofker over 30-200 keV: Rp Gibbons 0.977-1.032, SUPREM-IV 0.980-1.049, ICF Table 8.1 0.957-1.168;
dRp Gibbons 0.903-0.935, SUPREM-IV 0.876-0.916, ICF 1.079-1.182; skewness Gibbons 0.65-0.90, SUPREM-IV 0.49-0.72 of
Hofker's. `python scripts/make_figures.py` (report block fig17_moments_vs_energy).
Compared with: Hofker 1975 Table 4.II (SIMS in amorphous Si, converted to crystalline density by his 1.04; two readers,
same model); SUPREM-IV.GS 1993 default table (moments measured from its profile at 1e14 cm^-2); the shipped tables.
Why: ICF Table 8.1's boron straggle is 25-32 % wider than SUPREM-IV's at 30-70 keV (tested: validation/suprem4gs) and
8-18 % wider than Hofker; whether Table 8.1 is an LSS-style table without electronic-stopping corrections is not
checked. Skewness: measured profiles in amorphous Si carry a backscatter-driven tail (plausible; not checked).
Verdict: expected difference between models (tables); skewness: model limit.
Significance: dRp sets junction depth of shallow implants; no stated uncertainty in Table 8.1, so unquantified.
Action: documented (Figure 17, LIMITATIONS: boron skewness too small; strict xfails in test_validation_hofker.py).
Status: open (C-59 family: which boron table to default to stays the maintainer's choice).

## A-2  2026-12-20  comparison  NIST SRM 2137: all three tables inside the pre-set bands
Finding: Rp / NIST, dRp / NIST: ICF 1.001, 1.183; Gibbons (Pearson IV) 0.953, 0.941; SUPREM-IV 0.966, 0.966; moments over
20-320 nm. `python validation/nist_srm2137/nist_compare.py`.
Compared with: NIST SRM 2137 certificate (2010) Table 1, 10B, noncertified SIMS values, read once from the page image.
Why: the standard is 10B, the tables 11B or natural boron, and the implanter energy was not calibrated (certificate
p.3); both shift Rp (not checked in size).
Verdict: agrees within the bands fixed before the comparison.
Significance: the only measured profile with a certified dose in this repository.
Action: documented (Figure 18). A second reading of the table is still to do.
Status: open (second reading).

## A-3  2026-12-20  ted_anneal  same junction as SUPREM-IV, different TED share
Finding: inert 1000 C, 30 min, boron 30 keV 1e14 into 1e15 P: x_j 0.457 um (TED icf) vs 0.456 um (SUPREM-IV two.dim +
damage); no-TED baselines 0.426 um (intrinsic D) vs 0.455 um (SUPREM-IV fermi). TED adds +31 nm here, +1 nm in
SUPREM-IV. Report block fig19_anneal_vs_suprem.
Compared with: SUPREM-IV.GS 1993 point-defect methods with its default damage model (code-against-code).
Why: SUPREM-IV's `fermi` diffusivity is concentration dependent while the no-TED baseline here is intrinsic D (tested:
different methods, different baselines); SUPREM-IV's +1 damage and cluster defaults differ from ICF eqs 8.43/8.47 (not
checked).
Verdict: expected difference between models.
Significance: the 30 % band holds; the split between TED and concentration-dependent diffusion is not resolved by this
comparison.
Action: documented.
Status: closed.

## A-4  2026-12-20  ted_anneal  OED push 1.6x SUPREM-IV's
Finding: dry 1000 C, 60 min: x_j 1.279 um (OED, S = 9.27, f_I = 1) vs 1.040 um (SUPREM-IV two.dim); push over each
code's own no-OED run +0.747 um vs +0.467 um. Report block fig19_anneal_vs_suprem.
Compared with: SUPREM-IV.GS 1993 `two.dim` with `dryo2` (code-against-code). SUPREM-IV's surface moves with the oxide;
this package's does not (about 0.01 um).
Why: the supersaturation comes from AM82 under its f_I set (0.30 for boron) and is applied here with f_I = 1 (C-49 open;
plausible as the main cause, since the push scales with f_I x S); SUPREM-IV's injection model differs (not checked).
Verdict: unknown (pending C-49).
Significance: OED x_j is 23 % deeper than SUPREM-IV's, inside the 30 % band fixed before the run.
Action: documented; C-49 is the maintainer's decision.
Status: open.
