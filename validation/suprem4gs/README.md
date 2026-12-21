# SUPREM-IV.GS 1993 defaults: implant comparison (v0.0.1)

A code-against-code check (model-form spread), not validation against measurements. SUPREM-IV.GS (cogenda/Suprem4
`eb25a07`, Stanford 1993, public source) was compiled unchanged (only Makefile paths fixed) and run in 1-D with its default `sup4gs.imp` moment table (Pearson, bare Si, 1e14
cm^-2); its Rp and dRp were measured from its printed profile with `moments.measure_moments`. Numbers are quoted as
"SUPREM-IV.GS 1993 default" and are not used as parameters here. Bands fixed before the runs (pre-registration in the
private planning repo, research/1218/suprem4/PREREG.md); every row is in `implant_comparison.csv`.

| Case | Our table | Rp ours / SUPREM-IV | dRp ours / SUPREM-IV |
|---|---|---|---|
| B 30 keV | Gibbons 1975 | 0.964 | 1.016 |
| B 30 keV | ICF Table 8.1 | 1.114 (outside 10 %) | 1.323 (outside 20 %) |
| B 70 keV | Gibbons 1975 | 0.990 | 1.017 |
| B 70 keV | ICF Table 8.1 | 1.009 | 1.245 (outside 20 %) |
| P 100 keV | Gibbons / ICF | 0.922 / 0.946 | 0.909 / 0.919 |
| As 100 keV | Gibbons / ICF | 0.895 (outside 10 %) / 1.065 | 0.908 / 1.145 |

Reading: SUPREM-IV's boron moments sit on Gibbons; ICF Table 8.1's boron straggle is 25-32 % wider. That is a real
spread between two printed tables, shown here rather than settled (proposed C-new-f in the planning repo).

**Inert anneal** (B 30 keV 1e14 into 1e15 phosphorus, 1000 C 30 min): SUPREM-IV `method fermi` puts the junction at
0.455 um; this package's intrinsic boron D (no TED) on SUPREM-IV's own as-implanted profile gives 0.426 um (0.935).

## Rerun (v0.0.1)

`validation/suprem4gs/run_suprem4.py` reruns every SUPREM-IV.GS case behind the comparison figures and writes them to
`src/implant_diffusion/data/reference/`; it stops if an earlier SUPREM-IV value is not reproduced
(`tests/test_reference_data.py` checks the stored files the same way).

Build (Linux, 32-bit: a 64-bit build compiles but crashes): clone `https://github.com/cogenda/Suprem4`, check out
`eb25a07`, install `gcc-multilib gfortran-multilib`, set in the top `Makefile` `CC = gcc -m32 -fcommon -std=gnu89 -w`
and `FC = gfortran -m32 -std=legacy`, remove the `/usr/include/*.h` dependencies from `src/*/Makefile`, create
`src/arlib/` and `bin/`, then `SUPREM4_HOME=$PWD make depend install`. No source file is changed.

    SUPREM4_HOME=/path/to/Suprem4 python validation/suprem4gs/run_suprem4.py
