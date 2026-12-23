# NIST SRM 2137: boron implant against a certified standard (2026-12-18, now part of v0.0.1)

SRM 2137 is a 10B implant at a nominal 50 keV into silicon made amorphous first by 28Si implants, so channelling should not
affect it. Its retained dose is certified (1.018e15 +- 0.035e15 cm^-2, 95 %); the SIMS depth profile (Table 1, page 3 of
the 2010 certificate) is published as noncertified values. `nist_srm2137_table1.csv` was read once from the page image of
the certificate (a second reading is still to do); the table integrates to 1.013e15 cm^-2 over 20-320 nm and peaks at
8.36e19 at 0.190 um, against the certificate text's 8.37e19 at 0.188 um.

Bands fixed before the comparison (pre-registration in the planning repo, research/1218/v002/PREREG.md): Rp within 10 %,
dRp within 20 %. All moments are taken over 0.020-0.320 um, the table's span, for every profile.

| profile | Rp (um) | dRp (um) | Rp / NIST | dRp / NIST |
|---|---|---|---|---|
| NIST SRM 2137 SIMS | 0.1707 | 0.0500 | 1 | 1 |
| ICF Table 8.1 (Gaussian) | 0.1709 | 0.0592 | 1.001 | 1.183 |
| Gibbons 1975 (Pearson IV) | 0.1627 | 0.0471 | 0.953 | 0.941 |
| SUPREM-IV.GS 1993 default | 0.1648 | 0.0484 | 0.966 | 0.966 |

All three are inside the bands. Two cautions the certificate itself gives or implies: the implanter energy was not
calibrated (page 3), and the standard is 10B while the range tables are for natural or 11B boron, so the lighter isotope
should sit somewhat deeper at the same energy. Neither is corrected for here. Reproduce: `python nist_compare.py`
(set SUPREM4_HOME for the SUPREM-IV row).
