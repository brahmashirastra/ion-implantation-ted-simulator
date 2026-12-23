# Limitations

- Boron skewness from the Gibbons table is 27-35 % too small at 50, 150 and 200 keV (Hofker 1975).
- The +1 transient model has no boron-interstitial clustering: at 900 C and 1e15 cm^-2 it is about 12 times high.
- The oxidation handoff is not validated. The oxidation repo's record is refused (it is made under AM82's f_I set, not `icf`; D-40), and a bare number is accepted with no stated convention; the quoted supersaturation of 9.27, applied to boron with the `icf` f_I = 1, gives a 9.3-fold diffusivity enhancement, against a measured boron enhancement of 3.14 (AM82, 1000 C, 60 min). Since the 2026-12-12 duration fix (D-45) this reaches the junction: boron 1e14 cm^-2, 30 keV, dry 1000 C 60 min gives x_j 1295 nm with S 9.27, against 849 nm with the measured 3.14 and 821-834 nm with AM82's own f_I 0.30 (enhancement 2.86-2.99). Which convention the handoff uses is open (C-49).
- Measured comparisons cover boron only, with bands chosen after the results were seen.
- The provenance check passes through a list of known failures; most numbers are not yet traced or verified.
