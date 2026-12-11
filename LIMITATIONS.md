# Limitations

- Boron skewness from the Gibbons table is 27-35 % too small at 50, 150 and 200 keV (Hofker 1975).
- The +1 transient model has no boron-interstitial clustering: at 900 C and 1e15 cm^-2 it is about 12 times high.
- The oxidation handoff is not validated. The oxidation record is refused (it uses AM82's f_I set, not `icf`), and a bare number is accepted with no stated convention; the quoted supersaturation of 9.27, applied to boron with the `icf` f_I = 1, gives a 9.3-fold diffusivity enhancement, against a measured boron enhancement of 3.14 (AM82, 1000 C, 60 min).
- Measured comparisons cover boron only, with bands chosen after the results were seen.
- The provenance check passes through a list of known failures; most numbers are not yet traced or verified.
