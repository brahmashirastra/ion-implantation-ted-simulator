# Limitations

- Boron skewness from the Gibbons table is 27-35 % too small at 50, 150 and 200 keV (Hofker 1975).
- The +1 transient model has no boron-interstitial clustering: at 900 C and 1e15 cm^-2 it is about 12 times high.
- The oxidation handoff is not validated. The supersaturation comes in as a number with no stated convention; the quoted supersaturation of 9.27, applied to boron with the `icf` f_I = 1, gives a 9.3-fold diffusivity enhancement, against a measured boron enhancement of 3.14 (AM82, 1000 C, 60 min). Since the Dec 12 duration fix (D-45) this reaches the junction: boron 1e14 cm^-2, 30 keV, dry 1000 C 60 min gives x_j 1295 nm with S 9.27, against 849 nm with the measured 3.14 and 821-834 nm with AM82's own f_I 0.30 (enhancement 2.86-2.99). Which convention the handoff uses is open (C-49).

  An opt-in cluster model (`clusters=` in `anneal_with_ted`, D-44) brings it to about 2 times but has one fitted number and fails below 800 C, for anneals of hours, and on how the boron peak changes with temperature.
- The oxidation handoff is not validated. The supersaturation comes in as a number with no stated convention; the quoted supersaturation of 9.27, applied to boron with the `icf` f_I = 1, gives a 9.3-fold diffusivity enhancement, against a measured boron enhancement of 3.14 (AM82, 1000 C, 60 min).
- Measured comparisons cover boron only, with bands chosen after the results were seen.
- The provenance check passes through a list of known failures; most numbers are not yet traced or verified.
- The anneal is isothermal unless `ramp` is given (D-49). No ramp rate is a default because the heat-up of the measured anneals is not known; with a minutes-scale heat-up the Hofker 1e14 1000 C shortfall closes, but the size of the gain depends on the assumed rate and the diffusivity set. The ramp works with the box model only.
