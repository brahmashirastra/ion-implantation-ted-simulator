"""
damage.py

Implant damage. Integrated Circuit Fabrication (ICF) section 8.8:
how many atoms an ion knocks loose, and how much of that damage
survives annealing.

  Section 8.8   Displacement energy. Making a stable Frenkel pair in
                silicon costs E_d of about 15 eV.
  Eq 8.32       Kinchin-Pease, n = E_n / (2 E_d), where E_n is the
                energy lost to nuclear collisions. The example
                evaluates 30,000 / (2 x 15) = 1000 displaced atoms for
                a 30 keV arsenic ion, whose energy goes mostly to
                nuclear collisions per figure 8.19.
  Eq 8.33       Stopping time, t = Rp / sqrt(2E/m), printed as an
                order of magnitude, about 1e-13 s. Sets the scale the
                rest of the section is measured against: damage is
                created in 1e-13 s, recombines over 1e-11 s, and
                anneals over seconds.
  Eq 8.34       Amorphization threshold, E_cr = Phi N S_n(E), with the
                critical energy density 5e23 eV/cm3.
  Figure 8.24   Cascade arithmetic for the same arsenic ion. A 23 nm
                range from Table 8.1 crosses about 90 atomic planes at
                0.25 nm spacing, so the ion sheds about 333 eV per
                collision. That is far above E_d, which is why the
                secondaries multiply instead of stopping.
  Figure 8.25   A 5 keV silicon ion first displaces roughly 800 atoms,
                several times the eq 8.32 estimate, before fast local
                recombination cuts the count back.
  Section 8.8   The +1 model. Interstitials and vacancies are made in
                equal numbers and mostly recombine. The implanted ion
                then takes a lattice site and ejects one silicon
                interstitial. So roughly one excess interstitial per
                implanted ion survives, in a profile shaped like the
                implant.

The +1 model is the hand-off to section 8.9. ted.py eq 8.46 uses the
implanted dose directly as the interstitial reservoir feeding {311}
clusters, which is exactly the assumption of one stored interstitial
per ion.

Units: energy eV, dose cm^-2, concentration cm^-3.
"""

from __future__ import annotations

import numpy as np

from .refusals import check_nonnegative, check_positive

E_D_EV = 15.0             # Displacement energy in silicon, section 8.8
PLANE_SPACING_NM = 0.25   # Inter-plane spacing, section 8.8

# Physical constants, CODATA, for eq 8.33 only.
Q_C = 1.602176634e-19          # Elementary charge, coulomb
U_KG = 1.66053906892e-27       # Atomic mass unit, kilogram

# Ion masses in atomic mass units. Chapters 7 and 8 print none, so
# these are the values in the headers of the Gibbons silicon data
# sheets (PDF p.6 B, p.24 P, p.4 As, p.2 Sb).
ION_MASS_AMU = {
    "boron": 11.000,
    "phosphorus": 30.974,
    "arsenic": 75.000,
    "antimony": 121.000,
}

# Critical deposited energy density for amorphization, eq 8.34,
# attributed to reference [8.26]. The simplest model of the transition
# to amorphous silicon: it happens once this much energy has been put
# into the lattice per unit volume.
E_CR_EV_CM3 = 5.0e23

# Nuclear stopping for arsenic at 100 keV. Two printings that do not
# agree, carried together the way the two range tables are.
#
#   1200 keV/um is the book's own reading of figure 8.19, used in the
#   eq 8.34 worked example and therefore the value that reproduces its
#   printed answer.
#
#   1431 keV/um is the Gibbons arsenic data sheet, column 9, which
#   tabulates the same quantity rather than plotting it.
#
# They differ by 19 percent, which passes straight into the
# amorphization dose. Neither is corrected against the other.
NSN_AS_100KEV_FIG_8_19 = 1200.0      # keV/um, ICF figure 8.19 reading
NSN_AS_100KEV_GIBBONS = 1431.0       # keV/um, Gibbons data sheet

# Phosphorus at 100 keV, Gibbons data sheet column 9. Carried because
# it is the implant the section 8.9 TED example uses, so it decides
# whether that example is inside the eq 8.46 assumption.
NSN_P_100KEV_GIBBONS = 372.2         # keV/um

# Boron at 100 keV, Gibbons boron data sheet (PDF p.6), nuclear energy
# loss column.
NSN_B_100KEV_GIBBONS = 31.45         # keV/um

# Eq 8.34 counts deposited energy only, with no dynamic annealing during the
# implant, so it is a low-temperature limit. For boron that matters:
# Hofker 1975 p.11 (PDF p.19, read 2026-12-12) finds a continuous amorphous
# layer at 77 K at 1e15 cm^-2, but at room temperature "a dose of > 1e17
# ions cm^-2 is required", because defects recombine and diffuse out of
# light-ion cascades (and the damage is dose-rate dependent). Eq 8.34 with
# the Gibbons stopping gives 1.6e15, the 77 K behaviour. The room-temperature
# check for boron therefore uses Hofker's bound, a lower limit ("> 1e17").
# No printed room-temperature value is carried for P, As or Sb; their eq 8.34
# values may also be low at room temperature (referee audit 2026-12-12, finding 5).
BORON_AMORPHIZATION_RT_CM2 = 1.0e17  # Hofker 1975 p.11, room temperature, lower bound


def kinchin_pease(e_nuclear_ev):
    """
    Eq 8.32, n = E_n / (2 E_d). Number of lattice atoms displaced by
    energy E_n lost to nuclear collisions.

    The factor of 2 is why: a moving atom below 2 E_d can displace one
    atom but then stops in its place, so it stops multiplying.
    """
    return check_nonnegative("e_nuclear_ev", e_nuclear_ev) / (2.0 * E_D_EV)


def stopping_time_s(species: str, energy_kev: float, rp_nm: float):
    """
    Eq 8.33, t = Rp / sqrt(2 E / m). Time for an ion to come to rest,
    taken as its range divided by its initial velocity.

    A deliberate order-of-magnitude estimate. It uses the full initial
    speed for the whole flight, though the ion is decelerating the
    entire way, so the true stopping time is longer. The book prints
    only the exponent, about 1e-13 s, and that is all it is good for.

    Chapters 7 and 8 print no ion masses, so those come from the
    Gibbons data sheet headers through ION_MASS_AMU.

    What the number is for: it separates the timescales in section 8.8.
    Damage appears in 1e-13 s, recombines over 1e-11 s, and anneals
    over seconds. Thirteen orders of magnitude between creation and
    removal is why damage can be treated as instantaneous and fully
    formed before any anneal model starts, which every module here
    assumes.
    """
    sp = species.lower()
    if sp not in ION_MASS_AMU:
        raise KeyError(f"No mass carried for {species!r}. "
                       f"Available: {sorted(ION_MASS_AMU)}.")
    if energy_kev <= 0.0 or rp_nm <= 0.0:
        raise ValueError("Energy and range must be positive.")
    velocity_m_s = np.sqrt(2.0 * float(energy_kev) * 1e3 * Q_C
                           / (ION_MASS_AMU[sp] * U_KG))
    return float(rp_nm) * 1e-9 / velocity_m_s


def cascade_energy_per_plane_ev(e_nuclear_ev, rp_nm):
    """
    The figure 8.24 cascade picture. An ion of range rp crosses
    rp / 0.25 nm atomic planes and sheds its nuclear energy evenly
    across them on average.

    Returns (planes, eV per plane). Compare that against E_d: well
    above it means the cascade multiplies.
    """
    planes = float(rp_nm) / PLANE_SPACING_NM
    return planes, float(e_nuclear_ev) / planes


def amorphization_dose_cm2(nsn_kev_per_um, e_cr_ev_cm3=E_CR_EV_CM3):
    """
    Dose that amorphizes the substrate, eq 8.34.

        E_cr = Phi N S_n(E)

    solved for Phi, where N S_n(E) is the nuclear energy loss per unit
    length, the rate at which an ion deposits damage energy as it
    travels. Supplied in keV per um, which is how both figure 8.19 and
    the Gibbons data sheets print it.

    The threshold matters beyond damage bookkeeping. Above it a
    continuous amorphous layer forms, solid phase epitaxy repairs it
    on anneal, and only the region below regrows with {311} damage. So
    ted.py's tau should then take the regrowth depth rather than R_p,
    which is what its depth_cm argument is for.

    Eq 8.34 has no dynamic annealing, so it is a low-temperature limit:
    for boron it gives 1.6e15, which Hofker 1975 p.11 finds at 77 K,
    while room temperature needs more than 1e17 (see
    BORON_AMORPHIZATION_RT_CM2).

    Returns the dose in ions per cm^2.
    """
    check_positive("nsn_kev_per_um", nsn_kev_per_um)
    check_positive("e_cr_ev_cm3", e_cr_ev_cm3)
    nsn_ev_per_cm = float(nsn_kev_per_um) * 1e3 / 1e-4
    return float(e_cr_ev_cm3) / nsn_ev_per_cm


def is_amorphizing(dose_cm2, nsn_kev_per_um, e_cr_ev_cm3=E_CR_EV_CM3):
    """
    True if an implant reaches the eq 8.34 threshold, and so needs the
    solid phase epitaxy treatment rather than the plain +1 picture.
    """
    return float(dose_cm2) >= amorphization_dose_cm2(nsn_kev_per_um,
                                                     e_cr_ev_cm3)


def plus_one_interstitials(c_dopant_cm3):
    """
    The +1 model of section 8.8. Surviving excess interstitials equal the
    implanted profile, one per ion.

    The whole content is that factor of one. This function exists so
    the factor is written down somewhere with its source attached,
    rather than being an unexplained 1.0 inside ted.py.
    """
    return np.asarray(c_dopant_cm3, dtype=float) * 1.0


def plus_one_dose_cm2(dose_cm2):
    """Areal form of the +1 model. Stored interstitials equal the dose."""
    return float(dose_cm2) * 1.0


# Self-tests against the printed numbers of the section 8.8 example and
# the figure 8.25 observation.
def _selftest(check=lambda label: None):
    """Legacy numbered self-test; check(label) is called as each numbered check starts."""
    from .range_tables import range_statistics

    check("1")
    # Test 1: eq 8.32 as the example evaluates it. Printed 1000.
    n = kinchin_pease(30_000.0)
    print(f"(1) 30 keV fully nuclear: n = {n:.0f} displaced atoms "
          f"(book: 30,000 / (2 x 15) = 1000)")
    assert n == 1000.0

    check("2")
    # Test 2: cascade arithmetic, with the range coming from Table 8.1
    # rather than entered by hand. The example reads 23 nm, about 90
    # planes, about 333 eV each. range_tables gives 22.6 nm.
    rp_um, _ = range_statistics("arsenic", 30.0)
    rp_nm = rp_um * 1e3
    planes, e_plane = cascade_energy_per_plane_ev(30_000.0, rp_nm)
    print(f"(2) range {rp_nm:.1f} nm (book: 23), {planes:.0f} planes "
          f"(book: about 90), {e_plane:.0f} eV per plane "
          f"(book: about 333)")
    assert abs(rp_nm - 23.0) < 0.5
    assert abs(planes - 90.0) < 2.0
    assert abs(e_plane - 333.0) < 6.0
    assert e_plane > 2.0 * E_D_EV

    check("3")
    # Test 3: the figure 8.25 observation. A 5 keV silicon ion first
    # displaces roughly 800 atoms, which the text calls several times
    # the eq 8.32 estimate.
    n5 = kinchin_pease(5_000.0)
    ratio = 800.0 / n5
    print(f"(3) 5 keV: eq 8.32 gives {n5:.0f}; the Figure 8.25 initial "
          f"count of about 800 is {ratio:.1f} times larger "
          f"(text: several times)")
    assert 3.0 < ratio < 7.0

    check("4")
    # Test 4: the +1 model is an identity, but a sourced one. Stored
    # interstitial dose equals implanted dose, which is what ted.py eq
    # 8.46 consumes, and the profile mirrors the implant.
    prof = np.array([1e17, 5e18, 2e19])
    assert np.array_equal(plus_one_interstitials(prof), prof)
    assert plus_one_dose_cm2(5e13) == 5e13
    print("(4) +1 model: interstitial profile mirrors the implant, "
          "one per ion, the reservoir eq 8.46 consumes")

    check("5")
    # Test 5: the amorphization threshold, eq 8.34, against its printed
    # worked example. Arsenic at 100 keV with the book's own figure
    # 8.19 reading of 1200 keV/um gives a printed 4.2e13 cm^-2.
    phi_as = amorphization_dose_cm2(NSN_AS_100KEV_FIG_8_19)
    print(f"(5) eq 8.34 for As at 100 keV: E_cr / N S_n = "
          f"{E_CR_EV_CM3:.0e} / {NSN_AS_100KEV_FIG_8_19 * 1e7:.1e} = "
          f"{phi_as:.2e} cm^-2 (book: 4.2e13)")
    assert abs(phi_as - 4.2e13) / 4.2e13 < 0.015

    check("6")
    # Test 6: the same threshold from tabulated stopping instead of a
    # figure reading. The Gibbons arsenic sheet prints nuclear energy
    # loss in its ninth column, 1431 keV/um at 100 keV against the
    # 1200 the book reads off figure 8.19. The difference passes straight
    # into the dose, since eq 8.34 is a simple inverse.
    phi_gib = amorphization_dose_cm2(NSN_AS_100KEV_GIBBONS)
    gap_s = NSN_AS_100KEV_GIBBONS / NSN_AS_100KEV_FIG_8_19 - 1.0
    print(f"(6) same implant from the Gibbons tabulation: "
          f"{NSN_AS_100KEV_GIBBONS:.0f} against "
          f"{NSN_AS_100KEV_FIG_8_19:.0f} keV/um stopping, "
          f"{gap_s:+.0%}, giving {phi_gib:.2e} against {phi_as:.2e} "
          f"cm^-2, {phi_gib / phi_as - 1.0:+.0%}. A figure read and a "
          f"table disagreeing, carried rather than reconciled")
    assert 0.15 < gap_s < 0.25
    assert abs(phi_gib * NSN_AS_100KEV_GIBBONS
               - phi_as * NSN_AS_100KEV_FIG_8_19) < 1e6

    check("7")
    # Test 7: the light-ion statement under eq 8.34. Boron's nuclear
    # stopping is far smaller than arsenic's, so the dose needed runs
    # past 1e15, which is the text's own conclusion. The stopping is
    # the Gibbons boron sheet value.
    phi_b = amorphization_dose_cm2(NSN_B_100KEV_GIBBONS)
    print(f"(7) boron, Gibbons nuclear stopping {NSN_B_100KEV_GIBBONS} "
          f"keV/um: {phi_b:.2e} cm^-2 (text: greater than 1e15)")
    assert phi_b > 1e15

    check("8")
    # Test 8: the threshold sorts the implants this project runs. The
    # TED driver assumes a non-amorphizing dose, so anything above the
    # line needs the regrowth depth passed to tau instead of R_p.
    cases = [("arsenic 100 keV, 5e13", 5e13,
              NSN_AS_100KEV_FIG_8_19),
             ("arsenic 100 keV, 1e13", 1e13,
              NSN_AS_100KEV_FIG_8_19),
             ("boron 100 keV, 5e13", 5e13,
              NSN_B_100KEV_GIBBONS)]
    verdicts = [(name, is_amorphizing(d, s)) for name, d, s in cases]
    print("(8) against the threshold: " + ", ".join(
        f"{n} {'amorphizes' if v else 'does not'}"
        for n, v in verdicts))
    assert verdicts[0][1] and not verdicts[1][1] and not verdicts[2][1]

    check("9")
    # Test 9: the assumption ted.py has been carrying, now checked.
    # Eq 8.46 uses R_p as the diffusion distance, and the note under eq
    # 8.47 says that holds only below the amorphization threshold. The
    # section 8.9 example runs 100 keV phosphorus at 5e13, so eq 8.34
    # decides whether the project's own headline TED case is inside its
    # own assumption.
    phi_p = amorphization_dose_cm2(NSN_P_100KEV_GIBBONS)
    used = 5e13
    print(f"(9) the section 8.9 TED example, 100 keV P at "
          f"{used:.0e} cm^-2: threshold is {phi_p:.2e}, so the "
          f"implant sits at {used / phi_p:.0%} of it and eq 8.46 may "
          f"use R_p as printed")
    assert not is_amorphizing(used, NSN_P_100KEV_GIBBONS)
    assert used / phi_p < 0.5
    # Arsenic at the same energy and dose is the other side of the
    # line, which is why the caveat exists.
    assert is_amorphizing(used, NSN_AS_100KEV_GIBBONS)
    print(f"    arsenic at the same energy and dose does cross it, "
          f"threshold {amorphization_dose_cm2(NSN_AS_100KEV_GIBBONS):.2e}"
          f", so that case would need the regrowth depth instead")

    check("10")
    # Eq 8.33. The book prints one exponent, so the test asks the only
    # question that exponent can answer: does every implant this
    # project handles stop on the order of 1e-13 s? Across three
    # species and two decades of energy the answer holds, which is
    # what makes the estimate usable as a timescale separator rather
    # than as a number.
    from .range_tables import range_statistics as _rs
    times = {}
    for sp in ("boron", "phosphorus", "arsenic"):
        for e_kev in (10.0, 100.0, 200.0):
            rp_um, _ = _rs(sp, e_kev)
            times[(sp, e_kev)] = stopping_time_s(sp, e_kev, rp_um * 1e3)
    assert all(3e-14 < t < 3e-13 for t in times.values()), times
    lo_k, hi_k = min(times, key=times.get), max(times, key=times.get)
    # The separation of timescales that lets damage be treated as
    # instantaneous: creation at 1e-13 s against recombination at the
    # 1e-11 s quoted in section 8.8, and anneals of seconds.
    assert times[hi_k] < 1e-11 / 10.0
    print(f"(10) Eq 8.33 stopping time: every implant carried lands "
          f"between {times[lo_k]:.2e} and {times[hi_k]:.2e} s, so the "
          f"printed 1e-13 holds across all of them. Fastest is "
          f"{lo_k[0]} at {lo_k[1]:.0f} keV, slowest {hi_k[0]} at "
          f"{hi_k[1]:.0f} keV. Damage forms about "
          f"{1e-11 / times[hi_k]:.0f} times faster than the 1e-11 s "
          f"recombination quoted in section 8.8 and far faster than any "
          f"anneal, "
          f"which is why every module here treats the implant profile "
          f"as complete before diffusion starts")

    print("self-test OK: eq 8.32 reproduces the printed example, the "
          "cascade arithmetic lands the book's numbers through Table "
          "8.1, eq 8.33 holds its printed exponent across every "
          "implant carried, the +1 model carries its source, eq 8.34 "
          "returns the printed amorphization dose, and the section 8.9 "
          "TED example sits inside the assumption eq 8.46 makes")


if __name__ == "__main__":
    _selftest()
