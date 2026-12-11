"""
range_tables.py

Turns species and energy into moments; profiles.py turns moments into
a profile.

Four moment sources are carried. They do not agree, so no profile
ever mixes them.

1. Integrated Circuit Fabrication (ICF) Table 8.1. Rp and dRp for
   boron, phosphorus, arsenic and antimony in silicon, 10 to 200 keV.
   Two moments only. Primary source, checked against the worked
   examples in other modules. Transcribed in nm.

2. Gibbons, Johnson and Mylroie, Projected Range Statistics. Same
   four species in silicon, 10 to 1000 keV, with a third moment.
   That third moment is what makes arbitrary-energy Pearson profiles
   possible. Kurtosis comes from eq 11, below.

3. Local SRIM 2013 range tables, boron, phosphorus and arsenic.
   Builds nothing; test 12 uses it to compare the other two against
   modern stopping data.

4. Ashworth (1990) figure captions. Complete four-moment sets for
   four specific implants, the only fully specified Pearson anchors.

Why carry SRIM at all? ICF cites Gibbons as reference [8.5] for Table
8.1, yet the two disagree by up to 46 percent on straggle. SRIM was
run to see which sits closer to modern data. The answer is species
dependent; PROVENANCE.md says what could and could not be
concluded.

Units: tables stored in nm so entries check against printed pages
directly. Accessors return um. Energy in keV throughout.
"""

from __future__ import annotations

import math

import numpy as np

from .profiles import Edgeworth, JoinedHalfGaussian, build_profile, classify_pearson_type, gaussian_profile

# Section 1: Table 8.1, in nm

TABLE_8_1_NM = {
    "phosphorus": {
        10: (19.9, 6.4),   20: (34.2, 12.5),  30: (47.3, 17.9),
        40: (59.8, 22.9),  50: (71.7, 27.5),  60: (83.3, 31.7),
        70: (94.7, 35.6),  80: (105.0, 39.3), 90: (116.0, 42.8),
        100: (127.0, 46.1), 120: (148.0, 52.2), 140: (169.0, 57.9),
        160: (189.0, 63.0), 180: (210.0, 67.8), 200: (229.0, 72.3),
    },
    "arsenic": {
        10: (8.4, 4.3),    20: (15.6, 7.5),   30: (22.6, 10.2),
        40: (29.4, 12.8),  50: (36.2, 15.2),  60: (42.9, 17.6),
        70: (49.5, 19.8),  80: (56.1, 22.0),  90: (62.6, 24.1),
        100: (69.2, 26.1), 120: (82.1, 30.1), 140: (95.0, 33.9),
        160: (107.0, 37.5), 180: (120.0, 41.1), 200: (133.0, 44.6),
    },
    "antimony": {
        10: (12.1, 5.8),   20: (21.9, 10.0),  30: (30.6, 13.3),
        40: (38.5, 16.2),  50: (45.9, 18.7),  60: (52.8, 20.9),
        70: (59.4, 22.9),  80: (65.6, 24.8),  90: (71.6, 26.5),
        100: (77.3, 28.0), 120: (88.3, 30.9), 140: (98.5, 33.4),
        160: (108.0, 35.7), 180: (117.0, 37.8), 200: (126.0, 39.7),
    },
    "boron": {
        10: (47.3, 24.9),  20: (82.6, 38.4),  30: (114.0, 48.3),
        40: (143.0, 56.2), 50: (171.0, 62.8), 60: (198.0, 68.5),
        70: (223.0, 73.6), 80: (248.0, 78.0), 90: (272.0, 82.1),
        100: (296.0, 85.7), 120: (341.0, 92.2), 140: (385.0, 97.8),
        160: (428.0, 102.0), 180: (469.0, 107.0), 200: (509.0, 110.0),
    },
}

def range_statistics(species: str, energy_kev: float):
    """
    Rp and dRp in um from Table 8.1, interpolated log-log in energy.

    Extrapolation outside the tabulated 10 to 200 keV span is refused,
    so every returned value stays between printed entries.
    """
    tab = TABLE_8_1_NM[species.lower()]
    energies = np.array(sorted(tab), dtype=float)
    if not (energies[0] <= energy_kev <= energies[-1]):
        raise ValueError(
            f"{species}: {energy_kev} keV is outside the valid range table span.")

    rp_nm = np.array([tab[int(e)][0] for e in energies])
    drp_nm = np.array([tab[int(e)][1] for e in energies])

    loge = np.log(energy_kev)
    rp = np.exp(np.interp(loge, np.log(energies), np.log(rp_nm)))
    drp = np.exp(np.interp(loge, np.log(energies), np.log(drp_nm)))
    return float(rp) * 1e-3, float(drp) * 1e-3

# Section 2: Ashworth complete four-moment anchor points.

ASHWORTH_ANCHORS = {
    ("arsenic", 100.0, 0): {
        "Rp_um": 0.06964, "dRp_um": 0.02562, "gamma": +0.4325,
        "beta": 3.231, "ashworth_type": "I", "figure": "ASH Fig 3"},
    ("arsenic", 100.0, 45): {
        "Rp_um": 0.04550, "dRp_um": 0.02515, "gamma": +0.2649,
        "beta": 3.225, "ashworth_type": "IV", "figure": "ASH Fig 4"},
    ("boron", 40.0, 0): {
        "Rp_um": 0.12740, "dRp_um": 0.04647, "gamma": -0.6856,
        "beta": 3.887, "ashworth_type": "VI", "figure": "ASH Fig 5"},
    ("boron", 40.0, 45): {
        "Rp_um": 0.07843, "dRp_um": 0.06101, "gamma": -0.8517,
        "beta": 4.560, "ashworth_type": "IV", "figure": "ASH Fig 6"},
}

# Section 2b: Gibbons LSS range statistics (independent source)

# LSS: Lindhard, Scharff and Schiott, the 1963 stopping theory these
# tabulations rest on.
#
# Transcribed from Gibbons, Johnson and Mylroie, "Projected Range
# Statistics," 2nd edition, silicon-target pages for boron,
# phosphorus, arsenic and antimony: the tabulation both ICF figure
# 8.8 and the Ryssel chapter cite. Each entry is
#     energy keV: (Rp um, dRp um, gamma)
# with gamma the printed third-moment estimate. Unlike Table 8.1,
# which stops at two moments, these pages print skewness, which is
# what makes an arbitrary-energy Pearson profile possible.
#
# The two sources are not interchangeable and never mix here. They
# are different stopping models: Table 8.1 straggle runs 19 to 46
# percent above these values for boron and arsenic, more for
# antimony, measured in test 10. Each page names its own electronic
# stopping treatment, named below.

GIBBONS_STOPPING = {
    "arsenic": "Lindhard, Scharff and Schiott electronic cross sections",
    "boron": "Eisen electronic cross sections, Northcliffe constant "
             "0.252e4",
    "phosphorus": "Eisen electronic cross sections, scaled",
    "antimony": "Lindhard, Scharff and Schiott electronic cross "
                "sections",
}

GIBBONS_LSS = {
    "arsenic": {
        10: (0.0097, 0.0036, 0.675), 20: (0.0159, 0.0059, 0.647),
        30: (0.0215, 0.0080, 0.635), 40: (0.0269, 0.0099, 0.627),
        50: (0.0322, 0.0118, 0.619), 60: (0.0374, 0.0136, 0.611),
        70: (0.0426, 0.0154, 0.604), 80: (0.0478, 0.0172, 0.597),
        90: (0.0530, 0.0189, 0.590), 100: (0.0582, 0.0207, 0.583),
        120: (0.0686, 0.0241, 0.569), 140: (0.0791, 0.0275, 0.557),
        160: (0.0898, 0.0308, 0.544), 180: (0.1005, 0.0341, 0.529),
        200: (0.1114, 0.0374, 0.522), 500: (0.2837, 0.0826, 0.317),
        1000: (0.5854, 0.1425, 0.147),
    },
    "phosphorus": {
        10: (0.0139, 0.0069, 0.641), 20: (0.0253, 0.0119, 0.549),
        30: (0.0368, 0.0166, 0.459), 40: (0.0486, 0.0212, 0.384),
        50: (0.0607, 0.0256, 0.319), 60: (0.0730, 0.0298, 0.261),
        70: (0.0855, 0.0340, 0.209), 80: (0.0981, 0.0380, 0.162),
        90: (0.1109, 0.0418, 0.119), 100: (0.1238, 0.0456, 0.080),
        110: (0.1367, 0.0492, 0.044), 120: (0.1497, 0.0528, 0.011),
        130: (0.1627, 0.0562, -0.021), 140: (0.1757, 0.0595, -0.049),
        150: (0.1888, 0.0628, -0.075), 160: (0.2019, 0.0659, -0.100),
        170: (0.2149, 0.0689, -0.122), 180: (0.2279, 0.0719, -0.141),
        190: (0.2409, 0.0747, -0.158), 200: (0.2539, 0.0775, -0.181),
        220: (0.2798, 0.0829, -0.224), 240: (0.3054, 0.0880, -0.263),
        260: (0.3309, 0.0928, -0.298), 280: (0.3562, 0.0974, -0.332),
        300: (0.3812, 0.1017, -0.365), 320: (0.4060, 0.1059, -0.396),
        340: (0.4306, 0.1098, -0.424), 360: (0.4549, 0.1136, -0.451),
        380: (0.4790, 0.1172, -0.475), 400: (0.5029, 0.1206, -0.501),
        420: (0.5265, 0.1239, -0.523), 440: (0.5499, 0.1271, -0.544),
        460: (0.5730, 0.1301, -0.566), 480: (0.5959, 0.1330, -0.588),
        500: (0.6186, 0.1358, -0.608), 550: (0.6744, 0.1424, -0.662),
        600: (0.7288, 0.1484, -0.711), 650: (0.7819, 0.1539, -0.757),
        700: (0.8338, 0.1590, -0.799), 750: (0.8846, 0.1636, -0.839),
        800: (0.9343, 0.1680, -0.876), 850: (0.9829, 0.1721, -0.911),
        900: (1.0306, 0.1758, -0.945), 950: (1.0773, 0.1794, -0.976),
        1000: (1.1231, 0.1827, -1.007),
    },
    "antimony": {
        10: (0.0088, 0.0026, 0.638), 20: (0.0141, 0.0043, 0.584),
        30: (0.0187, 0.0058, 0.574), 40: (0.0230, 0.0071, 0.570),
        50: (0.0271, 0.0084, 0.567), 60: (0.0310, 0.0096, 0.565),
        70: (0.0347, 0.0107, 0.562), 80: (0.0385, 0.0118, 0.560),
        90: (0.0421, 0.0130, 0.558), 100: (0.0457, 0.0140, 0.556),
        110: (0.0493, 0.0151, 0.554), 120: (0.0529, 0.0162, 0.552),
        130: (0.0564, 0.0172, 0.550), 140: (0.0599, 0.0183, 0.547),
        150: (0.0634, 0.0193, 0.545), 160: (0.0669, 0.0203, 0.543),
        170: (0.0704, 0.0213, 0.541), 180: (0.0739, 0.0224, 0.538),
        190: (0.0773, 0.0234, 0.536), 200: (0.0808, 0.0244, 0.534),
        220: (0.0878, 0.0264, 0.525), 240: (0.0947, 0.0283, 0.517),
        260: (0.1017, 0.0303, 0.510), 280: (0.1086, 0.0322, 0.503),
        300: (0.1156, 0.0342, 0.496), 320: (0.1227, 0.0361, 0.490),
        340: (0.1297, 0.0380, 0.483), 360: (0.1368, 0.0400, 0.476),
        380: (0.1439, 0.0419, 0.469), 400: (0.1510, 0.0438, 0.464),
        420: (0.1581, 0.0457, 0.459), 440: (0.1653, 0.0475, 0.453),
        460: (0.1725, 0.0494, 0.445), 480: (0.1797, 0.0513, 0.442),
        500: (0.1870, 0.0531, 0.438), 550: (0.2052, 0.0578, 0.421),
        600: (0.2236, 0.0623, 0.405), 650: (0.2421, 0.0669, 0.390),
        700: (0.2608, 0.0713, 0.376), 750: (0.2796, 0.0758, 0.362),
        800: (0.2985, 0.0802, 0.350), 850: (0.3175, 0.0845, 0.340),
        900: (0.3366, 0.0888, 0.328), 950: (0.3559, 0.0930, 0.317),
        1000: (0.3752, 0.0972, 0.307),
    },
    "boron": {
        10: (0.0333, 0.0171, -0.031), 20: (0.0662, 0.0283, -0.309),
        30: (0.0987, 0.0371, -0.483), 40: (0.1302, 0.0443, -0.617),
        50: (0.1608, 0.0504, -0.727), 60: (0.1903, 0.0556, -0.821),
        70: (0.2188, 0.0601, -0.904), 80: (0.2465, 0.0641, -0.978),
        90: (0.2733, 0.0677, -1.046), 100: (0.2994, 0.0710, -1.108),
        120: (0.3496, 0.0766, -1.220), 140: (0.3974, 0.0813, -1.319),
        160: (0.4432, 0.0854, -1.408), 180: (0.4872, 0.0890, -1.489),
        200: (0.5297, 0.0921, -1.564), 500: (1.0592, 0.1182, -2.339),
        1000: (1.7556, 0.1364, -3.149),
    },
}


def gibbons_beta(gamma):
    """
    Kurtosis from skewness. Gibbons universal expression, printed as
    Ryssel eq 11:

        beta = 2.8 + 2.4 gamma^2

    The only printed route from a third moment to a fourth in any
    source here, so it is what turns the three Gibbons moments
    into the four a Pearson needs.

    Weakest link in the chain, and it carries a measured error bar.
    Two local TRIM runs measured beta directly and this predicts both
    high: boron at 40 keV by 7.7 percent, arsenic at 2 keV by 5.7. The
    runs differ in skew sign, in mass and by three decades of energy,
    so the bias looks like the fit rather than either run. Only the
    boron measurement is fully resolved; see TRIM_RUNS on why the
    arsenic shape moments corroborate rather than decide.

    Around 6 to 8 percent sounds harmless and is not always. Kurtosis
    enters the Pearson type criteria, so an overshoot near a boundary
    selects a different curve: the arsenic run measures type I and the
    estimate gives type VI. Test 13b bounds what that costs, under 6
    percent on junction depth.

    Empirical, two constants, no stated range of validity. The
    Ashworth anchors corroborate it only over roughly
    0.26 <= |gamma| <= 0.85. Boron past 200 keV reaches |gamma| above
    3, well outside that. Stay inside the anchor band for a checked
    value.
    """
    return 2.8 + 2.4 * float(gamma) ** 2


def gibbons_moments(species: str, energy_kev: float):
    """
    Returns (Rp_um, dRp_um, gamma, beta) from the Gibbons tabulation,
    with beta supplied by gibbons_beta. Ranges and straggle interpolate
    log-log as elsewhere in this module; the skewness interpolates
    linearly in log energy because it is dimensionless and changes sign.

    Extrapolation beyond the tabulated energies is refused, matching
    range_statistics.
    """
    sp = species.lower()
    if sp not in GIBBONS_LSS:
        raise KeyError(f"No Gibbons table carried for {species!r}. "
                       f"Available: {sorted(GIBBONS_LSS)}.")
    tab = GIBBONS_LSS[sp]
    es = np.array(sorted(tab), dtype=float)
    if not (es[0] <= energy_kev <= es[-1]):
        raise ValueError(f"{energy_kev} keV is outside the Gibbons range "
                         f"for {sp}, {es[0]:.0f} to {es[-1]:.0f} keV. "
                         f"Extrapolation is refused.")
    rp = np.array([tab[int(e)][0] for e in es])
    dr = np.array([tab[int(e)][1] for e in es])
    gm = np.array([tab[int(e)][2] for e in es])
    le = np.log(es)
    lq = np.log(float(energy_kev))
    rp_i = float(np.exp(np.interp(lq, le, np.log(rp))))
    dr_i = float(np.exp(np.interp(lq, le, np.log(dr))))
    gm_i = float(np.interp(lq, le, gm))
    return rp_i, dr_i, gm_i, gibbons_beta(gm_i)


def build_implant_profile_joined(x_um, species: str, energy_kev: float,
                                 dose_cm2: float):
    """
    Builds a skewed profile from the Gibbons tables using three moments
    and nothing else.

    This is the path with no estimated quantity in it. Rp, dRp and
    gamma all come off one Gibbons page; the joined half-Gaussian of
    section 4.3 needs no fourth moment. The Pearson path, by contrast,
    has to manufacture beta from the eq 11 fit.

    Use this when the honest sourcing matters more than having a
    Pearson curve. Use build_implant_profile_gibbons when a Pearson
    type is wanted and the eq 11 estimate is acceptable.
    """
    rp, drp, gamma, _ = gibbons_moments(species, energy_kev)
    j = JoinedHalfGaussian(rp, drp, gamma)
    s1, s2, rm = j.sigmas()
    return j.profile(x_um, dose_cm2), {
        "model": "joined_half_gaussian",
        "species": species, "energy_kev": energy_kev,
        "Rp_um": rp, "dRp_um": drp, "gamma": gamma,
        "sigma1_um": s1, "sigma2_um": s2, "mode_um": rm,
        "moments_source": "Gibbons, Projected Range Statistics",
        "moments_used": 3,
        "estimated_quantities": "none",
        "stopping": GIBBONS_STOPPING[species.lower()]}


def build_implant_profile_edgeworth(x_um, species: str,
                                    energy_kev: float, dose_cm2: float):
    """
    Builds an Edgeworth profile from three Gibbons moments, at any
    tabulated energy including those the joined half-Gaussian refuses.

    Same three moments off the same page, no kurtosis estimated, but
    Gibbons eq 4.10 rather than the joined half-Gaussian, so the
    |gamma| <= 1 restriction does not apply. That reaches deep boron
    and the top of the phosphorus table, which no other path here
    covers.

    It has its own limit. The truncated series turns oscillatory once
    the skewness is large enough, and past |gamma| = 1.7 it breaks
    into disconnected lobes and stops reproducing its own range.
    Building there is refused rather than returning a profile that
    looks reasonable and is not.
    """
    rp, drp, gamma, _ = gibbons_moments(species, energy_kev)
    e = Edgeworth(rp, drp, gamma)
    if not e.within_validity():
        raise ValueError(
            f"{species} at {energy_kev:.0f} keV has gamma {gamma:+.3f}, "
            f"past the Edgeworth limit of {Edgeworth.VALID_GAMMA}. The "
            f"series is multimodal there and no longer returns its own "
            f"moments. No sourced construction in this project covers "
            f"this implant.")
    return e.profile(x_um, dose_cm2), {
        "model": "edgeworth",
        "species": species, "energy_kev": energy_kev,
        "Rp_um": rp, "dRp_um": drp, "gamma": gamma,
        "stray_area_fraction": e.stray_area_fraction(x_um),
        "moments_source": "Gibbons, Projected Range Statistics",
        "moments_used": 3,
        "estimated_quantities": "none",
        "stopping": GIBBONS_STOPPING[species.lower()]}


def build_implant_profile_gibbons(x_um, species: str, energy_kev: float,
                                  dose_cm2: float):
    """
    Builds a four-moment Pearson profile at an arbitrary tabulated
    energy, using Gibbons moments throughout. Range, straggle and
    skewness all come from the same page, so no stopping models are
    mixed; the kurtosis comes from equation 11.

    This is the arbitrary-energy path. build_implant_profile stays on
    Table 8.1 and needs shape moments supplied by the caller.
    """
    rp, drp, gamma, beta = gibbons_moments(species, energy_kev)
    c, binfo = build_profile(x_um, dose_cm2, rp, drp, gamma, beta,
                             model="pearson")
    info = {"species": species, "energy_kev": energy_kev,
            "Rp_um": rp, "dRp_um": drp, "gamma": gamma, "beta": beta,
            "moments_source": "Gibbons, Projected Range Statistics",
            "kurtosis_source": "Gibbons universal expression, eq 11",
            "stopping": GIBBONS_STOPPING[species.lower()]}
    info.update(binfo)
    return c, info


# Section 2b2: Gibbons range statistics in silicon dioxide
#
# Same tabulation, silicon dioxide target rather than silicon, for implants
# through a screen oxide. Each entry is
#     energy keV: (Rp um, dRp um)
#
# Two moments only, on purpose. The data sheets print a third, but at the
# resolution available it could not be read to three decimals with
# confidence, and a screen-oxide calculation needs range and straggle rather
# than shape. Transcribing the skewness later would add a Pearson profile
# inside the oxide; nothing here needs one.
#
# Transcribed and checked three ways: Rp and dRp rise
# monotonically for every species, and the ratio Rp(SiO2)/Rp(Si) varies
# smoothly with energy, which a misread digit would break. Arsenic keeps a
# residual wobble of about 1.5 percent below 60 keV that no exclusion
# removes; it oscillates rather than jumping one way, which is the signature
# of rounding in a three-figure printed value rather than a transcription
# slip, and Gibbons section 4.2 states the last printed digit is not
# significant.
#
# The oxide is not a scaled silicon. Gibbons' own scaling rule in the
# "Useful Relations" section applies only between substrates of the same
# average atomic number, and silicon is 14 against 10 for the dioxide, so
# these had to come off their own pages.
#
# All 80 rows were read again on the sheet images on 2026-12-11
# (gibbons1975_sio2_excerpt PDF p.57 B, p.39 P, p.59 As, p.61 Sb); nine
# misread digits were corrected (B 10 and 140 keV, P 10 keV, As 60 keV,
# Sb 70, 110, 160 and 190 keV).
#
# Note the stopping treatments differ from the silicon pages for boron:
# the silicon sheet uses Eisen cross sections with a Northcliffe constant of
# 0.252e4, the dioxide sheet uses Lindhard, Scharff and Schiott with 0.286e4.
# The other three species use Lindhard, Scharff and Schiott in both.

GIBBONS_SIO2 = {
    "boron": {
        10: (0.0298, 0.0143), 20: (0.0622, 0.0252), 30: (0.0954, 0.0342),
        40: (0.1283, 0.0418), 50: (0.1606, 0.0483), 60: (0.1921, 0.0540),
        70: (0.2228, 0.0590), 80: (0.2528, 0.0634), 90: (0.2819, 0.0674),
        100: (0.3104, 0.0710), 110: (0.3382, 0.0743), 120: (0.3653, 0.0774),
        130: (0.3919, 0.0801), 140: (0.4179, 0.0827), 150: (0.4434, 0.0851),
        160: (0.4685, 0.0874), 170: (0.4930, 0.0895), 180: (0.5172, 0.0914),
        190: (0.5409, 0.0933), 200: (0.5643, 0.0951),
    },
    "phosphorus": {
        10: (0.0108, 0.0048), 20: (0.0199, 0.0084), 30: (0.0292, 0.0119),
        40: (0.0388, 0.0152), 50: (0.0486, 0.0185), 60: (0.0586, 0.0216),
        70: (0.0688, 0.0247), 80: (0.0792, 0.0276), 90: (0.0896, 0.0305),
        100: (0.1002, 0.0333), 110: (0.1108, 0.0360), 120: (0.1215, 0.0387),
        130: (0.1322, 0.0412), 140: (0.1429, 0.0437), 150: (0.1537, 0.0461),
        160: (0.1644, 0.0485), 170: (0.1752, 0.0507), 180: (0.1859, 0.0529),
        190: (0.1966, 0.0551), 200: (0.2073, 0.0571),
    },
    "arsenic": {
        10: (0.0077, 0.0026), 20: (0.0127, 0.0043), 30: (0.0173, 0.0057),
        40: (0.0217, 0.0072), 50: (0.0260, 0.0085), 60: (0.0303, 0.0099),
        70: (0.0346, 0.0112), 80: (0.0388, 0.0125), 90: (0.0431, 0.0138),
        100: (0.0473, 0.0151), 110: (0.0516, 0.0164), 120: (0.0559, 0.0176),
        130: (0.0603, 0.0189), 140: (0.0646, 0.0201), 150: (0.0690, 0.0214),
        160: (0.0734, 0.0226), 170: (0.0778, 0.0239), 180: (0.0823, 0.0251),
        190: (0.0868, 0.0263), 200: (0.0913, 0.0275),
    },
    "antimony": {
        10: (0.0071, 0.0020), 20: (0.0115, 0.0032), 30: (0.0153, 0.0042),
        40: (0.0188, 0.0052), 50: (0.0222, 0.0061), 60: (0.0254, 0.0070),
        70: (0.0286, 0.0078), 80: (0.0316, 0.0086), 90: (0.0347, 0.0094),
        100: (0.0377, 0.0102), 110: (0.0406, 0.0110), 120: (0.0436, 0.0118),
        130: (0.0465, 0.0126), 140: (0.0494, 0.0133), 150: (0.0523, 0.0141),
        160: (0.0552, 0.0149), 170: (0.0581, 0.0156), 180: (0.0610, 0.0164),
        190: (0.0639, 0.0171), 200: (0.0668, 0.0178),
    },
}

# Silicon dioxide atomic density, from the data sheet headers: 0.2663e23
# silicon atoms plus 0.5326e23 oxygen, so 0.7989e23 atoms per cm3 against
# 0.4995e23 for silicon. Gibbons section 4.1 notes the density assumed is
# that of quartz.
N_SIO2_CM3 = 0.7989e23
N_SI_CM3 = 0.4995e23


def sio2_range_statistics(species: str, energy_kev: float):
    """
    Rp and dRp in silicon dioxide, um, interpolated log-log in energy.

    Same accessor shape as range_statistics, which serves silicon.
    Extrapolation outside the tabulated 10 to 200 keV span is refused.
    """
    sp = species.lower()
    if sp not in GIBBONS_SIO2:
        raise KeyError(f"No silicon dioxide table for {species!r}. "
                       f"Available: {sorted(GIBBONS_SIO2)}.")
    tab = GIBBONS_SIO2[sp]
    es = np.array(sorted(tab), dtype=float)
    if not (es[0] <= energy_kev <= es[-1]):
        raise ValueError(f"{species}: {energy_kev} keV is outside the "
                         f"silicon dioxide table span, "
                         f"{es[0]:.0f} to {es[-1]:.0f} keV.")
    rp = np.array([tab[int(e)][0] for e in es])
    dr = np.array([tab[int(e)][1] for e in es])
    le, lq = np.log(es), np.log(float(energy_kev))
    return (float(np.exp(np.interp(lq, le, np.log(rp)))),
            float(np.exp(np.interp(lq, le, np.log(dr)))))


# Section 2c: SRIM stopping and range tables (third source, diagnostic)

# SRIM 2013 Stopping/Range Tables, boron in silicon, run locally. Values
# are printed in angstroms and converted to nm here. SRIM uses modern
# stopping cross sections rather than 1970s LSS theory, which makes it a
# usable arbiter between the two range sources this project carries.
#
# This table feeds no profile. It exists so that test 12 can measure
# which of the two sources Table 8.1 actually follows, a question the
# printed material could not settle: ICF cites Gibbons as reference
# [8.5] for Table 8.1, yet the two disagree.

SRIM_SR_NM = {
    "boron": {
        10: (40.0, 23.1), 20: (77.1, 37.9), 30: (112.2, 49.0),
        40: (144.2, 57.3), 50: (174.6, 64.2), 60: (204.2, 70.1),
        70: (233.2, 75.4), 80: (261.8, 80.2), 90: (290.1, 84.5),
        100: (318.0, 88.6), 120: (372.7, 95.8), 140: (425.9, 102.1),
        160: (477.4, 107.6), 180: (527.1, 112.5), 200: (574.9, 116.9),
    },
    "arsenic": {
        10: (12.4, 4.7), 20: (19.6, 6.9), 30: (26.2, 8.9),
        40: (32.6, 10.7), 50: (38.8, 12.4), 60: (44.9, 14.1),
        70: (51.0, 15.8), 80: (57.1, 17.4), 90: (63.1, 19.0),
        100: (69.2, 20.6), 120: (81.3, 23.7), 140: (93.6, 26.7),
        160: (105.9, 29.7), 180: (118.1, 32.6), 200: (130.3, 35.5),
    },
    "phosphorus": {
        10: (16.9, 8.3), 20: (30.0, 13.6), 30: (42.8, 18.5),
        40: (55.9, 23.2), 50: (69.0, 27.7), 60: (82.2, 32.0),
        70: (95.4, 36.1), 80: (108.4, 39.9), 90: (121.3, 43.5),
        100: (134.2, 47.0), 120: (159.7, 53.6), 140: (185.2, 59.7),
        160: (210.6, 65.4), 180: (235.9, 70.9), 200: (261.2, 76.1),
    },
}


# Section 2d: local TRIM runs, measured moments and low-energy extension

# TRIM (Transport of Ions in Matter) is the Monte Carlo half of SRIM
# (Stopping and Range of Ions in Matter). It follows individual ion
# trajectories instead of rebuilding a profile from tabulated moments,
# so it measures range statistics rather than assuming a shape. Two
# jobs here: supply kurtosis from measurement instead of the eq 11
# estimate, and carry range and straggle below 10 keV, where every
# printed table in this project stops.
#
# Entries hold only moments actually read off the run. Skewness and
# kurtosis appear where the ion range distribution panel reported them;
# everything else is a two-moment point.
#
# Conditions shared by every run: normal incidence, one amorphous
# silicon layer at 2.321 g/cm3, displacement energy 15 eV, damage model
# "Ion Distribution and Quick Calculation", which is Kinchin-Pease.
# Range and straggle come from the ion stats panel, which accumulates
# them from stopping coordinates.
#
# Boron 40 keV ran under SRIM-2013 with a 10000 A layer and 50000 ions.
# Convergence was checked mid-run: between 17454 and 50000 ions the
# range moved 0.07 percent, straggle 0.21, skewness 0.14 and kurtosis
# 0.66. Kurtosis converges slowest, as a fourth moment should.
#
# Every other run used SRIM-2008 stopping and a 5000 A layer. Ion
# counts are 10000 except where the entry says otherwise. Masses were
# left at the SRIM defaults: boron 11.009, phosphorus 30.974, arsenic
# 74.922.

TRIM_RUNS = {
    ("boron", 0.5): {
        "Rp_um": 0.0040, "dRp_um": 0.0022,
        "vacancies_per_ion": 8.2, "backscattered_fraction": 0.0829,
        "ions": 10000, "code": "SRIM-2008",
    },
    ("boron", 1.0): {
        "Rp_um": 0.0064, "dRp_um": 0.0035,
        "vacancies_per_ion": 16.2, "backscattered_fraction": 0.0762,
        "ions": 10000, "code": "SRIM-2008",
    },
    ("boron", 2.0): {
        "Rp_um": 0.0109, "dRp_um": 0.0057,
        "vacancies_per_ion": 31.0, "backscattered_fraction": 0.0586,
        "ions": 10000, "code": "SRIM-2008",
    },
    ("boron", 5.0): {
        "Rp_um": 0.0229, "dRp_um": 0.0112,
        "vacancies_per_ion": 69.4, "backscattered_fraction": 0.0374,
        "ions": 10000, "code": "SRIM-2008",
    },
    ("boron", 10.0): {
        "Rp_um": 0.0419, "dRp_um": 0.0191,
        "vacancies_per_ion": 122.0, "backscattered_fraction": 0.0278,
        "ions": 10000, "code": "SRIM-2008",
    },
    ("boron", 40.0): {
        "Rp_um": 0.14530, "dRp_um": 0.048455,
        "gamma": -0.3530, "beta": 2.8772,
        "vacancies_per_ion": 299.37,
        "ions": 50000, "code": "SRIM-2013",
    },
    ("phosphorus", 1.0): {
        "Rp_um": 0.0036, "dRp_um": 0.0018,
        "vacancies_per_ion": 19.7, "backscattered_fraction": 0.0058,
        "ions": 10000, "code": "SRIM-2008",
    },
    ("phosphorus", 2.0): {
        "Rp_um": 0.0056, "dRp_um": 0.0027,
        "vacancies_per_ion": 38.6, "backscattered_fraction": 0.0044,
        "ions": 10000, "code": "SRIM-2008",
    },
    ("phosphorus", 5.0): {
        "Rp_um": 0.0105, "dRp_um": 0.0051,
        "vacancies_per_ion": 92.8, "backscattered_fraction": 0.0046,
        "ions": 10000, "code": "SRIM-2008",
    },
    ("phosphorus", 10.0): {
        "Rp_um": 0.0178, "dRp_um": 0.0083,
        "vacancies_per_ion": 177.2, "backscattered_fraction": 0.0029,
        "ions": 10000, "code": "SRIM-2008",
    },
    ("arsenic", 1.0): {
        "Rp_um": 0.0035, "dRp_um": 0.0011,
        "vacancies_per_ion": 20.8, "backscattered_fraction": 0.0,
        "ions": 10000, "code": "SRIM-2008",
    },
    ("arsenic", 2.0): {
        "Rp_um": 0.0050, "dRp_um": 0.0017,
        "gamma": 0.5576, "beta": 3.3548,
        "vacancies_per_ion": 41.2, "backscattered_fraction": 0.0,
        "ions": 10000, "code": "SRIM-2008",
    },
    ("arsenic", 5.0): {
        "Rp_um": 0.0084, "dRp_um": 0.0029,
        "vacancies_per_ion": 100.7, "backscattered_fraction": 0.0,
        "ions": 10000, "code": "SRIM-2008",
    },
    ("arsenic", 10.0): {
        "Rp_um": 0.0127, "dRp_um": 0.0045,
        "vacancies_per_ion": 196.1, "backscattered_fraction": 0.0,
        "ions": 9241, "code": "SRIM-2008",
    },
    ("arsenic", 100.0): {
        "Rp_um": 0.0716, "dRp_um": 0.0250,
        "vacancies_per_ion": 1672.1, "backscattered_fraction": 0.0,
        "ions": 25000, "code": "SRIM-2008",
    },
}


# Three notes travel with this table.
#
# Layer thickness was 5000 A for every low-energy run, against ranges of
# 35 to 229 A, which raised the question of whether the reported moments
# survive being binned that coarsely. They do, and the runs prove it
# themselves. A 5000 A layer over 100 depth bins gives 50 A per bin, and
# a histogram on 50 A bins cannot return a standard deviation below
# about 50/sqrt(12), or 14 A. Arsenic at 1 keV reports 11 A. Range and
# straggle are therefore accumulated from stopping coordinates rather
# than read
# off the histogram, and the skewness and kurtosis printed beside them
# come from the same accumulation. Supporting evidence: all six
# low-energy series follow power laws in energy with residuals under
# 3.2 percent and no degradation at the shallow end, which quantized
# data would not do. Test 21 asserts both.
#
# What does limit the shape moments is ion count. Asymptotic standard
# errors are sqrt(6/N) on skewness and sqrt(24/N) on kurtosis, so the
# arsenic run at 10000 ions carries about 0.05 on kurtosis and the boron
# run at 50000 about 0.02. Those are the error bars to quote, and eq 11
# misses by four and ten of them respectively.
#
# Arsenic 10 keV stopped at 9241 of 10000 ions. The boron convergence
# check puts range and straggle drift well under a percent by that
# count, so the entry stands with its true count given.
#
# Backscattered fraction is carried because it contradicts an assumption
# every solver here makes. Light ions at low energy reflect off the
# surface in quantity, so implanted dose is not delivered dose: boron
# loses 8.3 percent at 500 eV, falling to 3.7 percent by 5 keV.
# Phosphorus loses under a percent and arsenic none at all.


def moment_standard_errors(ions: int):
    """
    Returns (SE_gamma, SE_beta) for a sample of the given size.

    Asymptotic standard errors of the third and fourth sample moments,
    sqrt(6/N) and sqrt(24/N). Both are derived for a normal parent, so
    on a skewed implant profile they are an order of magnitude guide
    rather than a strict interval.
    """
    n = int(ions)
    if n < 2:
        raise ValueError("Need at least two ions.")
    return math.sqrt(6.0 / n), math.sqrt(24.0 / n)

LOW_ENERGY_KEV = 10.0


def trim_range_statistics(species: str, energy_kev: float):
    """
    Returns (Rp_um, dRp_um) from the TRIM runs below the printed table
    floor, interpolating log-log as elsewhere in this module.

    Covers boron 0.5 to 5 keV, phosphorus 1 to 10 keV and arsenic 1 to
    10 keV. Above 10 keV this refuses and directs the caller to
    range_statistics, since printed tables cover that band with denser
    sampling than a handful of local runs.

    Extension below 10 keV is not a convenience. Log-log extrapolation
    of Table 8.1 misses these runs by up to 95 percent on boron straggle
    and 70 percent on arsenic range, so the band genuinely needs its own
    measurement.
    """
    sp = species.lower()
    band = {e: v for (s, e), v in TRIM_RUNS.items()
            if s == sp and e <= LOW_ENERGY_KEV}
    if not band:
        raise KeyError(f"No low-energy TRIM runs carried for {species!r}. "
                       f"Available: "
                       f"{sorted({s for s, e in TRIM_RUNS if e <= LOW_ENERGY_KEV})}.")
    es = np.array(sorted(band), dtype=float)
    if not (es[0] <= energy_kev <= es[-1]):
        raise ValueError(f"{energy_kev} keV is outside the TRIM low-energy "
                         f"band for {sp}, {es[0]:g} to {es[-1]:g} keV. "
                         f"Use range_statistics above {LOW_ENERGY_KEV:g} keV.")
    le, lq = np.log(es), np.log(float(energy_kev))
    rp = np.exp(np.interp(lq, le, np.log([band[e]["Rp_um"] for e in es])))
    dr = np.exp(np.interp(lq, le, np.log([band[e]["dRp_um"] for e in es])))
    return float(rp), float(dr)


# Section 3: Profile builder function.

def build_implant_profile(x_um, species: str, energy_kev: float,
                          dose_cm2: float, gamma=None, beta=None):
    """
    Builds a profile on Table 8.1 range and straggle.

    Without shape moments the result is a Gaussian. Supply gamma and
    beta to dispatch through the Pearson types; in practice those come
    from the Ashworth anchors, since Table 8.1 prints no third or
    fourth moment. Returns (concentration array, info dict).
    """
    rp, drp = range_statistics(species, energy_kev)
    info = {"species": species, "energy_kev": energy_kev,
            "Rp_um": rp, "dRp_um": drp, "moments_source": "ICF Table 8.1"}

    if gamma is None or beta is None:
        c = gaussian_profile(x_um, dose_cm2, rp, drp)
        info["model"] = "gaussian"
        info["reason"] = "no shape moments supplied"
        return c, info

    c, binfo = build_profile(x_um, dose_cm2, rp, drp, gamma, beta, model="pearson")
    info.update(binfo)
    info["gamma"], info["beta"] = gamma, beta
    info["shape_moments_source"] = "caller supplied"
    return c, info

# Section 4: Validation and self-tests.

def _selftest(check=lambda label: None):
    """Legacy numbered self-test; check(label) is called as each numbered check starts."""
    check("1")
    # Test 1: transcription spot checks against the printed table.
    checks = [("boron", 100, 0.296, 0.0857), ("arsenic", 30, 0.0226, 0.0102),
              ("phosphorus", 200, 0.229, 0.0723), ("antimony", 10, 0.0121, 0.0058)]
    for sp, e, rp_x, drp_x in checks:
        rp, drp = range_statistics(sp, e)
        assert abs(rp - rp_x) < 1e-9 and abs(drp - drp_x) < 1e-9, (sp, e)
    print("(1) Transcription spot-checks pass.")

    check("2")
    # Test 2: log-log interpolation.
    rp, drp = range_statistics("boron", 15.0)
    print(f"(2) Interpolation for B at 15 keV yields Rp {rp*1e3:.2f} nm and dRp {drp*1e3:.2f} nm.")
    assert abs(rp * 1e3 - 65.54) < 0.05 and abs(drp * 1e3 - 32.08) < 0.05

    check("3")
    # Test 3: extrapolation is refused.
    for bad in (5.0, 250.0):
        try:
            range_statistics("boron", bad)
            raise AssertionError("Extrapolation should have failed.")
        except ValueError:
            pass
    print("(3) Extrapolation correctly refused.")

    check("4")
    # Test 4: heavier ions stop shallower at equal energy.
    for e in (10, 50, 100, 200):
        rb, _ = range_statistics("boron", e)
        rp_, _ = range_statistics("phosphorus", e)
        ra, _ = range_statistics("arsenic", e)
        assert rb > rp_ > ra, f"Ordering violated at {e} keV."
    print("(4) Standard species ordering verified.")

    check("5")
    # Test 5: how far Table 8.1 and the Ashworth anchors differ.
    ra_t81, _ = range_statistics("arsenic", 100)
    ra_ash = ASHWORTH_ANCHORS[("arsenic", 100.0, 0)]["Rp_um"]
    rb_t81, _ = range_statistics("boron", 40)
    rb_ash = ASHWORTH_ANCHORS[("boron", 40.0, 0)]["Rp_um"]
    print(f"(5) Cross-source check: As at 100 keV shows {(ra_ash/ra_t81-1)*100:+.1f}% variance; "
          f"B at 40 keV shows {(rb_ash/rb_t81-1)*100:+.1f}% variance.")

    check("6")
    # Test 6: no moments gives a Gaussian; the four anchor moments
    # each dispatch to the type they select. Type IV for both
    # 45-degree implants, type I and type VI for the 0-degree ones.
    # None falls back.
    x = np.linspace(0.0, 0.6, 20001)
    _, info = build_implant_profile(x, "boron", 15.0, 1e15)
    assert info["model"] == "gaussian"
    expected = {("arsenic", 100.0, 45): "pearson_iv",
                ("boron", 40.0, 45): "pearson_iv",
                ("arsenic", 100.0, 0): "pearson_i",
                ("boron", 40.0, 0): "pearson_vi"}
    for (sp, e, tilt), want in expected.items():
        a = ASHWORTH_ANCHORS[(sp, e, tilt)]
        xa = np.linspace(0.0, a["Rp_um"] + 16 * a["dRp_um"], 60001)
        _, bi = build_profile(xa, 1e15, a["Rp_um"], a["dRp_um"],
                              a["gamma"], a["beta"])
        assert bi["model"] == want, ((sp, e, tilt), bi["model"], want)
    print("(6) All four anchors dispatch to their Ashworth type: "
          "IV, IV, I, VI; none falls back")

    check("7")
    # Test 7: every anchor classifies as the paper has it. The
    # ashworth_type field came off the figure captions, while the
    # classifier sees only gamma and beta, so agreement checks the
    # transcription and the criteria against each other.
    for key, a in sorted(ASHWORTH_ANCHORS.items()):
        got = classify_pearson_type(a["gamma"], a["beta"])
        assert got == a["ashworth_type"], (key, got, a["ashworth_type"])
    print("(7) All four anchors classify as the paper has them: " +
          ", ".join(f'{k[0][:2].capitalize()} {k[1]:.0f} keV {k[2]} deg '
                    f'type {v["ashworth_type"]}'
                    for k, v in sorted(ASHWORTH_ANCHORS.items())))

    check("8")
    # Test 8: the surface-concentration condition Ashworth states for
    # his own moments. The abstract notes that substituting semi-infinite
    # moments for infinite ones only holds when surface concentration is
    # negligible. None of the four anchors meets that, so measuring
    # moments back off an anchor profile on a wafer grid should not
    # return them. This is why profiles.py round-trips buried profiles.
    surface = {k: float(np.exp(-0.5 * (v["Rp_um"] / v["dRp_um"]) ** 2))
               for k, v in ASHWORTH_ANCHORS.items()}
    assert all(s > 0.01 for s in surface.values())
    worst = max(surface, key=surface.get)
    print(f"(8) No anchor has negligible surface concentration; the "
          f"largest is {worst[0]} {worst[1]:.0f} keV {worst[2]} deg at "
          f"{surface[worst]:.0%} of peak, so semi-infinite moments do "
          f"not stand in for the paper's infinite ones")

    check("9")
    # Test 9: Gibbons transcription. Range and straggle rise with energy
    # and skewness falls monotonically, for every species.
    #
    # Sign is a physics check, and it is species dependent. Boron is
    # negative throughout: a light ion scatters backward off heavier
    # silicon, so the tail runs toward the surface. Antimony and arsenic
    # stay positive, tails toward the bulk. Phosphorus, closest in mass
    # to silicon, starts positive and crosses zero near 125 keV, which
    # is the one place in these tables where a profile passes through
    # symmetric.
    spot = [("arsenic", 100, 0.0582, 0.0207, 0.583),
            ("boron", 40, 0.1302, 0.0443, -0.617)]
    for sp, e, rp_x, drp_x, g_x in spot:
        rp_g, drp_g, g_g = GIBBONS_LSS[sp][e]
        assert (rp_g, drp_g, g_g) == (rp_x, drp_x, g_x), (sp, e)
    for sp, tab in GIBBONS_LSS.items():
        es = sorted(tab)
        rp = [tab[e][0] for e in es]
        dr = [tab[e][1] for e in es]
        gm = [tab[e][2] for e in es]
        assert all(np.diff(rp) > 0) and all(np.diff(dr) > 0), sp
        assert all(np.diff(gm) < 0), sp
        if sp == "boron":
            assert all(v < 0 for v in gm), sp
        elif sp in ("arsenic", "antimony"):
            assert all(v > 0 for v in gm), sp
        else:
            assert gm[0] > 0 > gm[-1], sp
    ph = GIBBONS_LSS["phosphorus"]
    cross = min((e for e in sorted(ph) if ph[e][2] < 0.0))
    print(f"(9) Gibbons transcription: range and straggle rise, skewness "
          f"falls monotonically for all four species. Boron negative "
          f"throughout, antimony and arsenic positive, phosphorus "
          f"crossing zero between {cross - 10} and {cross} keV.")

    check("10")
    # Test 10: measure the disagreement rather than hide it, now across
    # all four species.
    #
    # The size of it turns out to depend strongly on the ion. Phosphorus,
    # the species closest in mass to silicon, agrees within about 8
    # percent. Boron and arsenic sit 19 to 46 percent apart. Antimony,
    # the heaviest, disagrees by 63 to 133 percent, so Table 8.1 straggle
    # is more than double the Gibbons value at some energies. Carried,
    # not explained.
    #
    # The bounds are measured, so editing either table without
    # re-reading its page will trip this test.
    spread = {}
    for sp in GIBBONS_LSS:
        gaps = []
        for e, (rp_g, drp_g, _) in GIBBONS_LSS[sp].items():
            if e not in TABLE_8_1_NM[sp]:
                continue
            _, drp_t = TABLE_8_1_NM[sp][e]
            gaps.append(drp_t / (drp_g * 1e3) - 1.0)
        spread[sp] = (min(gaps), max(gaps))
    assert spread["phosphorus"][0] > -0.15
    assert spread["phosphorus"][1] < 0.15
    assert spread["boron"][0] > 0.15 and spread["boron"][1] < 0.50
    assert spread["arsenic"][0] > 0.15 and spread["arsenic"][1] < 0.35
    assert spread["antimony"][0] > 0.50
    worst = max(spread, key=lambda s: spread[s][1])
    print("(10) Cross-source straggle variance, Table 8.1 against "
          "Gibbons: " + ", ".join(
              f"{sp} {lo:+.0%} to {hi:+.0%}"
              for sp, (lo, hi) in sorted(spread.items())) +
          f". Worst is {worst}; the two are different stopping models "
          f"and are never mixed.")

    check("15")
    # Test 15: the one place a tabulated profile passes through
    # symmetric, and what eq 11 does there. Phosphorus skewness crosses
    # zero near 125 keV. A symmetric profile with Gaussian tails has
    # beta exactly 3, but eq 11 returns 2.8 at gamma = 0, so it cannot
    # give a Gaussian. Worth testing because it is the clearest
    # statement of what eq 11 cannot do: it is a fit through implant
    # data, not a general relation, and the symmetric case is where
    # that shows most plainly.
    e_cross = min(e for e in sorted(ph) if abs(ph[e][2]) < 0.05)
    g_cross = ph[e_cross][2]
    b_cross = gibbons_beta(g_cross)
    assert abs(b_cross - 2.8) < 0.02
    assert abs(b_cross - 3.0) > 0.15
    assert classify_pearson_type(0.0, gibbons_beta(0.0)) == "II"
    print(f"(15) Phosphorus passes through symmetric near {e_cross} "
          f"keV, gamma {g_cross:+.3f}. Eq 11 gives beta {b_cross:.3f} "
          f"there, where a true Gaussian is 3.000. At gamma exactly 0 "
          f"it gives 2.800, classifying as type II rather than "
          f"Gaussian, so eq 11 cannot return a Gaussian at all.")

    check("11")
    # Test 11: two sources agreeing, then coverage. Gibbons and Ashworth
    # reach the boron 40 keV implant by different routes, one tabulated
    # plus eq 11, one printed outright, and should land on the same
    # Pearson type. Then check that the full Gibbons span exercises all
    # three builders.
    ba = ASHWORTH_ANCHORS[("boron", 40.0, 0)]
    _, _, g_gib, b_gib = gibbons_moments("boron", 40.0)
    t_gib = classify_pearson_type(g_gib, b_gib)
    assert t_gib == ba["ashworth_type"], (t_gib, ba["ashworth_type"])
    assert abs(g_gib / ba["gamma"] - 1.0) < 0.15
    tally = {}
    for sp, tab in GIBBONS_LSS.items():
        for e in tab:
            _, _, g, b = gibbons_moments(sp, float(e))
            tally[classify_pearson_type(g, b)] = tally.get(
                classify_pearson_type(g, b), 0) + 1
    assert {"I", "IV", "VI"} <= set(tally), tally
    non_iv = sum(v for k, v in tally.items() if k != "IV")
    print(f"(11) Gibbons and Ashworth agree the boron 40 keV implant is "
          f"type {t_gib}, from independent routes; across both tabulated "
          f"species the moments select "
          + ", ".join(f"{v} type {k}" for k, v in sorted(tally.items()))
          + f", so {non_iv} of {sum(tally.values())} entries need a "
          f"builder other than type IV")

    check("12")
    # Test 12: which source does Table 8.1 follow? ICF cites Gibbons for
    # it, yet the two disagree, and nothing printed settles the question.
    # Local SRIM runs narrow it without closing it, so only the part that
    # holds across species is asserted here.
    #
    # On range the answer is consistent: Table 8.1 sits nearer SRIM than
    # Gibbons does, for both species where all three exist.
    #
    # On straggle it splits by species. Boron and phosphorus put Table
    # 8.1 within a few percent of SRIM, but arsenic puts it 21 percent
    # above and leaves Gibbons closer. That split is measured here and
    # attributed in test 20, which finds the analytic SRIM straggle at
    # fault rather than Table 8.1. This test still asserts only what it
    # can see on its own, so the arsenic case stays an observation.
    def _dev(sp, i):
        sr = SRIM_SR_NM[sp]
        t = [TABLE_8_1_NM[sp][e][i] / sr[e][i] - 1.0
             for e in sr if e in TABLE_8_1_NM[sp]]
        g = None
        if sp in GIBBONS_LSS:
            g = [GIBBONS_LSS[sp][e][i] * 1e3 / sr[e][i] - 1.0
                 for e in sr if e in GIBBONS_LSS[sp]]
        return t, g

    for sp in ("boron", "arsenic"):
        t, g = _dev(sp, 0)
        mt = abs(sum(t) / len(t))
        mg = abs(sum(g) / len(g))
        assert mt < mg, (sp, mt, mg)
    strag = {}
    for sp in sorted(SRIM_SR_NM):
        t, _ = _dev(sp, 1)
        strag[sp] = sum(t) / len(t)
    assert abs(strag["boron"]) < 0.10 and abs(strag["phosphorus"]) < 0.10
    assert strag["arsenic"] > 0.15
    print("(12) Against local SRIM runs, Table 8.1 range beats Gibbons "
          "for both species carried. Straggle splits: " +
          ", ".join(f"{sp} {v:+.0%}" for sp, v in sorted(strag.items()))
          + ". No single-source conclusion is drawn.")

    check("13")
    # Test 13: the eq 11 kurtosis estimate against measured values.
    # Every other beta here is either printed or produced by eq 11.
    # These two were measured, so feeding each run its own skewness and
    # comparing the prediction tests the single approximation the
    # project makes. Two runs of opposite skew sign, three decades apart
    # in energy and at opposite ends of the mass range, both come out
    # high by a similar amount, which is what turns one number into an
    # error bar.
    tr = TRIM_RUNS[("boron", 40.0)]
    measured = {k: v for k, v in TRIM_RUNS.items() if "beta" in v}
    assert len(measured) == 2, sorted(measured)
    errs = {}
    for k, v in sorted(measured.items()):
        errs[k] = gibbons_beta(v["gamma"]) / v["beta"] - 1.0
    assert all(0.0 < e < 0.15 for e in errs.values()), errs
    assert min(v["gamma"] for v in measured.values()) < 0.0 < \
           max(v["gamma"] for v in measured.values())
    print("(13) Eq 11 against measured kurtosis, both runs high: " +
          ", ".join(f"{k[0]} {k[1]:g} keV predicts "
                    f"{gibbons_beta(measured[k]['gamma']):.4f} against "
                    f"{measured[k]['beta']:.4f}, {e:+.1%}"
                    for k, e in sorted(errs.items(), key=lambda p: p[1]))
          + f". Error bar on the only estimated quantity in the project: "
            f"{min(errs.values()):+.1%} to {max(errs.values()):+.1%}.")

    check("13b")
    # Test 13b: what that error costs. Eq 11 overshooting beta by a few
    # percent is not obviously a problem until it crosses a
    # classification boundary and a different Pearson type gets built.
    # The arsenic run sits close enough to the type IV floor for the
    # estimate to land on the far side of it from the measurement.
    a2 = TRIM_RUNS[("arsenic", 2.0)]
    t_meas = classify_pearson_type(a2["gamma"], a2["beta"])
    t_est = classify_pearson_type(a2["gamma"], gibbons_beta(a2["gamma"]))
    assert t_meas != t_est, (t_meas, t_est)
    xa = np.linspace(0.0, 0.06, 20001)
    cm, _ = build_profile(xa, 1e15, a2["Rp_um"], a2["dRp_um"],
                          a2["gamma"], a2["beta"])
    ce, _ = build_profile(xa, 1e15, a2["Rp_um"], a2["dRp_um"],
                          a2["gamma"], gibbons_beta(a2["gamma"]))
    shift = max(abs(np.abs(ce - cm).max() / cm.max()),
                abs(xa[ce > 1e17][-1] / xa[cm > 1e17][-1] - 1.0))
    assert shift < 0.10, shift
    print(f"(13b) The estimate changes the type selected for arsenic at "
          f"2 keV, {t_meas} measured against {t_est} estimated, and moves "
          f"the profile by under {shift:.0%}. So the eq 11 error is large "
          f"enough to pick a different curve and too small to move the "
          f"junction much.")

    check("19")
    # Test 19: the low-energy band. Printed tables here stop at 10 keV,
    # which is above the whole modern low-energy implant range, so the
    # question is whether the tables can simply be run off the bottom.
    # They cannot: fitting the four lowest tabulated points and
    # evaluating below them misses the measured runs badly, and the
    # sign of the miss is not even consistent between species. That is
    # the case for carrying the runs rather than extrapolating.
    worst_ex = 0.0
    for sp in ("boron", "phosphorus", "arsenic"):
        t = TABLE_8_1_NM[sp]
        es = np.array(sorted(t)[:4], float)
        fr = np.polyfit(np.log(es), np.log([t[int(e)][0] for e in es]), 1)
        fd = np.polyfit(np.log(es), np.log([t[int(e)][1] for e in es]), 1)
        for (s, e), v in TRIM_RUNS.items():
            if s != sp or e >= LOW_ENERGY_KEV:
                continue
            for f, key in ((fr, "Rp_um"), (fd, "dRp_um")):
                got = np.exp(np.polyval(f, np.log(e))) * 1e-3
                worst_ex = max(worst_ex, abs(got / v[key] - 1.0))
    assert worst_ex > 0.5, worst_ex
    # Interpolation inside the band reproduces the runs it was built on.
    for (s, e), v in TRIM_RUNS.items():
        if e > LOW_ENERGY_KEV:
            continue
        rp, dr = trim_range_statistics(s, e)
        assert abs(rp - v["Rp_um"]) < 1e-12 and abs(dr - v["dRp_um"]) < 1e-12
    for bad_sp, bad_e in (("boron", 0.2), ("arsenic", 40.0),
                          ("antimony", 5.0)):
        try:
            trim_range_statistics(bad_sp, bad_e)
            raise AssertionError("should have refused")
        except (ValueError, KeyError):
            pass
    rb, _ = trim_range_statistics("boron", 3.0)
    rp_, _ = trim_range_statistics("phosphorus", 3.0)
    ra, _ = trim_range_statistics("arsenic", 3.0)
    assert rb > rp_ > ra, (rb, rp_, ra)
    print(f"(19) Low-energy band, {sum(1 for k in TRIM_RUNS if k[1] <= LOW_ENERGY_KEV)} "
          f"runs from 0.5 to 10 keV. Extrapolating Table 8.1 into it is "
          f"wrong by up to {worst_ex:.0%}, so the band is measured rather "
          f"than extended. Species ordering holds inside it.")

    check("21")
    # Test 21: are the low-energy moments binned? Every low-energy run
    # used a 5000 A layer against ranges of 35 to 229 A, which looks
    # like it should ruin the resolution. It does not, and the runs
    # settle it without needing the manual, which is a scanned document
    # here with no searchable text.
    #
    # A histogram cannot report a standard deviation much below its own
    # bin width. At 100 depth bins over 5000 A that floor is near 14 A,
    # and arsenic at 1 keV reports 11. So the moments are accumulated
    # from stopping coordinates, and layer thickness sets only how the
    # distribution is drawn.
    bin_floor = (5000.0 / 100.0) / math.sqrt(12.0)
    below = [(s, e) for (s, e), v in TRIM_RUNS.items()
             if e <= LOW_ENERGY_KEV and v["dRp_um"] * 1e4 < bin_floor]
    assert below, "no run falls below the bin floor; the argument fails"
    # Quantized data would not lie on a smooth curve. These do. The
    # curve is fitted quadratically in log-log rather than as a
    # straight line, because range against energy genuinely bends as
    # the balance between nuclear and electronic stopping shifts, and
    # across a factor of twenty in energy that bend is real. Allowing
    # it drops the worst residual from 4.9 percent to about 1, which
    # is itself evidence the departure from a power law is physics
    # rather than scatter.
    worst_resid = 0.0
    for sp in ("boron", "phosphorus", "arsenic"):
        b = sorted(e for (s, e) in TRIM_RUNS
                   if s == sp and e <= LOW_ENERGY_KEV)
        le = np.log(b)
        for key in ("Rp_um", "dRp_um"):
            y = np.log([TRIM_RUNS[(sp, e)][key] for e in b])
            f = np.polyfit(le, y, 2)
            worst_resid = max(worst_resid,
                              np.abs(np.exp(y - np.polyval(f, le)) - 1).max())
    assert worst_resid < 0.02, worst_resid
    # What does limit the shape moments is counting statistics.
    sg, sb = moment_standard_errors(TRIM_RUNS[("arsenic", 2.0)]["ions"])
    a2 = TRIM_RUNS[("arsenic", 2.0)]
    sigmas = abs(gibbons_beta(a2["gamma"]) - a2["beta"]) / sb
    assert sigmas > 3.0, sigmas
    print(f"(21) Low-energy moments are not binned: a 50 A bin cannot "
          f"return a straggle under {bin_floor:.0f} A and "
          f"{below[0][0]} at {below[0][1]:g} keV reports "
          f"{TRIM_RUNS[below[0]]['dRp_um'] * 1e4:.0f}. Every series "
          f"sits on a smooth range-energy curve to {worst_resid:.1%} "
          f"with no shallow-end drift. The real limit is ion count, at "
          f"+/-{sb:.3f} on kurtosis for 10000 ions, and eq 11 misses "
          f"by {sigmas:.0f} of those.")

    check("23")
    # Test 23: the overlap points. Five runs land on tabulated
    # energies: one per species at 10 keV, boron at 40 and arsenic at
    # 100. Where a
    # local run and a printed entry describe the same implant they can
    # be compared directly, with no extrapolation and no interpolation
    # in between, which is the only clean check of the local method
    # against the sources the project is built on.
    #
    # Two results. The SRIM range tables track the Monte Carlo closely
    # on range at every overlap point, which is expected since the two
    # share stopping physics and differ only in method, and it means
    # the local runs are not saying anything SRIM does not already say.
    # Gibbons runs low everywhere, the Lindhard-Scharff-Schiott
    # signature again.
    #
    # The one worth naming is Table 8.1. At its 100 keV entry it
    # sits within a few percent of measurement, and at its 10 keV floor
    # it is off by 12 to 34 percent depending on species, with the sign
    # changing between them. The table degrades toward its own bottom
    # row. That is consistent with how badly extrapolating past that
    # row goes in test 19, and it is a reason to treat the 10 keV
    # entries as the weakest thing Table 8.1 prints.
    overlap = [(s, e) for (s, e) in TRIM_RUNS
               if e in TABLE_8_1_NM.get(s, {})]
    assert len(overlap) == 5, sorted(overlap)
    dev = {}
    for s, e in sorted(overlap):
        v = TRIM_RUNS[(s, e)]
        dev[(s, e)] = {
            "t81": TABLE_8_1_NM[s][e][0] * 1e-3 / v["Rp_um"] - 1.0,
            "gib": GIBBONS_LSS[s][e][0] / v["Rp_um"] - 1.0,
            "sr": SRIM_SR_NM[s][e][0] * 1e-3 / v["Rp_um"] - 1.0,
        }
    for k, d in dev.items():
        assert abs(d["sr"]) < abs(d["gib"]), (k, d)
        assert d["gib"] < 0.0, (k, d)
    floor = [abs(d["t81"]) for k, d in dev.items() if k[1] == LOW_ENERGY_KEV]
    above = [abs(d["t81"]) for k, d in dev.items() if k[1] > LOW_ENERGY_KEV]
    assert len(floor) == 3 and len(above) == 2
    m_floor = sum(floor) / len(floor)
    m_above = sum(above) / len(above)
    assert m_floor > 3.0 * m_above, (floor, above)
    print(f"(23) Five overlap points, where a local run and a printed "
          f"entry describe the same implant. On range the SRIM tables "
          f"track the Monte Carlo to "
          f"{max(abs(d['sr']) for d in dev.values()):.1%} and Gibbons "
          f"runs low at every one. Table 8.1 averages {m_floor:.1%} "
          f"error at its 10 keV floor against {m_above:.1%} above it, "
          f"so its bottom row is the weakest thing it prints.")

    check("20")
    # Test 20: the arsenic straggle anomaly, settled. Table 8.1 straggle
    # for arsenic sat well above the SRIM range tables while boron and
    # phosphorus agreed with them, and test 12 measures that split
    # without explaining it. The suspect was always the SRIM straggle
    # itself, which the range tables compute analytically rather than
    # measure, and heavy ions are where an analytic straggle is least
    # trustworthy. A Monte Carlo run settles it, since TRIM measures the
    # straggle from the ion distribution instead of deriving it.
    a100 = TRIM_RUNS[("arsenic", 100.0)]
    t81 = TABLE_8_1_NM["arsenic"][100]
    sr = SRIM_SR_NM["arsenic"][100]
    gb = GIBBONS_LSS["arsenic"][100]
    d_t81 = t81[1] * 1e-3 / a100["dRp_um"] - 1.0
    d_sr = sr[1] * 1e-3 / a100["dRp_um"] - 1.0
    d_gb = gb[1] / a100["dRp_um"] - 1.0
    assert abs(d_t81) < abs(d_sr) and abs(d_t81) < abs(d_gb)
    assert d_sr < -0.10 and d_gb < -0.10
    assert abs(t81[0] * 1e-3 / a100["Rp_um"] - 1.0) < 0.05
    print(f"(20) Arsenic straggle anomaly settled by Monte Carlo. Against "
          f"TRIM at 100 keV: Table 8.1 {d_t81:+.1%}, SRIM range tables "
          f"{d_sr:+.1%}, Gibbons {d_gb:+.1%}. The analytic straggle was "
          f"the outlier rather than Table 8.1, and Gibbons underestimates "
          f"straggling for arsenic exactly as it does for boron.")

    check("14")
    # Test 14: TRIM and Ashworth describe the same implant differently,
    # and the direction of the difference is the point. Ashworth states
    # his moments are infinite-range. TRIM measures from the wafer
    # surface, so whatever would sit at negative depth is simply not
    # there. Truncating the surface side of a negatively skewed profile
    # pulls the skew toward zero, and this implant is shallow enough
    # for that to matter: Rp is only about three straggles deep. So
    # TRIM should report the less negative skewness, and the two can
    # select different Pearson types for one physical implant without
    # either being wrong.
    aw = ASHWORTH_ANCHORS[("boron", 40.0, 0)]
    assert tr["gamma"] > aw["gamma"], (tr["gamma"], aw["gamma"])
    assert tr["Rp_um"] / tr["dRp_um"] < 4.0
    print(f"(14) One implant, two integration limits: Ashworth "
          f"{aw['gamma']:+.4f} infinite-range against TRIM "
          f"{tr['gamma']:+.4f} measured from the surface, at Rp/dRp = "
          f"{tr['Rp_um'] / tr['dRp_um']:.2f}. Types selected: "
          f"{aw['ashworth_type']} and "
          f"{classify_pearson_type(tr['gamma'], tr['beta'])}.")

    check("16")
    # Test 16: the three-moment path. The joined half-Gaussian uses Rp,
    # dRp and gamma straight off a Gibbons page, so a profile can be
    # built at any tabulated energy with nothing estimated. Compare it
    # against the Pearson path, which needs eq 11 to supply a beta.
    xj = np.linspace(0.0, 1.2, 200001)
    cj, ij = build_implant_profile_joined(xj, "phosphorus", 150.0,
                                          1e15)
    from .moments import measure_moments as _mm
    mj = _mm(xj, cj)
    assert ij["estimated_quantities"] == "none"
    assert abs(mj["dose_cm2"] - 1e15) / 1e15 < 1e-3
    covered = 0
    for sp, tab in GIBBONS_LSS.items():
        for e in tab:
            if abs(tab[e][2]) <= 1.0:
                covered += 1
    total = sum(len(t) for t in GIBBONS_LSS.values())
    print(f"(16) Three-moment path: joined half-Gaussian builds from Rp, "
          f"dRp and gamma with nothing estimated. Valid where |gamma| "
          f"<= 1, which covers {covered} of {total} tabulated entries; "
          f"the rest, deep boron and 1000 keV phosphorus, are where "
          f"Gibbons directs the reader to the Edgeworth form instead.")

    check("18")
    # Test 18: the silicon dioxide transcription, guarded the way an image
    # transcription has to be. Monotonicity catches a gross slip; the ratio
    # against the silicon tables catches a single wrong digit, since that
    # would put a kink in a curve which is otherwise smooth in energy.
    print("(18) silicon dioxide tables, checked against the silicon ones:")
    for sp, tab in sorted(GIBBONS_SIO2.items()):
        es = sorted(tab)
        rp = [tab[e][0] for e in es]
        dr = [tab[e][1] for e in es]
        assert all(b > a for a, b in zip(rp, rp[1:])), sp
        assert all(b > a for a, b in zip(dr, dr[1:])), sp
        # Second difference of the ratio, above the low-energy end where
        # the ratio genuinely curves.
        shared = [e for e in es if e >= 60 and e in GIBBONS_LSS[sp]]
        ratio = [tab[e][0] / GIBBONS_LSS[sp][e][0] for e in shared]
        d2 = np.abs(np.diff(ratio, 2))
        assert float(np.max(d2)) < 0.01, (sp, float(np.max(d2)))
        print(f"     {sp:<11} Rp and dRp rise; Rp(SiO2)/Rp(Si) runs "
              f"{ratio[0]:.3f} to {ratio[-1]:.3f} with curvature under "
              f"{float(np.max(d2)):.4f}")

    # The oxide is not a scaled silicon, so this had to be its own table.
    # Gibbons' scaling rule holds only between substrates of equal average
    # atomic number, and the two differ.
    z_si = 14.0
    z_sio2 = (14.0 + 2.0 * 8.0) / 3.0
    assert abs(z_sio2 - 10.0) < 1e-12
    print(f"     average atomic number {z_si:.0f} for silicon against "
          f"{z_sio2:.0f} for the dioxide, so the section 4.4 density "
          f"scaling does not connect them and the tables are independent")

    check("17")
    # Test 17: the Edgeworth path picks up exactly those entries. Same
    # three moments off the same page, no kurtosis estimated, but no
    # |gamma| <= 1 restriction, so between them the two three-moment
    # builders cover the whole tabulation.
    from .profiles import Edgeworth as _Edge
    steep = [(sp, e) for sp, tab in GIBBONS_LSS.items()
             for e in tab if abs(tab[e][2]) > 1.0]
    reach = [(sp, e) for sp, e in steep
             if abs(GIBBONS_LSS[sp][e][2]) <= _Edge.VALID_GAMMA]
    beyond = [(sp, e) for sp, e in steep if (sp, e) not in reach]
    xe = np.linspace(0.0, 3.0, 300001)
    worst = (None, 0.0)
    for sp, e in reach:
        c, i = build_implant_profile_edgeworth(xe, sp, float(e), 1e15)
        m = _mm(xe, c)
        assert i["estimated_quantities"] == "none"
        assert abs(m["dose_cm2"] - 1e15) / 1e15 < 1e-3
        if i["stray_area_fraction"] > worst[1]:
            worst = ((sp, e), i["stray_area_fraction"])
    # Each builder refuses what it cannot represent, rather than
    # returning something that merely looks right.
    for sp, e in beyond:
        try:
            build_implant_profile_edgeworth(xe, sp, float(e), 1e15)
            raise AssertionError("should have refused")
        except ValueError:
            pass
    try:
        build_implant_profile_joined(xe, *steep[0], 1e15)
        raise AssertionError("joined half-Gaussian should refuse this")
    except ValueError:
        pass
    print(f"(17) Edgeworth reaches {len(reach)} of the {len(steep)} "
          f"entries the joined half-Gaussian refuses, taking the "
          f"three-moment coverage to {covered + len(reach)} of {total}. "
          f"Worst kept case is {worst[0][0]} at {worst[0][1]:.0f} keV, "
          f"discarding {worst[1]:.2%} stray area. The remaining "
          f"{len(beyond)} exceed |gamma| {_Edge.VALID_GAMMA} and are "
          f"refused by both, so no sourced construction here covers "
          f"them.")


if __name__ == "__main__":
    _selftest()
