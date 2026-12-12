"""
ted.py

Transient enhanced diffusion (TED). Integrated Circuit Fabrication
(ICF) section 8.9.

What happens: implant damage leaves roughly one excess silicon
interstitial per implanted ion, the plus-one model. Those condense
into {311} clusters. While the clusters dissolve they hold the free
interstitial population far above equilibrium, and dopants that
diffuse by pairing with interstitials speed up by that same factor
until the clusters are gone.

  Eq 8.36     Cluster reaction, I plus CIn gives CIn+1.
  Eqs 8.37-40 Growth and shrinkage rates. k_f = 4 pi a d_I (8.38),
              k_r = (d_I / a^2) exp(-E_b / kT) (8.39).
  Eq 8.42     Steady-state interstitial concentration.
  Eq 8.43     Steady-state supersaturation,
              C_max / C_star = [1 / (4 pi a^3 C_I0)] exp(-(E_b - E_F)/kT).
  Eq 8.44     Equilibrium interstitials, C_star = C_I0 exp(-E_F / kT).
  Eq 8.46     TED duration, tau = (4 pi a^3 R_p Q / d_I) exp(E_b / kT).
  Eq 8.47     Same with d_I = d_I0 exp(-E_m / kT) substituted.
  Eq 8.48     Total profile motion,
              (D t)_eff = D_A Q R_p / (f_I D_self C_Si).

Constants come from the section 8.9 example: d_I = 51 exp(-1.8/kT),
C_star = 33e22 exp(-2.96/kT), a = 5.41e-8 / 2 = 2.7e-8 cm, f_I = 0.6
from Table 7.4, D_self = 560 exp(-4.76/kT). E_b = 1.77 eV is fitted on
section 8.9 to the {311} decay data in figure 8.37.

Two results the module reproduces: supersaturation
1.22e-2 exp(1.19/kT), figure 8.38, and for 100 keV phosphorus at
Q = 5e13, tau = 3.08e-15 exp(3.57/kT) seconds, figure 8.40.

The anomaly this module exists to capture: dopant diffusivity in eq
8.48 carries about 3.5 eV of activation while the self-diffusion term
in the denominator carries about 4.8 eV, so total TED motion grows as
temperature falls. A profile can move further in a cold anneal than a
hot one of similar Dt. That is figure 8.35, and it is why anneals are
fast and hot.

Two limitations, both stated in the source.

  Amorphization. R_p in eq 8.46 assumes a dose below the amorphization
  threshold. Above it, solid phase epitaxy repairs the amorphous layer
  and only the region beneath stores {311} damage, so the SPE depth is
  the right distance instead. Note under eq 8.47. The depth argument
  below exists for that case.

  Boron. The {311} picture is validated for As, P and Si damage. High
  concentration boron forms boron-interstitial complexes with higher
  binding energy: fewer {311} defects but a longer transient.
  The framework still holds, but boron durations from eq 8.47 should
  be read as a lower bound.

Named TED sets (milestone I7, specs/I7_ted.md; C-29). `icf` is the
default and the only set that can be evaluated: eq 8.43 with the section
8.9 constants, S = 1.22e-2 exp(+1.19 eV / kT), and eq 8.47 with
E_b + E_m = 3.57 eV. `stolk1997_E311` is the sensitivity set: Stolk et al.
eq 16 has the same form with E_311 = E_f - E_b = 3.18 - 1.8 = 1.38 eV and
the same E_evap = E_b + E_m = 3.57 eV (stolk1997 p.6047), but its
prefactor 1/(4 pi alpha Gamma) needs Gamma = exp(S_f / k), which no
source held here prints, so evaluating it is refused rather than
borrowing the ICF prefactor. Stolk's 3.8 +/- 0.2 eV is the measured
activation of the {311} dissolution time, a different quantity; no set
may pair it with an S energy. Sets are selected by registered name only.

Units: Celsius for temperature, cm for length at this interface (R_p
arrives from range_tables in um, converted by the caller or the helper
below), dose cm^-2, D in cm^2/s, times in seconds.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from types import MappingProxyType

from . import constants
from .adapters import kt_ev
from .diffusivity import arrhenius, intrinsic_diffusivity
from .refusals import check_nonnegative, check_positive

# Constants from the section 8.9 example, transcribed as printed.
E_B_EV = 1.77            # Binding energy of I to a {311} cluster
A_CM = 2.7e-8            # Encounter distance, half the lattice constant
D_I0_CM2S = 51.0         # Interstitial diffusivity prefactor
E_M_EV = 1.8             # Interstitial migration energy
C_I0_CM3 = 33.0e22       # Equilibrium interstitial prefactor
E_F_EV = 2.96            # Interstitial formation energy
F_I_SELF = 0.6           # Interstitial fraction of self-diffusion, Table 7.4

# Table 7.4, transcribed. The share of each dopant's diffusion
# carried by interstitials, with f_V = 1 - f_I the vacancy share. Eq 7.52
# uses both to turn a point defect perturbation into a diffusivity, which is
# what lets ted_anneal.py handle dopants other than boron.
F_I_TABLE_7_4 = {
    "silicon": 0.6,
    "boron": 1.0,
    "phosphorus": 1.0,
    "arsenic": 0.4,
    "antimony": 0.02,
}


def defect_enhanced_diffusivity(species, d_intrinsic, s_interstitial,
                                s_vacancy=1.0):
    """
    Eq 7.52: the diffusivity a dopant shows when the point defect
    populations are pushed away from equilibrium.

        D_eff = D* (f_I C_I/C_I* + f_V C_V/C_V*)

    with f_I from Table 7.4 and f_V = 1 - f_I. Pass the interstitial
    supersaturation as s_interstitial and the vacancy ratio as s_vacancy.

    A dopant that moves only by interstitials, f_I = 1, simply scales with
    the supersaturation, which is the case ted_anneal.py handled before this
    equation was carried. One that moves mostly by vacancies barely responds
    to an interstitial excess directly, and can even slow down if the excess
    depresses the vacancy population; see the s_vacancy discussion in
    ted_anneal.py.
    """
    sp = species.lower()
    if sp not in F_I_TABLE_7_4:
        raise ValueError(f"No Table 7.4 entry for {species!r}. "
                         f"Available: {sorted(F_I_TABLE_7_4)}.")
    f_i = F_I_TABLE_7_4[sp]
    return d_intrinsic * (f_i * s_interstitial + (1.0 - f_i) * s_vacancy)


def retardation_window(species):
    """
    Range of interstitial supersaturation over which a species diffuses
    slower than its intrinsic rate, rather than faster.

    An interstitial excess helps a dopant that moves by interstitials and
    hurts one that moves by vacancies, because eq 7.60 says the excess
    consumes them. Setting eq 7.52 to unity with C_V/C_V* = 1/S gives

        f_I S^2 - S + f_V = 0

    and a species is retarded between the two roots. One root is always
    S = 1: no perturbation, no effect.

    Returns (low, high), or None when the species is enhanced at every
    supersaturation, which is the case whenever f_I is 1.

    What it is for. The window says which processes retard a given dopant
    and which enhance it, from the same equation. Antimony is retarded only
    for 1 < S < 49, so an oxidation, which produces a supersaturation of a
    few to a few tens, slows it down, while the transient of section 8.9,
    which produces several hundred, speeds it up. Boron and phosphorus have
    no window at all.
    """
    f_i = F_I_TABLE_7_4[species.lower()]
    f_v = 1.0 - f_i
    if f_v <= 0.0:
        return None
    disc = 1.0 - 4.0 * f_i * f_v
    if disc <= 0.0:
        return None
    root = math.sqrt(disc)
    return ((1.0 - root) / (2.0 * f_i), (1.0 + root) / (2.0 * f_i))
C_SI_CM3 = 5.0e22        # Silicon atom density

# Printed results of the section 8.9 example (registry ted.icf.S_pre, ted.icf.S_Ea, ted.icf.tau_pre,
# ted.icf.tau_Ea; plummer2023icf p.406 and p.408). Carried for comparison; the code evaluates eqs 8.43
# and 8.47 from the constants above, exactly as before I7.
S_PREFACTOR_PRINTED = 1.22e-2
S_ENERGY_PRINTED_EV = 1.19
TAU_PREFACTOR_PRINTED_S = 3.08e-15     # 100 keV phosphorus, Q = 5e13 cm^-2 (figure 8.40)
TAU_ENERGY_PRINTED_EV = 3.57

# Stolk et al. 1997 (J. Appl. Phys. 81, 6031). E_311 = E_f - E_b = 3.18 - 1.8 eV and
# E_evap = E_b + E_m = 3.57 eV, journal p.6047 (eq 16 and Fig. 29). The 3.8 eV is the measured activation
# of the {311} dissolution time (registry ted.stolk1997.dissolution), a different quantity (C-29).
STOLK1997_E311_EV = 1.38
STOLK1997_E_EVAP_EV = 3.57
STOLK1997_DISSOLUTION_EV = 3.8


class TedSetError(ValueError):
    """Unknown TED set, a set that cannot be evaluated, or a set that mixes quantities (C-29)."""


@dataclass(frozen=True)
class TedSet:
    """
    One named TED parameter set from one source: S = s_prefactor exp(+s_energy_ev / kT) (eq 8.43 form) and
    the duration energy tau_energy_ev = E_b + E_m (eq 8.47 form). s_prefactor None means the source does not
    supply it here and the set cannot be evaluated.
    """
    name: str
    source: str
    s_prefactor: float | None
    s_energy_ev: float
    tau_energy_ev: float
    s_prefactor_printed: float | None = None
    s_energy_printed_ev: float | None = None
    tau_prefactor_printed_s: float | None = None
    tau_energy_printed_ev: float | None = None
    note: str = ""

    def __post_init__(self):
        if self.tau_energy_ev == STOLK1997_DISSOLUTION_EV:
            raise TedSetError(
                f"TED set {self.name!r}: 3.8 eV is Stolk's measured activation of the {{311}} dissolution time, "
                f"a different quantity from the duration energy E_b + E_m; it is never combined with an S "
                f"energy (1.19 or 1.38 eV), C-29")


TED_SETS = MappingProxyType({
    "icf": TedSet(
        name="icf", source="plummer2023icf eqs 8.43, 8.47, section 8.9 example (p.406, p.408)",
        s_prefactor=1.0 / (4.0 * math.pi * A_CM ** 3 * C_I0_CM3), s_energy_ev=E_F_EV - E_B_EV,
        tau_energy_ev=E_B_EV + E_M_EV, s_prefactor_printed=S_PREFACTOR_PRINTED,
        s_energy_printed_ev=S_ENERGY_PRINTED_EV, tau_prefactor_printed_s=TAU_PREFACTOR_PRINTED_S,
        tau_energy_printed_ev=TAU_ENERGY_PRINTED_EV, note="default (C-29)"),
    "stolk1997_E311": TedSet(
        name="stolk1997_E311", source="stolk1997 eq 16, p.6047 (E_311 = 3.18 - 1.8 eV)",
        s_prefactor=None, s_energy_ev=STOLK1997_E311_EV, tau_energy_ev=STOLK1997_E_EVAP_EV,
        note="sensitivity set only (C-29); prefactor 1/(4 pi alpha Gamma) needs Gamma = exp(S_f/k), not held"),
})
DEFAULT_TED_SET = "icf"

# Cowern et al. 1999 (PRL 82, 4460; doi 10.1103/PhysRevLett.82.4460), journal p.4462 (PDF p.3): the fitted
# interstitial transport product D_I C_I* carries Q = 4.52 +/- 0.05 eV, and the large-cluster formation energy is
# E_fc = 0.8 eV (E_diss = 3.7 eV). Opt-in box-model set "cowern1999" for anneal_with_ted (D-50, proposed, off by
# default): S = S0 exp(E_fc / kT), and the "+1" store Q L drains through the surface at D_I C_I* (S - 1) / L, so
# tau = Q L / (D_I C_I* (S - 1)). The two prefactors are FITS, not printed numbers: scripts/research/
# base_ted_models.py fits them to Cowern's Fig. 2 S(t) reads (tcad-plan research/1212/tedS) after converting his
# S, which he measured against Fair's D_B, to this package's D_B (factor 1.23 at 800 C; D-50). It is kept apart
# from TED_SETS because its duration does not have the eq 8.47 form (sets are never combined, D-21).
COWERN1999_DIC_ENERGY_EV = 4.52
COWERN1999_S_ENERGY_EV = 0.8
COWERN1999_S_PREFACTOR_FIT = 0.4364
COWERN1999_DIC_PREFACTOR_FIT_CM1S = 1.679e24
BOX_TED_SETS = ("icf", "cowern1999")


def ted_set(name):
    """The registered TED set of that name. Only a name string selects a set (D-21)."""
    if not isinstance(name, str):
        raise TypeError(f"a TED set is selected by its registered name ({', '.join(TED_SETS)}), "
                        f"not by {type(name).__name__}; sets are never combined")
    if name not in TED_SETS:
        raise TedSetError(f"unknown TED set {name!r}; accepted: {', '.join(TED_SETS)}")
    return TED_SETS[name]


def _kT(temp_c):
    """kT in eV with the active constants mode (adapters.kt_ev; I2)."""
    return kt_ev(temp_c)

def interstitial_diffusivity(temp_c):
    """d_I = 51 exp(-1.8/kT) cm^2/s. From the section 8.9 example."""
    return arrhenius(D_I0_CM2S, E_M_EV, temp_c)

def equilibrium_interstitials(temp_c):
    """C_star = 33e22 exp(-2.96/kT) cm^-3, eq 8.44 with example values."""
    return arrhenius(C_I0_CM3, E_F_EV, temp_c)

def supersaturation(temp_c, set=DEFAULT_TED_SET):  # noqa: A002 (spec name, as diffusivity's set=)
    """
    Steady-state interstitial supersaturation, C_max over C_star.

    set: a registered TED set name (`icf`, default; `stolk1997_E311` is refused until its prefactor has a
    source, C-29). Eq 8.43 with the example constants:

        S = [1 / (4 pi a^3 C_I0)] exp(-(E_b - E_F) / kT)

    E_b - E_F = 1.77 - 2.96 = -1.19 eV, negative, so S rises as
    temperature falls. Prefactor evaluates to 1.22e-2, plotted in
    figure 8.38. The text quotes up to 10,000 at 750 C falling to order
    800 at 1000 C.
    """
    chosen = ted_set(set)
    if chosen.s_prefactor is None:
        raise TedSetError(
            f"TED set {chosen.name!r} ({chosen.source}) cannot be evaluated: its prefactor 1/(4 pi alpha Gamma) "
            f"needs Gamma = exp(S_f/k), which neither the spec nor the registry gives; the ICF prefactor is not "
            f"borrowed (sources never mixed). Open item C-29 / C-12")
    prefactor = 1.0 / (4.0 * math.pi * A_CM ** 3 * C_I0_CM3)
    return prefactor * math.exp(-(E_B_EV - E_F_EV) / _kT(temp_c))

def tau_enhanced_s(temp_c, rp_cm, dose_cm2, depth_cm=None):
    """
    How long the TED steady state lasts. Eq 8.47:

        tau = (4 pi a^3 depth Q / d_I0) exp((E_b + E_m) / kT)

    depth defaults to R_p. Per the note under eq 8.47 that assumes the
    dose is below the amorphization threshold; for an amorphizing
    implant, pass the SPE regrowth depth instead.

    tau is linear in dose, key point 8 of section 8.9.
    """
    check_positive("rp_cm", rp_cm)
    check_nonnegative("dose_cm2", dose_cm2)
    d = rp_cm if depth_cm is None else check_positive("depth_cm", depth_cm)
    prefactor = 4.0 * math.pi * A_CM ** 3 * d * dose_cm2 / D_I0_CM2S
    return prefactor * math.exp((E_B_EV + E_M_EV) / _kT(temp_c))

def cowern1999_supersaturation(temp_c):
    """Plateau supersaturation of the opt-in cowern1999 set, S = S0 exp(0.8 eV / kT) (D-50; S0 is a fit)."""
    return COWERN1999_S_PREFACTOR_FIT * math.exp(COWERN1999_S_ENERGY_EV / _kT(temp_c))

def cowern1999_transport_product(temp_c):
    """D_I C_I* of the opt-in cowern1999 set, A exp(-4.52 eV / kT) in cm^-1 s^-1 (D-50; A is a fit)."""
    return COWERN1999_DIC_PREFACTOR_FIT_CM1S * math.exp(-COWERN1999_DIC_ENERGY_EV / _kT(temp_c))

def cowern1999_tau_s(temp_c, rp_cm, dose_cm2, depth_cm=None):
    """
    Duration of the opt-in cowern1999 box: the store Q depth drains at D_I C_I* (S - 1) / depth, so

        tau = Q depth / (D_I C_I* (S - 1)),   and the TED budget D_A (S - 1) tau = D_A Q depth / D_I C_I*,

    the same mass balance as eq 8.48 with Cowern's D_I C_I* in place of f_I D_self C_Si. Zero when S <= 1.
    """
    check_positive("rp_cm", rp_cm)
    check_nonnegative("dose_cm2", dose_cm2)
    d = rp_cm if depth_cm is None else check_positive("depth_cm", depth_cm)
    s = cowern1999_supersaturation(temp_c)
    if s <= 1.0:
        return 0.0
    return dose_cm2 * d / (cowern1999_transport_product(temp_c) * (s - 1.0))

def ted_dt_cm2(species, temp_c, rp_cm, dose_cm2, depth_cm=None):
    """
    Total diffusion budget from TED. Eq 8.48:

        (D t)_eff = D_A * S * tau = D_A Q depth / (f_I D_self C_Si)

    D_A is the dopant's intrinsic diffusivity from diffusivity.py.

    The closed form on the right is where the anomaly shows: D_A
    carries about 3.5 eV, the self-diffusion denominator about 4.8 eV,
    so the budget grows as temperature falls.
    """
    check_positive("rp_cm", rp_cm)
    check_nonnegative("dose_cm2", dose_cm2)
    d = rp_cm if depth_cm is None else check_positive("depth_cm", depth_cm)
    d_a = intrinsic_diffusivity(species, temp_c)
    d_self = intrinsic_diffusivity("silicon", temp_c)
    return d_a * dose_cm2 * d / (F_I_SELF * d_self * C_SI_CM3)

# Self-tests against the printed example values and figure readings of
# section 8.9.
def _selftest(check=lambda label: None):
    """Legacy numbered self-test; check(label) is called as each numbered check starts."""
    print(constants.banner())  # I2: every run names its constants mode
    from .diffusivity import set_banner
    print(set_banner())  # I3: and its diffusivity set
    from .range_tables import range_statistics

    check("1")
    # Test 1: the supersaturation closed form. Printed prefactor is
    # 1.22e-2 with net exponent +1.19 eV.
    pref = 1.0 / (4.0 * math.pi * A_CM ** 3 * C_I0_CM3)
    print(f"(1) supersaturation prefactor {pref:.3e} (book: 1.22e-2), "
          f"net exponent {E_F_EV - E_B_EV:+.2f} eV (book: +1.19)")
    assert abs(pref - 1.22e-2) / 1.22e-2 < 0.01
    assert abs((E_F_EV - E_B_EV) - 1.19) < 1e-12

    # Check 2 reproduces the section 8.9 text values: book_examples constants (I2, D-12).
    with constants.mode("book_examples"):
        print(constants.banner())
        check("2")
        # Test 2: values against the text and figure 8.38. Text says up to
        # 10,000 at 750 C and order 800 at 1000 C; the formula gives about
        # 8,900 and 630.
        s750, s1000 = supersaturation(750.0), supersaturation(1000.0)
        print(f"(2) S(750 C) = {s750:,.0f} (text: as large as 10,000); "
              f"S(1000 C) = {s1000:,.0f} (text: order 800)")
        assert 7000 < s750 < 12000
        assert 500 < s1000 < 900
        assert supersaturation(600.0) > s750 > supersaturation(900.0) > s1000

    check("3")
    # Test 3: the tau example. 100 keV phosphorus, Q = 5e13, R_p = 127
    # nm from Table 8.1. Printed tau = 3.08e-15 exp(3.57/kT) sec.
    rp_um, _ = range_statistics("phosphorus", 100.0)
    rp_cm = rp_um * 1e-4
    assert abs(rp_um * 1e3 - 127.0) < 1e-9, "Table 8.1 tie-in broke"
    pref_tau = 4.0 * math.pi * A_CM ** 3 * rp_cm * 5e13 / D_I0_CM2S
    print(f"(3) tau prefactor {pref_tau:.3e} (book: 3.08e-15), exponent "
          f"{E_B_EV + E_M_EV:.2f} eV (book: 3.57)")
    assert abs(pref_tau - 3.08e-15) / 3.08e-15 < 0.01
    assert abs((E_B_EV + E_M_EV) - 3.57) < 1e-12

    # Check 4 reproduces the section 8.9 text values: book_examples constants (I2, D-12).
    with constants.mode("book_examples"):
        print(constants.banner())
        check("4")
        # Test 4: tau against figure 8.40. Minutes at 800 C, under a second
        # at 1000 C.
        t800 = tau_enhanced_s(800.0, rp_cm, 5e13)
        t1000 = tau_enhanced_s(1000.0, rp_cm, 5e13)
        print(f"(4) tau(800 C) = {t800:.0f} s (about 3 min); "
              f"tau(1000 C) = {t1000:.2f} s")
        assert 120.0 < t800 < 260.0
        assert 0.3 < t1000 < 0.6

    check("5")
    # Test 5: tau is linear in dose. Key point 8.
    assert abs(tau_enhanced_s(900.0, rp_cm, 1e14)
               / tau_enhanced_s(900.0, rp_cm, 5e13) - 2.0) < 1e-12
    print("(5) tau doubles when the dose doubles")

    check("6")
    # Test 6: the eq 8.48 identity. D_A * S * tau should equal the
    # closed form, up to rounding in the printed constants: 33e22 stands
    # in for 1680e22 / 51 = 32.94e22, 0.2 percent apart.
    for tc in (800.0, 1000.0):
        da = intrinsic_diffusivity("boron", tc)
        via_product = da * supersaturation(tc) * tau_enhanced_s(
            tc, rp_cm, 5e13)
        closed = ted_dt_cm2("boron", tc, rp_cm, 5e13)
        err = abs(via_product - closed) / closed
        assert err < 0.005, err
    print("(6) D_A * S * tau equals the eq 8.48 closed form within the "
          "printed-constant rounding")

    check("7")
    # Test 7: the anomaly itself. Boron carries 3.5 eV against the 4.76
    # eV self-diffusion denominator, so the budget should grow as
    # temperature falls, at a rate set by the 1.26 eV difference.
    b800 = ted_dt_cm2("boron", 800.0, rp_cm, 5e13)
    b1000 = ted_dt_cm2("boron", 1000.0, rp_cm, 5e13)
    expected = math.exp(1.26 * (1.0 / _kT(800.0) - 1.0 / _kT(1000.0)))
    print(f"(7) TED budget grows cold: Dt(800)/Dt(1000) = "
          f"{b800 / b1000:.1f} (net 1.26 eV predicts {expected:.1f})")
    assert b800 > b1000
    assert abs(b800 / b1000 - expected) / expected < 0.02

    print("Self-test OK: eqs 8.43, 8.47 and 8.48 reproduce both worked "
          "examples, the figure readings and the temperature anomaly")


if __name__ == "__main__":
    _selftest()
