"""
diffusivity.py

Dopant diffusion coefficients in silicon. Integrated Circuit
Fabrication (ICF) chapter 7.

  Eq 7.46    Arrhenius form, D = D(0) exp(-D(E) / kT).
  Eq 7.43    N-type, D = D0 + Dminus (n/ni) + Ddoubleminus (n/ni)^2.
  Eq 7.44    P-type, D = D0 + Dplus (p/ni).
  Eq 7.45    Intrinsic limit, p = n = ni: the components just add.
  Table 7.3  Component prefactors and activation energies.
  Table 7.2  Single-Arrhenius intrinsic fits. Used as a cross-check,
             the way the worked example does.

Diffusion runs on charged point defects, so it depends on where the
Fermi level sits, which depends on carrier concentration. That is why
D is a function of doping, not of temperature alone. Athena calls the
same idea the Fermi model, section 3.1.2.

Intrinsic carrier concentration. Chapters 7 and 8 print ni at exactly
one temperature, 7.14e18 cm^-3 at 1000 C, and give no formula. The
formula here is the Athena eq 3-7 form,

    ni = NI.0 exp(-NI.E / kT) T^NI.POW

evaluated with Morin and Maita constants, which fit that same form.
It extrapolates past the range Morin and Maita state. See
ni_intrinsic and PROVENANCE.md before relying on it.

Carrier concentration. Two rules are carried on purpose. The worked example's
example treats doping above ni as fully ionized and below ni as
intrinsic; example_carrier_ratio is exactly that, kept because
reproducing the printed answer is what verifies this module. Exact
charge neutrality, Athena eq 3-6, is carrier_concentration. The two
agree away from ni and differ by 62 percent right at n = ni.

Temperature convention (milestone I2). Constants come from constants.py
through adapters.py. The default mode `exact` uses T + 273.15 and
k_B = 8.617333262e-5 eV/K. The mode `book_examples` uses the book's own
arithmetic, T + 273 and 8.617e-5, and is used only by checks that
reproduce a printed example; they allow 2.5 percent (D-4, D-12).

Units: Celsius at the interfaces, D in cm^2/s, concentrations cm^-3.
"""

from __future__ import annotations

import math
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

from . import constants
from .adapters import celsius_to_kelvin, kt_ev
from .refusals import check_positive

NI_1000C = 7.14e18         # ni at 1000 C, cm^-3 (ICF worked example under Table 7.3, PDF p333)

# Named diffusivity parameter sets (milestone I3, specs/I3_diffusivity_sets.md). Each set comes from one
# source and is never combined with another; a call names exactly one set, default `icf`. Each entry is
# (prefactor cm^2/s, activation energy eV). Keys: D0 neutral, Dp singly positive, Dm singly negative, Dmm
# doubly negative; Dint an intrinsic total with no charge-state split (Haddara). Absent terms are absent.
# dopant_type names which carrier the charged terms follow (eqs 7.43 and 7.44). Sources and status words:
# PROVENANCE.md, "diffusivity.py".


class DiffusivitySetError(ValueError):
    """Unknown set, species absent from a set, temperature outside a set's range, or intrinsic-only set."""


@dataclass(frozen=True)
class DiffusivitySet:
    """One source's diffusivity terms. Frozen, with read-only tables."""

    name: str
    source: str
    components: Mapping[str, Mapping[str, tuple[float, float]]]
    temp_range_c: Mapping[str, tuple[float, float]]  # species -> (low, high) C; absent: no stated range
    intrinsic_only: bool = False


def _freeze(table):
    return MappingProxyType({sp: MappingProxyType(dict(terms)) for sp, terms in table.items()})


# icf: Table 7.3, transcribed verbatim (plummer2023icf p.333).
ICF_TABLE_7_3 = {
    "silicon":    {"D0": (560.0, 4.76)},
    "boron":      {"D0": (0.05, 3.5),  "Dp": (0.95, 3.5)},
    "indium":     {"D0": (0.6, 3.5),   "Dp": (0.6, 3.5)},
    "arsenic":    {"D0": (0.011, 3.44), "Dm": (31.0, 4.15)},
    "antimony":   {"D0": (0.214, 3.65), "Dm": (15.0, 4.08)},
    "phosphorus": {"D0": (3.85, 3.66), "Dm": (4.44, 4.0),
                   "Dmm": (44.2, 4.37)},
}

# fair1981: B Table 7.2, As, P and Sb Table 7.3 (fair1981_ch7 PDF p.28, p.30); P and Sb are the same numbers
# ICF Table 7.3 prints (Vol I ch03 tab:imp:dsets calls them "as icf"). Three-term P, B D+ 0.76 (C-05); As 0.066 / 12.0 (C-27).
FAIR1981_TERMS = {
    "boron":      {"D0": (0.037, 3.46), "Dp": (0.76, 3.46)},
    "arsenic":    {"D0": (0.066, 3.44), "Dm": (12.0, 4.05)},
    "antimony":   {"D0": (0.214, 3.65), "Dm": (15.0, 4.08)},
    "phosphorus": {"D0": (3.85, 3.66), "Dm": (4.44, 4.0),
                   "Dmm": (44.2, 4.37)},
}

# fahey1989_suprem: Table IV (fahey1989 PDF p.88), every term as printed. P D0 3.84 (D-2, C-45); the other
# P terms and Sb equal Fair's.
FAHEY1989_SUPREM_TERMS = {
    "boron":      {"D0": (0.278, 3.40), "Dp": (0.23, 3.40)},
    "arsenic":    {"D0": (8.0, 4.05),   "Dm": (12.8, 4.05)},
    "antimony":   {"D0": (0.214, 3.65), "Dm": (15.0, 4.08)},
    "phosphorus": {"D0": (3.84, 3.66), "Dm": (4.44, 4.0),
                   "Dmm": (44.2, 4.37)},
}

# haddara2000: boron eq 4 only, intrinsic, 850-1000 C (D-7, D-13); the P low-T fit is not exposed.
HADDARA2000_TERMS = {"boron": {"Dint": (7.87, 3.75)}}
HADDARA2000_BORON_RANGE_C = (850.0, 1000.0)

DIFFUSIVITY_SETS = MappingProxyType({
    "icf": DiffusivitySet("icf", "plummer2023icf Table 7.3 p.333", _freeze(ICF_TABLE_7_3),
                          MappingProxyType({})),
    "fair1981": DiffusivitySet("fair1981", "fair1981_ch7 Tables 7.2 and 7.3", _freeze(FAIR1981_TERMS),
                               MappingProxyType({})),
    "fahey1989_suprem": DiffusivitySet("fahey1989_suprem", "fahey1989 Table IV",
                                       _freeze(FAHEY1989_SUPREM_TERMS), MappingProxyType({})),
    "haddara2000": DiffusivitySet("haddara2000", "haddara2000 eq 4 p.1978", _freeze(HADDARA2000_TERMS),
                                  MappingProxyType({"boron": HADDARA2000_BORON_RANGE_C}),
                                  intrinsic_only=True),
})
DEFAULT_DIFFUSIVITY_SET = "icf"

# The icf table under its legacy name, still imported by extrinsic.py and predep.py.
TABLE_7_3 = DIFFUSIVITY_SETS["icf"].components

DOPANT_TYPE = {"boron": "p", "indium": "p",
               "arsenic": "n", "antimony": "n", "phosphorus": "n"}

# Table 7.2, the single-Arrhenius fits to intrinsic diffusivity. Kept
# for cross-checks against the component sums, mirroring the sanity
# check the book runs in its own example. Not a diffusivity set.
TABLE_7_2 = {
    "silicon": (560.0, 4.76),
    "boron": (1.0, 3.5),
    "indium": (1.2, 3.5),
    "arsenic": (9.17, 3.99),
    "antimony": (4.58, 3.88),
    "phosphorus": (4.70, 3.68),
}


def get_set(name=DEFAULT_DIFFUSIVITY_SET):
    """The registered set of that name. Only one name per call: sets are never combined."""
    if not isinstance(name, str):
        raise TypeError(f"a diffusivity set is named by one string ({', '.join(DIFFUSIVITY_SETS)}); "
                        f"got {type(name).__name__}: terms from two sets are never combined")
    if name not in DIFFUSIVITY_SETS:
        raise DiffusivitySetError(f"unknown diffusivity set {name!r}; accepted: {', '.join(DIFFUSIVITY_SETS)}")
    return DIFFUSIVITY_SETS[name]


def set_banner(name=DEFAULT_DIFFUSIVITY_SET):
    """One line naming the diffusivity set and its source, printed with every run's output."""
    s = get_set(name)
    return f"diffusivity set: {s.name} ({s.source})"


def _terms(species, temp_c, set):
    """The species' terms in one set, after the set's refusals (species absent, temperature range)."""
    s = get_set(set)
    sp = species.lower()
    if sp not in s.components:
        raise DiffusivitySetError(f"{sp} is not in diffusivity set {s.name!r} ({s.source})")
    if sp in s.temp_range_c:
        low, high = s.temp_range_c[sp]
        if not low <= float(temp_c) <= high:
            raise DiffusivitySetError(f"set {s.name!r} covers {sp} from {low:g} to {high:g} C only; "
                                      f"{float(temp_c):g} C is refused (no extrapolation)")
    return s.components[sp]


def arrhenius(d0_cm2s, ea_ev, temp_c):
    """Eq 7.46: D = D(0) exp(-D(E)/kT); kT from the active constants mode (adapters.kt_ev)."""
    return d0_cm2s * math.exp(-ea_ev / kt_ev(temp_c))

def _component(species, key, temp_c, set=DEFAULT_DIFFUSIVITY_SET):
    """One component of the named set at temperature, or 0 if the source prints none."""
    pair = _terms(species, temp_c, set).get(key)
    return arrhenius(*pair, temp_c) if pair else 0.0

def intrinsic_diffusivity(species, temp_c, set=DEFAULT_DIFFUSIVITY_SET):
    """
    Eq 7.45, the intrinsic limit. With p = n = ni every carrier ratio
    is 1, so the components of the named set just add.
    """
    return sum(arrhenius(*pair, temp_c) for pair in _terms(species, temp_c, set).values())

def lumped_intrinsic(species, temp_c):
    """Table 7.2 single-Arrhenius intrinsic fit, for cross-checks."""
    return arrhenius(*TABLE_7_2[species.lower()], temp_c)

def effective_diffusivity(species, temp_c, carrier_ratio, set=DEFAULT_DIFFUSIVITY_SET):
    """
    Concentration-dependent diffusivity, eqs 7.43 and 7.44, with the
    terms of one named set (default icf).

    carrier_ratio is n/ni for n-type dopants (As, Sb, P) and p/ni for
    p-type (B, In). Caller supplies it. Two rules are available:
    example_carrier_ratio matches the worked example, carrier_ratio is
    exact.

        n-type (eq 7.43): D = D0 + Dm * r + Dmm * r^2
        p-type (eq 7.44): D = D0 + Dp * r

    At carrier_ratio = 1 both reduce to the intrinsic sum, eq 7.45. An
    intrinsic-only set (haddara2000) refuses any other ratio (D-13).
    """
    r = check_positive("carrier_ratio", carrier_ratio)
    sp = species.lower()
    if get_set(set).intrinsic_only:
        if r != 1.0:
            raise DiffusivitySetError(f"set {set!r} is an intrinsic measurement with no charge-state terms; "
                                      f"carrier ratio {r:g} is refused (only 1)")
        return intrinsic_diffusivity(sp, temp_c, set)
    d = _component(sp, "D0", temp_c, set)
    if DOPANT_TYPE[sp] == "n":
        d += _component(sp, "Dm", temp_c, set) * r
        d += _component(sp, "Dmm", temp_c, set) * r * r
    else:
        d += _component(sp, "Dp", temp_c, set) * r
    return d

def example_carrier_ratio(doping_cm3, ni_cm3):
    """
    Carrier ratio by the convention the worked example uses: below ni the
    material looks intrinsic and the ratio is 1; above ni it is fully
    ionized and the ratio is doping/ni. The example computes
    1e20 / 7.14e18 exactly this way.

    Kept because reproducing that printed answer is what verifies this
    module. For anything not being checked against a printed number,
    use carrier_ratio, which is exact.
    """
    return max(float(doping_cm3), float(ni_cm3)) / float(ni_cm3)


# Intrinsic carrier concentration and exact charge neutrality.
#
# ICF chapters 7 and 8 print ni at one temperature and give no formula.
# Athena eq 3-7 gives the form,
#
#     ni = NI.0 * exp(-NI.E / kT) * T^NI.POW
#
# and names the three parameters in the MATERIAL statement, section
# 6.35, but keeps their values in material .mod files that were not
# available. The constants below are Morin and Maita's instead. Their
# fit has this same functional form, which is what lets the two be
# joined.

NI_MORIN_MAITA = (3.87e16, 0.605, 1.5)   # NI.0 cm^-3 K^-1.5, NI.E eV, NI.POW


def ni_intrinsic(temp_c, params=NI_MORIN_MAITA):
    """
    Intrinsic carrier concentration, cm^-3. Athena eq 3-7 form with
    Morin and Maita constants.

    An extrapolation, and labelled one. Morin and Maita fit measurements
    below 700 K; the process window here is 1073 to 1473 K. Two things
    argue for using it anyway. Athena applies this same form at process
    temperature for its own diffusion. And it lands within 0.9 percent
    of the one value ICF prints, 7.14e18 at 1000 C, which is inside the
    kelvin-rounding band already carried elsewhere.

    That single anchor is the only check available. Test 8 asserts it.
    """
    ni0, nie, nipow = params
    t_k = celsius_to_kelvin(temp_c)
    return ni0 * math.exp(-nie / kt_ev(temp_c)) * t_k ** nipow


def carrier_concentration(net_doping_cm3, ni_cm3):
    """
    Majority carrier concentration by exact charge neutrality. Athena
    eq 3-6:

        n = (Nd - Na)/2 + sqrt( ((Nd - Na)/2)^2 + ni^2 )

    Replaces nothing. example_carrier_ratio stays for the worked
    example; this is for everything else.

    The two agree far above and far below ni, and differ most right
    where the doping crosses it: 62 percent at exactly n = ni. That
    crossing is the extrinsic transition, so the difference matters
    where the physics does.
    """
    c = float(net_doping_cm3)
    ni = float(ni_cm3)
    return 0.5 * c + math.sqrt((0.5 * c) ** 2 + ni ** 2)


def carrier_ratio(net_doping_cm3, ni_cm3):
    """n/ni by exact charge neutrality. Feeds effective_diffusivity."""
    return carrier_concentration(net_doping_cm3, ni_cm3) / float(ni_cm3)

# Self-tests. Targets are printed numbers wherever one exists.
def _selftest(check=lambda label: None):
    """Legacy numbered self-test; check(label) is called as each numbered check starts."""
    print(constants.banner())  # I2: every run names its constants mode
    print(set_banner())  # I3: and its diffusivity set
    tc = 1000.0

    check("1")
    # Test 1: the two tables agree with each other. For boron and indium
    # both Table 7.3 components share one activation energy, so their sum
    # is itself a single Arrhenius and should equal the Table 7.2 fit
    # exactly. 0.05 + 0.95 = 1.0 for boron, 0.6 + 0.6 = 1.2 for indium.
    for sp in ("boron", "indium"):
        for t in (900.0, 1100.0):
            a = intrinsic_diffusivity(sp, t)
            b = lumped_intrinsic(sp, t)
            assert abs(a - b) / b < 1e-12, (sp, t)
    print("(1) Table 7.3 component sums equal Table 7.2 exactly for B, In")

    # Checks 2-5 reproduce the printed Table 7.3 example: book_examples constants (I2, D-12).
    with constants.mode("book_examples"):
        print(constants.banner())
        check("2")
        # Test 2: the worked example, intrinsic arsenic at 1000 C. Printed
        # 2.67e-16 + 1.17e-15 = 1.43e-15 cm^2/s. Tolerance 2.5 percent for
        # the rounded Boltzmann constant.
        d0 = _component("arsenic", "D0", tc)
        dm = _component("arsenic", "Dm", tc)
        di = intrinsic_diffusivity("arsenic", tc)
        print(f"(2) As intrinsic at 1000 C: {d0:.3g} + {dm:.3g} = {di:.3g} "
              f"(book: 2.67e-16 + 1.17e-15 = 1.43e-15)")
        assert abs(d0 - 2.67e-16) / 2.67e-16 < 0.025
        assert abs(dm - 1.17e-15) / 1.17e-15 < 0.025
        assert abs(di - 1.43e-15) / 1.43e-15 < 0.025

        check("3")
        # Test 3: the cross-check the example itself makes. Table 7.2
        # arsenic at 1000 C, printed 1.48e-15. The two tables should land
        # within a few percent; the printed numbers differ by 3.4 percent.
        d72 = lumped_intrinsic("arsenic", tc)
        print(f"(3) As Table 7.2 fit at 1000 C: {d72:.3g} (book: 1.48e-15); "
              f"7.3 vs 7.2 differ by {abs(di - d72) / d72:.1%}")
        assert abs(d72 - 1.48e-15) / 1.48e-15 < 0.025
        assert abs(di - d72) / d72 < 0.06

        check("4")
        # Test 4: extrinsic case from the same example. Doping 1e20 against
        # ni = 7.14e18 gives ratio 14.0 and a printed 1.66e-14, roughly ten
        # times the intrinsic value.
        r = example_carrier_ratio(1e20, NI_1000C)
        dx = effective_diffusivity("arsenic", tc, r)
        print(f"(4) As at 1e20 doping: ratio {r:.2f}, D = {dx:.3g} "
              f"(book: 1.66e-14, tenfold higher)")
        assert abs(r - 1e20 / 7.14e18) < 1e-9
        assert abs(dx - 1.66e-14) / 1.66e-14 < 0.025
        assert 8.0 < dx / di < 13.0

        check("5")
        # Test 5: below ni the example convention should give the intrinsic value.
        r_low = example_carrier_ratio(1e18, NI_1000C)
        d_low = effective_diffusivity("arsenic", tc, r_low)
        assert r_low == 1.0 and abs(d_low - di) / di < 1e-12
        print("(5) 1e18 doping below ni: ratio 1, D equals intrinsic")

    check("6")
    # Test 6: phosphorus carries the doubly charged term in eq 7.43, so
    # it should enhance faster than a singly charged dopant. At ratio 10
    # that term contributes a factor of 100.
    dp1 = effective_diffusivity("phosphorus", tc, 1.0)
    dp10 = effective_diffusivity("phosphorus", tc, 10.0)
    expected = (_component("phosphorus", "D0", tc)
                + _component("phosphorus", "Dm", tc) * 10.0
                + _component("phosphorus", "Dmm", tc) * 100.0)
    assert abs(dp10 - expected) / expected < 1e-12
    print(f"(6) P at ratio 10: {dp10:.3g}, enhancement {dp10/dp1:.1f}x "
          f"(quadratic term active)")

    check("7")
    # Test 7: ordering at 1000 C against figure 7.14. Top to bottom on
    # the high-temperature side: B and In, then P, then Sb, then As,
    # with silicon self-diffusion lowest.
    vals = {sp: intrinsic_diffusivity(sp, tc)
            for sp in ("boron", "phosphorus", "antimony", "arsenic",
                       "silicon")}
    print("(7) intrinsic D at 1000 C: " +
          ", ".join(f"{s} {v:.2g}" for s, v in vals.items()))
    assert (vals["boron"] > vals["phosphorus"] > vals["antimony"]
            > vals["arsenic"] > vals["silicon"])

    check("8")
    # Test 8: ni(T), Athena eq 3-7 form with Morin and Maita constants.
    # One printed value is the only check that exists, and the fit is
    # extrapolated past the range its authors state, so this anchor is
    # the whole of its validation.
    ni_calc = ni_intrinsic(1000.0)
    err = abs(ni_calc - NI_1000C) / NI_1000C
    print(f"(8) ni(1000 C) computed {ni_calc:.3e} against printed "
          f"{NI_1000C:.3e}, {err:+.1%} off")
    assert err < 0.015
    temps = [800.0, 900.0, 1000.0, 1100.0, 1200.0]
    vals = [ni_intrinsic(t) for t in temps]
    assert all(b > a for a, b in zip(vals, vals[1:]))
    print(f"    ni rises {vals[0]:.2e} to {vals[-1]:.2e} across 800 to "
          f"1200 C, a factor of {vals[-1] / vals[0]:.1f}")

    check("9")
    # Test 9: exact charge neutrality, Athena eq 3-6. Limits should be
    # right in both directions, and it should agree with the example
    # convention wherever the doping is far from ni.
    ni = NI_1000C
    assert abs(carrier_concentration(0.0, ni) - ni) / ni < 1e-12
    assert abs(carrier_ratio(1e21, ni) - 1e21 / ni) / (1e21 / ni) < 1e-3
    far = [carrier_ratio(r * ni, ni) / example_carrier_ratio(r * ni, ni)
           for r in (0.001, 0.01, 1e3, 1e4)]
    assert all(abs(f - 1.0) < 0.02 for f in far), far
    at_ni = carrier_ratio(ni, ni) / example_carrier_ratio(ni, ni)
    print(f"(9) Eq 3-6 limits hold; it matches the worked-example convention to 2% "
          f"far from ni and exceeds it by {(at_ni - 1) * 100:.0f}% at "
          f"exactly n = ni")

    # Check 10 reproduces the printed extrinsic example: book_examples constants (I2, D-12).
    with constants.mode("book_examples"):
        print(constants.banner())
        check("10")
        # Test 10: swapping exact neutrality into the worked example should
        # not push the answer outside the tolerance the example already
        # carries. That is what lets both rules coexist.
        dx_exact = effective_diffusivity("arsenic", tc,
                                         carrier_ratio(1e20, NI_1000C))
        print(f"(10) Worked example with exact neutrality: {dx_exact:.3e} "
              f"against printed 1.66e-14")
        assert abs(dx_exact - 1.66e-14) / 1.66e-14 < 0.025

    print("self-test OK: eqs 7.43-7.46 and Tables 7.2/7.3 reproduce the "
          "book's worked example and figure ordering")


if __name__ == "__main__":
    _selftest()
