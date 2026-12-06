"""
profiles.py

Maps four moments to a concentration profile C(x). Inverse of
moments.py; the two check each other by round trip.

Sources.
  Gaussian: Integrated Circuit Fabrication (ICF) eq 8.9 with Dt = 0
    for the as-implanted case. Athena prints the same form as eq
    3-178.
  Pearson: Ashworth, Oven and Mundin (1990), ICF reference [8.7].
    Eq 15 for type IV, eq 12 for type I, eq 17 for type VI, eq 14 for
    type III, eq 13 for type II and eq 16 for type V. The
    coefficients a, b0, b1, b2 are Ashworth eqs 3 and 4, printed
    again as Athena eqs 3-180 to 3-183 and as Ryssel eq 7.
  Joined half-Gaussian: Gibbons, Projected Range Statistics, section
    4.3, eqs 4.3 to 4.6. Three moments, no kurtosis needed.
  Edgeworth: Gibbons section 4.3, eqs 4.7 to 4.11, for skewness past
    the joined half-Gaussian limit.
  Dose scaling: Athena eq 3-191 and SRIM eq 12, C(x) = dose * f(x).

Why not just a Gaussian? Two parameters, always symmetric. Real
implants lean, so they need the four-parameter Pearson family to
carry skewness and kurtosis. The Gaussian stays as a baseline and as
the shallow-diffusion limit.

Scope. Ashworth sorts implants into Pearson types by gamma and beta.
This module builds the three the anchor implants select, IV, I and
VI, plus type III on its own line, type VII, the symmetric case at
gamma 0 with beta above 3, and types II and V, which no implant
carried here selects (milestone I4: completeness, not capability).
Every type has a builder, so none falls back to a Gaussian for want
of one. Moments outside every type region are refused, and so is
type II below the bell-shape floor of eq 10.

Integration limits. Ashworth defines moments from minus to plus
infinity; moments.py measures from 0, the wafer surface. That matters
for the reverse map, not for the builders here. See PROVENANCE.md.

Units: x in um, C in cm^-3, dose in cm^-2, Rp and dRp in um, gamma
and beta dimensionless.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from .refusals import check_nonnegative, check_positive

# Section 1: Gaussian baseline (eq 8.9 with Dt = 0)

def gaussian_profile(x_um, dose_cm2, rp_um, drp_um):
    """
    Two-moment Gaussian implant profile, as implanted.

    Peak concentration is the analytic eq 8.9 value, Q / (sqrt(2 pi)
    dRp), which integrates to the dose over all depth. A shallow
    profile therefore carries slightly less than Q on the wafer grid,
    by whatever the surface truncates. The Pearson builders normalize
    on the grid instead; PROVENANCE.md explains the split. The
    analytic peak is kept because the eq 8.16 masking arithmetic
    depends on it.

    Parameters
    ----------
    x_um     : depth grid, um
    dose_cm2 : dose Q, cm^-2
    rp_um    : projected range Rp, um
    drp_um   : straggle dRp, um
    """
    check_nonnegative("dose_cm2", dose_cm2)
    check_positive("drp_um", drp_um)
    drp_cm = drp_um * 1e-4
    cp = dose_cm2 / (np.sqrt(2.0 * np.pi) * drp_cm)
    return cp * np.exp(-0.5 * ((np.asarray(x_um, float) - rp_um) / drp_um) ** 2)

# Section 2: Pearson builders (Ashworth, Oven and Mundin 1990)

def pearson_iv_coefficients(drp_um, gamma, beta):
    """
    Pearson coefficients a, b0, b1, b2 from the moments.

    Ashworth eqs 3 and 4. Athena eqs 3-180 to 3-183 and Ryssel eq 7 print
    the same expressions, with Athena writing the shared denominator as
    A = 10 beta - 12 gamma^2 - 18. Lengths in um.
    """
    sp = drp_um
    C = 1.0 / (2.0 * (5.0 * beta - 6.0 * gamma ** 2 - 9.0))
    a = -gamma * sp * (beta + 3.0) * C
    b0 = -(sp ** 2) * (4.0 * beta - 3.0 * gamma ** 2) * C
    b1 = a
    b2 = -(2.0 * beta - 3.0 * gamma ** 2 - 6.0) * C
    return a, b0, b1, b2

def beta_type_iv_floor(gamma):
    """
    Minimum kurtosis for Pearson type IV at a given skewness.

    Printed four times independently: Ashworth eq 15 conditions,
    Ashworth type IV criterion, Athena eq 3-188, Ryssel eq 10. All four
    agree exactly.
    """
    g2 = gamma ** 2
    if g2 >= 32.0:
        raise ValueError("Gamma squared is 32 or greater, outside type IV domain.")
    return (39.0 * g2 + 48.0 + 6.0 * (g2 + 4.0) ** 1.5) / (32.0 - g2)

def is_type_iv(gamma, beta):
    """
    True if the moments select Pearson type IV.
    """
    return (0.0 < gamma ** 2 < 32.0) and (beta > beta_type_iv_floor(gamma))


def bell_shape_floor(gamma):
    """
    Lowest kurtosis a bell-shaped Pearson curve can have, Ashworth eq
    10:

        beta > 9[(6 g2 + 5) + (9 g2^3 / 16 + 8 g2^2 + 25(g2 + 1))^1/2]
               / (50 - g2)

    with g2 = gamma^2. Ashworth derives it from eq 9, C lambda < 0,
    the condition for the density to have a maximum rather than a
    minimum or a pole. Only bell-shaped curves describe implants, so
    moments below this line describe no profile worth building
    whatever type they nominally select.

    Returns 1.8 at gamma 0, comfortably under the Gaussian's 3.
    """
    g2 = float(gamma) ** 2
    if g2 >= 50.0:
        raise ValueError("Gamma squared is 50 or greater, outside the "
                         "bell-shaped region entirely.")
    inner = 9.0 * g2 ** 3 / 16.0 + 8.0 * g2 ** 2 + 25.0 * (g2 + 1.0)
    return 9.0 * ((6.0 * g2 + 5.0) + math.sqrt(inner)) / (50.0 - g2)


def is_bell_shaped(gamma, beta):
    """True if the moments describe a bell-shaped curve, Ashworth eq 10."""
    return float(beta) > bell_shape_floor(gamma)

def classify_pearson_type(gamma, beta):
    """
    Pearson type selected by gamma and beta.

    Follows the classification criteria printed in Ashworth. Athena eq
    3-187 gives the same bell-shaped region by a different route.

    For nonzero gamma the criteria order the types by beta at fixed
    gamma, with F standing for beta_type_iv_floor(gamma):

        beta < gamma^2 + 1                     Outside the system.
        gamma^2 + 1 <= beta < 3 + 1.5 gamma^2  Type I.
        beta = 3 + 1.5 gamma^2                 Type III.
        3 + 1.5 gamma^2 < beta < F             Type VI.
        beta = F                               Type V (within T-I4-2,
                                               see on_type_v_curve).
        beta > F                               Type IV.

    The type IV and V lines require gamma squared below 32. For gamma
    of zero: type II over 1 <= beta < 3, the Gaussian at beta = 3, and
    type VII above 3. Type VII is the symmetric limit of type IV
    (b1 = 0), so the type IV builder covers it; the name follows the
    general Pearson system, since Ashworth's criteria stop at the
    types implants select.

    The printed criteria for types I and VI carry two further
    conditions, lambda != 0 and C != infinity, which exclude
    degenerate cases. Ashworth eq 8 defines

        lambda = gamma^2 (beta + 3)^2 (8 beta - 9 gamma^2 - 12)
                 - 4 (4 beta - 3 gamma^2)(5 beta - 6 gamma^2 - 9)^2

    and C is eq 4, infinite on the type XII line
    beta = 1.2 gamma^2 + 1.8. Neither is tested here: both vanish only
    on measure-zero curves that separate types VIII, IX, XI and XII,
    none of which is bell-shaped, so no implant profile reaches them.
    Adding them would extend this classifier from seven types to
    twelve. The returned type is the one the moments select.

    Classifying is not building, but since milestone I4 every type
    named here has a density function in this module (II and V by
    Ashworth eqs 13 and 16).

    Returns one of "I", "II", "III", "IV", "V", "VI", "VII",
    "Gaussian" or "outside".
    """
    g2 = float(gamma) ** 2
    b = float(beta)
    if g2 == 0.0:
        if b == 3.0:
            return "Gaussian"
        if b > 3.0:
            return "VII"
        return "II" if 1.0 <= b < 3.0 else "outside"
    if b < g2 + 1.0:
        return "outside"
    line_iii = 3.0 + 1.5 * g2
    if b < line_iii:
        return "I"
    if b == line_iii:
        return "III"
    if g2 >= 32.0:
        return "VI"
    if on_type_v_curve(gamma, b):
        return "V"
    return "VI" if b < beta_type_iv_floor(gamma) else "IV"


# Relative tolerance for "on the type V curve", applied to the identity
# b1^2 = 4 b0 b2 that defines it (Ashworth eq 16). specs/I4_pearson.md
# Acceptance, open item T-I4-2; design choice D-8.
TYPE_V_REL_TOL = 1e-9


def on_type_v_curve(gamma, beta):
    """
    True if (gamma, beta) lies on the type V curve, within T-I4-2:

        |b1^2 - 4 b0 b2| <= TYPE_V_REL_TOL * max(b1^2, |4 b0 b2|)

    The curve is where the quadratic b0 + b1 y + b2 y^2 has a double
    root, b1^2 = 4 b0 b2 (Ashworth eq 16); in closed form it is
    beta = beta_type_iv_floor(gamma). Testing the identity rather than
    beta == floor lets a point computed on the curve classify as V
    despite rounding. Gamma 0 is excluded: there the curve meets the
    Gaussian point and both sides of the identity vanish.
    """
    g2 = float(gamma) ** 2
    if g2 == 0.0 or g2 >= 32.0:
        return False
    _, b0, b1, b2 = pearson_iv_coefficients(1.0, gamma, beta)
    lhs, rhs = b1 ** 2, 4.0 * b0 * b2
    return abs(lhs - rhs) <= TYPE_V_REL_TOL * max(lhs, abs(rhs))

@dataclass
class PearsonIV:
    """
    Type IV Pearson builder. Ashworth eqs 3, 4 and 15.

    Type IV is the case where the quadratic b0 + b1 y + b2 y^2 has no
    real roots, so the profile decays to zero on both sides without
    ever terminating. Athena eq 3-189 and Ryssel eq 5 print the same
    closed form.
    """
    rp_um: float
    drp_um: float
    gamma: float
    beta: float

    def _shape(self, x_um):
        """
        Unnormalized type IV density on the grid.

        Evaluated in log space, then shifted so the peak is 1. Direct
        evaluation overflows for realistic exponents.
        """
        a, b0, b1, b2 = pearson_iv_coefficients(self.drp_um, self.gamma, self.beta)

        # Positive by definition inside the type IV region.
        disc = 4.0 * b0 * b2 - b1 ** 2
        root = np.sqrt(disc)

        m = -1.0 / (2.0 * b2)
        r = 2.0 * (m - 1.0)

        # Ashworth eq 15 defines A = m r b1 / n. Substituting his own n
        # gives A = -m root, which is negative throughout type IV since
        # b2 < 0 there. This module carries A positive instead, so A is
        # the magnitude, m root, which equals root / (2 |b2|).
        A = root / (2.0 * abs(b2))

        # Eq 15 prints n = -r b1 / sqrt(4 b0 b2 - b1^2). Flipping A also
        # flips n, and the two cancel: u changes sign, and the density
        # -m ln(1 + u^2) - n arctan(u) is unchanged under u and n
        # flipping together. So this is eq 15 as printed, rewritten with
        # A positive, not a departure from it. Athena eq 3-189 and
        # Ryssel eq 5 print the positive-A pairing directly.
        n = r * b1 / root

        y = np.asarray(x_um, float) - self.rp_um
        u = y / A - n / r

        logf = -m * np.log1p(u ** 2) - n * np.arctan(u)
        logf -= logf.max()
        return np.exp(logf)

    def profile(self, x_um, dose_cm2):
        """
        Dose-normalized type IV concentration, cm^-3.
        """
        f = self._shape(x_um)
        area_cm = np.trapezoid(f, x_um) * 1e-4
        return f * (dose_cm2 / area_cm)

def _pearson_roots(drp_um, gamma, beta):
    """
    Real roots of b0 + b1 y + b2 y^2, as the lengths A1 and A2 that
    Ashworth uses in the type I and type VI densities.

    Real roots exist only outside the type IV region, so this raises on
    type IV moments.
    """
    _, b0, b1, b2 = pearson_iv_coefficients(drp_um, gamma, beta)
    disc = (b1 / b2) ** 2 - 4.0 * b0 / b2
    if disc <= 0.0:
        raise ValueError("Denominator has complex roots; moments are "
                         "type IV or V, not a real-root Pearson type.")
    return b0, b1, b2, disc ** 0.5


@dataclass
class PearsonI:
    """
    Type I Pearson builder. Ashworth eq 12:

        f(x) = K (x - Rp + A1)^m1 (A2 + Rp - x)^m2

    Type I terminates on both sides, with support -A1 <= x - Rp <= A2.
    That bounded support is what distinguishes it from type IV. A1, A2,
    m1 and m2 come from the relations printed with eq 12.

    Selected by the arsenic 100 keV 0 degree anchor.
    """
    rp_um: float
    drp_um: float
    gamma: float
    beta: float

    def _shape(self, x_um):
        _, b1, b2, s = _pearson_roots(self.drp_um, self.gamma,
                                      self.beta)
        # Ashworth prints two root pairings and directs the reader to
        # whichever makes A1 and A2 both positive. Try them in turn
        # rather than failing on the first.
        for A1, A2 in ((0.5 * (b1 / b2 + s), -0.5 * (b1 / b2 - s)),
                       (0.5 * (b1 / b2 - s), -0.5 * (b1 / b2 + s))):
            if A1 > 0.0 and A2 > 0.0:
                break
        else:
            raise ValueError("Type I requires A1 and A2 both positive; "
                             "neither printed root pairing gives that.")
        m1 = (A1 + b1) / (b2 * (A1 + A2))
        m2 = (A2 - b1) / (b2 * (A1 + A2))
        y = np.asarray(x_um, float) - self.rp_um
        base1 = y + A1
        base2 = A2 - y
        ok = (base1 > 0.0) & (base2 > 0.0)
        logf = np.full(y.shape, -np.inf)
        logf[ok] = m1 * np.log(base1[ok]) + m2 * np.log(base2[ok])
        if not np.any(np.isfinite(logf)):
            raise ValueError("Type I support falls outside the grid.")
        logf[ok] -= logf[ok].max()
        f = np.zeros_like(y)
        f[ok] = np.exp(logf[ok])
        return f

    def profile(self, x_um, dose_cm2):
        """Dose-normalized type I concentration, cm^-3."""
        f = self._shape(x_um)
        area_cm = np.trapezoid(f, x_um) * 1e-4
        return f * (dose_cm2 / area_cm)


@dataclass
class PearsonVI:
    """
    Type VI Pearson builder. Ashworth eq 17:

        f(x) = K (1 + (x - Rp)/A1)^-q1 (1 + (x - Rp)/A2)^q2

    One bounded side, one power-law tail. A1, A2, q1 and q2 come from
    the relations printed with eq 17.

    Selected by the boron 40 keV 0 degree anchor, and by most of the
    Gibbons table once eq 11 supplies the kurtosis.
    """
    rp_um: float
    drp_um: float
    gamma: float
    beta: float

    def _shape(self, x_um):
        _, b1, b2, s = _pearson_roots(self.drp_um, self.gamma,
                                      self.beta)
        A1 = 0.5 * (b1 / b2 + s)
        A2 = 0.5 * (b1 / b2 - s)
        q1 = -(A1 + b1) / (b2 * (A1 - A2))
        q2 = -(A2 + b1) / (b2 * (A1 - A2))
        y = np.asarray(x_um, float) - self.rp_um
        t1 = 1.0 + y / A1
        t2 = 1.0 + y / A2
        ok = (t1 > 0.0) & (t2 > 0.0)
        logf = np.full(y.shape, -np.inf)
        logf[ok] = -q1 * np.log(t1[ok]) + q2 * np.log(t2[ok])
        if not np.any(np.isfinite(logf)):
            raise ValueError("Type VI support falls outside the grid.")
        logf[ok] -= logf[ok].max()
        f = np.zeros_like(y)
        f[ok] = np.exp(logf[ok])
        return f

    def profile(self, x_um, dose_cm2):
        """Dose-normalized type VI concentration, cm^-3."""
        f = self._shape(x_um)
        area_cm = np.trapezoid(f, x_um) * 1e-4
        return f * (dose_cm2 / area_cm)


@dataclass
class PearsonIII:
    """
    Type III Pearson builder. Ashworth eq 14:

        f(x) = K (1 + (x - Rp)/A)^p exp[-q (x - Rp)]

    with A = b0/b1, q = -1/b1 and p = -(1 + b0/b1^2), valid where
    1 + (x - Rp)/A >= 0.

    Type III is the single line beta = 3 + 1.5 gamma^2, where b2
    vanishes. That matters for more than tidiness: the type IV
    exponent m = -1/(2 b2) diverges there, so the type IV builder
    cannot stand in on the line itself, only near it. This class
    covers the line exactly.
    """
    rp_um: float
    drp_um: float
    gamma: float
    beta: float

    def _shape(self, x_um):
        _, b0, b1, b2 = pearson_iv_coefficients(
            self.drp_um, self.gamma, self.beta)
        if b1 == 0.0:
            raise ValueError("Type III needs a nonzero b1; gamma is 0, "
                             "which is the Gaussian.")
        A = b0 / b1
        q = -1.0 / b1
        p = -(1.0 + b0 / b1 ** 2)
        y = np.asarray(x_um, float) - self.rp_um
        base = 1.0 + y / A
        ok = base > 0.0
        logf = np.full(y.shape, -np.inf)
        logf[ok] = p * np.log(base[ok]) - q * y[ok]
        if not np.any(np.isfinite(logf)):
            raise ValueError("Type III support falls outside the grid.")
        logf[ok] -= logf[ok].max()
        f = np.zeros_like(y)
        f[ok] = np.exp(logf[ok])
        return f

    def profile(self, x_um, dose_cm2):
        """Dose-normalized type III concentration, cm^-3."""
        f = self._shape(x_um)
        area_cm = np.trapezoid(f, x_um) * 1e-4
        return f * (dose_cm2 / area_cm)


@dataclass
class PearsonII:
    """
    Type II Pearson builder. Ashworth eq 13 (read on the page image,
    ashworth1990 PDF p.4):

        f(x) = K (A^2 - (x - Rp)^2)^m        (b1 = 0)

    with A = (-b0/b2)^1/2 and m = 1/(2 b2), support A >= x - Rp >= -A.
    Symmetric, bounded on both sides, kurtosis 1 <= beta < 3 at
    gamma 0. Milestone I4: no implant carried here selects it.

    Only the part above the bell-shape floor of eq 10 (beta > 1.8 at
    gamma 0) is built. Below it m is negative, the density is
    U-shaped with poles at both ends of its support, and Ashworth
    states that only bell-shaped curves describe implants; the
    builder refuses there (D-16). K is fixed by normalising the dose
    on the supplied grid, as for every Pearson builder here.
    """
    rp_um: float
    drp_um: float
    gamma: float
    beta: float

    def _shape(self, x_um):
        if self.gamma != 0.0:
            raise ValueError("Type II needs gamma 0 (b1 = 0, Ashworth eq 13).")
        if not is_bell_shaped(self.gamma, self.beta):
            raise ValueError(
                f"Type II at beta {self.beta} is below the bell-shape floor "
                f"{bell_shape_floor(self.gamma):.3f} of Ashworth eq 10; the "
                f"density is not bell-shaped and describes no implant.")
        _, b0, _, b2 = pearson_iv_coefficients(self.drp_um, self.gamma,
                                               self.beta)
        A = (-b0 / b2) ** 0.5
        m = 1.0 / (2.0 * b2)
        y = np.asarray(x_um, float) - self.rp_um
        base = A ** 2 - y ** 2
        ok = base > 0.0
        logf = np.full(y.shape, -np.inf)
        logf[ok] = m * np.log(base[ok])
        if not np.any(ok):
            raise ValueError("Type II support falls outside the grid.")
        logf[ok] -= logf[ok].max()
        f = np.zeros_like(y)
        f[ok] = np.exp(logf[ok])
        return f

    def profile(self, x_um, dose_cm2):
        """Dose-normalized type II concentration, cm^-3."""
        f = self._shape(x_um)
        area_cm = np.trapezoid(f, x_um) * 1e-4
        return f * (dose_cm2 / area_cm)


@dataclass
class PearsonV:
    """
    Type V Pearson builder. Ashworth eq 16 (read on the page image,
    ashworth1990 PDF p.4):

        f(x) = K (1 + (x - Rp)/A)^-p exp[A (2 - p) / (x - Rp + A)]
                                                     (b1^2 = 4 b0 b2)

    with p = -1/b2 and A = b1/(2 b2), valid where 1 + (x - Rp)/A >= 0.
    The quadratic b0 + b1 y + b2 y^2 has a double root here, so the
    density is bounded on one side, where it falls to zero faster
    than any power, and has a power-law tail on the other. A carries
    the sign of gamma: bounded toward the surface for positive skew,
    toward the bulk for negative.

    Type V is the single curve beta = beta_type_iv_floor(gamma), the
    boundary between types VI and IV; on_type_v_curve decides
    membership (T-I4-2). Milestone I4: no implant carried here
    selects it. K is fixed by normalising the dose on the supplied
    grid.
    """
    rp_um: float
    drp_um: float
    gamma: float
    beta: float

    def _shape(self, x_um):
        if not on_type_v_curve(self.gamma, self.beta):
            raise ValueError("Type V needs b1^2 = 4 b0 b2 (Ashworth eq 16); "
                             "these moments are off the curve.")
        _, _, b1, b2 = pearson_iv_coefficients(self.drp_um, self.gamma,
                                               self.beta)
        p = -1.0 / b2
        A = b1 / (2.0 * b2)
        y = np.asarray(x_um, float) - self.rp_um
        base = 1.0 + y / A
        ok = base > 0.0
        logf = np.full(y.shape, -np.inf)
        logf[ok] = -p * np.log(base[ok]) + A * (2.0 - p) / (y[ok] + A)
        if not np.any(ok):
            raise ValueError("Type V support falls outside the grid.")
        logf[ok] -= logf[ok].max()
        f = np.zeros_like(y)
        f[ok] = np.exp(logf[ok])
        return f

    def profile(self, x_um, dose_cm2):
        """Dose-normalized type V concentration, cm^-3."""
        f = self._shape(x_um)
        area_cm = np.trapezoid(f, x_um) * 1e-4
        return f * (dose_cm2 / area_cm)


@dataclass
class JoinedHalfGaussian:
    """
    Joined half-Gaussian profile. Gibbons, Projected Range Statistics,
    section 4.3, eqs 4.3 to 4.6.

    Two Gaussian halves of different width, joined at a modal depth RM:

        f(x) = 2 / [(s1 + s2) sqrt(2 pi)] exp[-(x - RM)^2 / (2 s1^2)]
                                                        for x >= RM
        f(x) = 2 / [(s1 + s2) sqrt(2 pi)] exp[-(x - RM)^2 / (2 s2^2)]
                                                        for x <  RM

    The point of it: this needs only three moments. Rp, dRp and the
    skewness fix s1, s2 and RM completely, so nothing has to supply a
    kurtosis. On the Gibbons tables, which print exactly those three,
    it builds a skewed profile with no estimated quantity anywhere.
    That is what separates it from the Pearson path, where beta comes
    from the eq 11 fit.

    Gibbons states the validity limit: the construction holds while the
    third central moment stays below the standard deviation, meaning
    |gamma| <= 1. Beyond that he directs the reader to the Edgeworth
    form instead, and build_profile refuses rather than extrapolating.
    """
    rp_um: float
    drp_um: float
    gamma: float

    def sigmas(self):
        """(s1, s2, RM) in um. Eqs 4.4a, 4.5 and 4.6."""
        g = abs(float(self.gamma))
        if g > 1.0:
            raise ValueError(
                f"Joined half-Gaussian is defined for |gamma| <= 1; "
                f"got {self.gamma:+.4f}. Gibbons directs larger "
                f"asymmetries to the Edgeworth distribution.")
        # Eq 4.6b, gamma = 2 d (0.8 - 0.256 d^2) with d = Delta / dRp.
        roots = np.roots([-0.512, 0.0, 1.6, -g])
        real = [r.real for r in roots
                if abs(r.imag) < 1e-9 and -1e-12 <= r.real < 1.4]
        if not real:
            raise ValueError(f"No real solution for gamma {self.gamma}.")
        d = float(min(real))
        sm = math.sqrt(1.0 - 0.44 * d * d)      # eq 4.6a
        s1, s2 = sm + d, sm - d                 # eq 4.5
        if self.gamma < 0.0:
            s1, s2 = s2, s1   # Gibbons: negative ratio swaps the two
        s1 *= self.drp_um
        s2 *= self.drp_um
        # Eq 4.4a. The printed subscript order gives a mode on the
        # wrong side of the mean; this order is the one that makes
        # the construction round-trip its own moments, checked in
        # test 4e. 0.8 is Gibbons' rounding of sqrt(2/pi).
        rm = self.rp_um - 0.8 * (s1 - s2)
        return s1, s2, rm

    def profile(self, x_um, dose_cm2):
        """Dose-normalized joined half-Gaussian, cm^-3."""
        s1, s2, rm = self.sigmas()
        x = np.asarray(x_um, float)
        s = np.where(x >= rm, s1, s2)
        f = (2.0 / ((s1 + s2) * math.sqrt(2.0 * math.pi))
             * np.exp(-((x - rm) ** 2) / (2.0 * s ** 2)))
        area_cm = np.trapezoid(f, x) * 1e-4
        return f * (dose_cm2 / area_cm)


@dataclass
class Edgeworth:
    """
    Edgeworth profile. Gibbons, Projected Range Statistics, section
    4.3, eqs 4.7 to 4.11.

    A Gaussian multiplied by a polynomial in the normalized depth
    x = (depth - Rp) / dRp:

        f(x) = exp(-x^2 / 2) P(x)

        P(x) = 1 + (gamma / 6)(x^3 - 3x)
                 + (5 gamma^2 / 72)(x^4 - 6 x^2 + 3)
                 + (gamma^2 / 72)(x^6 - 15 x^4 + 45 x^2 - 15)

    The two gamma^2 coefficients follow from eq 4.9 once the kurtosis
    relation beta = 3 + (5/3) gamma^2 is adopted, which is what eq
    4.10 prints.

    Why carry it. The joined half-Gaussian is defined only while the
    third central moment stays under the standard deviation, so
    build_profile refuses above |gamma| = 1. Gibbons directs the
    reader here for larger asymmetries, and this is the density he
    directs them to. It covers the deep boron and 1000 keV phosphorus
    entries of the Gibbons tables, which nothing else here reaches.

    Gibbons states the cost plainly: P(x) is a truncated series, so
    it goes negative in the tails and, once |gamma| is large enough,
    turns openly oscillatory. He argues the negative regions carry no
    appreciable area at values met in practice, and that holds, but
    only up to a point.

    Two failures follow, measured here rather than assumed. A second
    maximum appears inside the profile between |gamma| = 1.20 and
    1.22, and a detached lobe breaks off near 1.76 carrying six
    percent of the area. The first is the binding one and sets
    VALID_GAMMA, since an implant at a single energy has a single
    peak, and a shoulder hiding inside a connected profile is no more
    physical than an island beside it. peak_count and
    stray_area_fraction measure the two.

    Sign convention. Gibbons tabulates positive skewness and tells the
    reader to reverse the sign of x when gamma is negative. Using the
    signed gamma directly is the same thing: the polynomial is
    invariant under flipping both, since the gamma term is odd in x
    and the gamma^2 terms are even.
    """
    # Largest skewness at which the series still gives one single
    # peaked profile. Measured rather than printed: a second maximum appears
    # inside the main lobe between 1.20 and 1.22, and a detached third
    # lobe follows near 1.76. The earlier break is the binding one,
    # since an implant at one energy has one peak.
    VALID_GAMMA = 1.20

    rp_um: float
    drp_um: float
    gamma: float

    def within_validity(self):
        """True if the skewness is inside the measured usable range."""
        return abs(float(self.gamma)) <= self.VALID_GAMMA

    def peak_count(self, x_um):
        """
        Number of local maxima in the principal lobe.

        One is a profile. More than one means the truncated series has
        begun to oscillate, and the extra peaks are artifacts of the
        truncation rather than implanted dopant. This is the sharper
        test of the two, and it is what sets VALID_GAMMA: a detached
        lobe is obvious, but an interior shoulder hides inside a
        connected profile and still is not physical.
        """
        f = self.principal_lobe(x_um)
        if f.max() <= 0.0:
            return 0
        d = np.diff(f)
        return int(np.sum((d[:-1] > 0.0) & (d[1:] <= 0.0)
                          & (f[1:-1] > 1e-9 * f.max())))

    def is_unimodal(self, x_um):
        """True if the principal lobe has exactly one maximum."""
        return self.peak_count(x_um) == 1

    def density(self, x_um):
        """
        Normalized density, eq 4.11. Dimensionless, peaking near 1 at
        the range. Values below zero are possible in the tails and are
        returned as computed.
        """
        x = (np.asarray(x_um, float) - self.rp_um) / self.drp_um
        g = float(self.gamma)
        b1 = g * g
        x2 = x * x
        poly = (1.0
                + (g / 6.0) * (x2 * x - 3.0 * x)
                + (5.0 * b1 / 72.0) * (x2 * x2 - 6.0 * x2 + 3.0)
                + (b1 / 72.0) * (x2 * x2 * x2 - 15.0 * x2 * x2
                                 + 45.0 * x2 - 15.0))
        return np.exp(-0.5 * x2) * poly

    def negative_area_fraction(self, x_um):
        """
        Fraction of the total absolute area sitting below zero. The
        number Gibbons asserts is small; measuring it is what makes
        that assertion checkable at a given skewness.
        """
        f = self.density(x_um)
        total = np.trapezoid(np.abs(f), x_um)
        if total <= 0.0:
            return 0.0
        return float(np.trapezoid(np.abs(np.minimum(f, 0.0)), x_um)
                     / total)

    def _lobes(self, x_um):
        """
        Contiguous runs of positive density, as (start, stop) index
        pairs. Clipping an oscillating polynomial at zero leaves
        separated islands, and those are what this finds.
        """
        f = np.maximum(self.density(x_um), 0.0)
        pos = (f > 0.0).view(np.int8)
        edges = np.flatnonzero(np.diff(np.concatenate(([0], pos, [0]))))
        return f, edges.reshape(-1, 2)

    def principal_lobe(self, x_um):
        """
        Density with every lobe but the one carrying the peak set to
        zero.

        Gibbons warns that the truncated polynomial turns oscillatory
        once the skewness is large enough, and clipping then leaves a
        profile in disconnected pieces. Detached islands are an
        artifact of the truncation rather than implanted dopant, so a profile
        keeps only the lobe carrying the peak.
        """
        f, runs = self._lobes(x_um)
        if runs.shape[0] == 0:
            raise ValueError("Edgeworth density has no positive area "
                             "on this grid.")
        best = max(range(runs.shape[0]),
                   key=lambda i: f[runs[i][0]:runs[i][1]].max())
        keep = np.zeros_like(f)
        a, b = runs[best]
        keep[a:b] = f[a:b]
        return keep

    def stray_area_fraction(self, x_um):
        """
        Share of positive area sitting outside the principal lobe.

        The sharper of the two health checks. Below about |gamma| =
        1.7 this stays under one percent, a sliver far out in the
        tail. Past that a third lobe appears and it jumps beyond six
        percent, which is the point where the construction stops
        describing a single implanted profile. See VALID_GAMMA.
        """
        f, _ = self._lobes(x_um)
        total = np.trapezoid(f, x_um)
        if total <= 0.0:
            return 0.0
        return float(1.0 - np.trapezoid(self.principal_lobe(x_um), x_um)
                     / total)

    def profile(self, x_um, dose_cm2):
        """
        Dose-normalized concentration, cm^-3.

        Negative regions and detached lobes are removed before
        normalizing, so the dose is exact, no concentration is
        negative, and the profile is a single connected feature.
        """
        f = self.principal_lobe(x_um)
        area_cm = np.trapezoid(f, x_um) * 1e-4
        if area_cm <= 0.0:
            raise ValueError("Edgeworth density has no positive area "
                             "on this grid.")
        return f * (dose_cm2 / area_cm)


def edgeworth_beta(gamma):
    """
    Kurtosis from skewness, Gibbons section 4.3: beta2 = 3 + (5/3) beta1
    with beta1 = gamma^2, so

        beta = 3 + (5/3) gamma^2

    Printed as the relation adopted for the Edgeworth construction when
    the fourth moment is not known. Gibbons is explicit that it is a
    choice made to give the polynomial desirable behaviour rather than
    a measurement.

    Worth carrying beside gibbons_beta because the two disagree at the
    one point where the answer is known: at gamma = 0 this returns
    exactly 3, a Gaussian, while the eq 11 fit returns 2.8.
    """
    return 3.0 + (5.0 / 3.0) * float(gamma) ** 2


# Section 3: Dispatch

def build_profile(x_um, dose_cm2, rp_um, drp_um, gamma, beta, model="pearson"):
    """
    Build a profile from four moments.

    Dispatches to the Pearson type the moments select. Every type has a
    builder (milestone I4), so no type falls back to a Gaussian for want
    of one. Refused with ValueError: moments outside every type region,
    and type II below the bell-shape floor of Ashworth eq 10 (D-16).
    At gamma 0, beta 3 the moments select the Gaussian itself (Ashworth
    eq 11), built by gaussian_profile (D-17).

    A builder whose bounded support leaves the supplied grid still
    returns a Gaussian, and its model name says so and why (unchanged
    from before I4).

    Returns the concentration array and a dict naming the model used.
    """
    if model == "gaussian":
        return (gaussian_profile(x_um, dose_cm2, rp_um, drp_um),
                {"model": "gaussian"})

    # Type III has its own density, Ashworth eq 14, because b2 vanishes
    # on that line and the type IV exponent -1/(2 b2) diverges with it.
    # Type VII is the b1 = 0 limit of type IV, which eq 15 handles
    # exactly. Types II and V are eqs 13 and 16.
    t = classify_pearson_type(gamma, beta)
    if t == "outside":
        raise ValueError(
            f"Moments gamma {gamma}, beta {beta} lie outside every Pearson "
            f"type region (beta < gamma^2 + 1, or beta < 1 at gamma 0).")
    if t == "Gaussian":
        return (gaussian_profile(x_um, dose_cm2, rp_um, drp_um),
                {"model": "gaussian", "pearson_type": t})
    if t == "II" and not is_bell_shaped(gamma, beta):
        raise ValueError(
            f"Type II at beta {beta} is below the bell-shape floor "
            f"{bell_shape_floor(gamma):.3f} of Ashworth eq 10; only "
            f"bell-shaped curves describe implants.")
    builders = {"IV": PearsonIV, "VII": PearsonIV, "III": PearsonIII,
                "I": PearsonI, "VI": PearsonVI, "II": PearsonII,
                "V": PearsonV}
    try:
        c = builders[t](rp_um, drp_um, gamma, beta).profile(x_um, dose_cm2)
        return c, {"model": f"pearson_{t.lower()}", "pearson_type": t}
    except ValueError as exc:
        # A bounded-support builder can still fail when its support
        # leaves the supplied grid; report that rather than a wrong
        # profile.
        info = {"model": f"gaussian (fallback, type {t} builder: "
                f"{exc})", "pearson_type": t}
        return (gaussian_profile(x_um, dose_cm2, rp_um, drp_um), info)

# Section 4: Self-tests, forward and reverse

def _selftest(check=lambda label: None):
    """Legacy numbered self-test; check(label) is called as each numbered check starts."""
    from .moments import measure_moments

    dose = 1e14

    check("1")
    # Test 1: Gaussian conserves dose.
    x = np.linspace(0.0, 0.8, 40001)
    cg = gaussian_profile(x, dose, 0.40, 0.05)
    q = np.trapezoid(cg, x) * 1e-4
    print(f"(1) Gaussian dose: in {dose:.3e}, back {q:.3e}")
    assert abs(q - dose) / dose < 1e-4

    check("2")
    # Test 2: Gaussian round trip through moments.py.
    mom = measure_moments(x, cg)
    print(f"(2) Gaussian round-trip: Rp {mom['Rp_um']:.4f}, "
          f"dRp {mom['dRp_um']:.4f}, gamma {mom['gamma']:+.4f}, "
          f"beta {mom['beta']:.4f}")
    assert abs(mom["Rp_um"] - 0.40) < 1e-5
    assert abs(mom["dRp_um"] - 0.05) < 1e-5
    assert abs(mom["gamma"]) < 1e-4
    assert abs(mom["beta"] - 3.0) < 1e-3

    check("3")
    # Test 3: type IV floor.
    print(f"(3) Type IV floor checks: gamma=0 yields {beta_type_iv_floor(0.0):.4f}; "
          f"is_type_iv(-0.5, 4.0) yields {is_type_iv(-0.5, 4.0)}")
    assert abs(beta_type_iv_floor(0.0) - 3.0) < 1e-9
    assert is_type_iv(-0.5, 4.0)

    check("3b")
    # Test 3b: walk beta upward at one fixed gamma. The criteria order
    # the types, so each should be selected in turn.
    g = -0.5
    g2, floor = g ** 2, beta_type_iv_floor(g)
    line_iii = 3.0 + 1.5 * g2
    cases = [(g2 + 0.5, "outside"), (g2 + 1.0, "I"),
             (line_iii - 0.01, "I"), (line_iii, "III"),
             (line_iii + 0.01, "VI"), (floor - 0.01, "VI"),
             (floor, "V"), (floor + 0.01, "IV")]
    for b_test, want in cases:
        got = classify_pearson_type(g, b_test)
        assert got == want, (b_test, got, want)
    assert classify_pearson_type(0.0, 3.0) == "Gaussian"
    assert classify_pearson_type(0.0, 2.0) == "II"
    assert classify_pearson_type(0.0, 4.0) == "VII"
    print(f"(3b) classification walks I, III, VI, V, IV in order at "
          f"gamma {g:+.1f}; gamma 0 gives II, the Gaussian, then VII")

    check("4")
    # Test 4: type IV round trip, buried profile.
    rp0, drp0, g0 = 0.40, 0.05, -0.5
    b0_in = beta_type_iv_floor(g0) + 0.6
    p = PearsonIV(rp0, drp0, g0, b0_in)
    cp = p.profile(x, dose)
    mom = measure_moments(x, cp)
    print(f"(4) Pearson IV round-trip with built gamma {g0:+.2f}, beta {b0_in:.3f}:")
    print(f"      Rp    {mom['Rp_um']:.4f}")
    print(f"      dRp   {mom['dRp_um']:.4f}")
    print(f"      gamma {mom['gamma']:+.4f}")
    print(f"      beta  {mom['beta']:.4f}")
    assert abs(mom["Rp_um"] - rp0) < 2e-3
    assert abs(mom["dRp_um"] - drp0) < 2e-3
    assert abs(mom["gamma"] - g0) < 0.05
    assert abs(mom["beta"] - b0_in) < 0.30
    assert abs(mom["dose_cm2"] - dose) / dose < 1e-3

    check("4b")
    # Test 4b: type I round trip. Bounded on both sides, so nothing is
    # lost off either end and the moments come back clean.
    g1 = -0.6
    b1_in = 0.5 * ((g1 ** 2 + 1.0) + (3.0 + 1.5 * g1 ** 2))
    assert classify_pearson_type(g1, b1_in) == "I"
    xf = np.linspace(0.0, 0.8, 200001)
    c1 = PearsonI(0.40, 0.05, g1, b1_in).profile(xf, dose)
    m1 = measure_moments(xf, c1)
    width = float(xf[c1 > 0][-1] - xf[c1 > 0][0])
    print(f"(4b) Pearson I round-trip, gamma {g1:+.2f}, beta {b1_in:.3f}: "
          f"recovered gamma {m1['gamma']:+.4f}, beta {m1['beta']:.4f}, "
          f"bounded support {width:.3f} um")
    assert abs(m1["gamma"] - g1) < 0.02
    assert abs(m1["beta"] - b1_in) < 0.02
    assert abs(m1["dose_cm2"] - dose) / dose < 1e-3

    check("4c")
    # Test 4c: type VI round trip. One power-law tail, so bury it deep
    # enough that the tail dies before reaching the surface. Otherwise
    # the measurement clips it and the moments do not come back.
    g6 = -0.85
    floor6 = beta_type_iv_floor(g6)
    b6_in = 0.5 * ((3.0 + 1.5 * g6 ** 2) + floor6)
    assert classify_pearson_type(g6, b6_in) == "VI"
    xd = np.linspace(0.0, 2.4, 400001)
    c6 = PearsonVI(0.80, 0.05, g6, b6_in).profile(xd, dose)
    m6 = measure_moments(xd, c6)
    print(f"(4c) Pearson VI round-trip, gamma {g6:+.2f}, beta {b6_in:.3f}: "
          f"recovered gamma {m6['gamma']:+.4f}, beta {m6['beta']:.4f}")
    assert abs(m6["gamma"] - g6) < 0.02
    assert abs(m6["beta"] - b6_in) < 0.05
    assert abs(m6["dose_cm2"] - dose) / dose < 1e-3

    check("4d")
    # Test 4d: both zero-degree anchors build through their published
    # types instead of falling back.
    #
    # Arsenic is type I and round-trips on the wafer grid. Boron is type
    # VI and shallow, so the surface clips its tail and the measured
    # moments shift, which is the integration-limit problem noted in the
    # header. So the check there is only that it dispatches to type VI.
    from .range_tables import ASHWORTH_ANCHORS
    ar = ASHWORTH_ANCHORS[("arsenic", 100.0, 0)]
    xa = np.linspace(0.0, ar["Rp_um"] + 16 * ar["dRp_um"], 200001)
    ca, ia = build_profile(xa, dose, ar["Rp_um"], ar["dRp_um"],
                           ar["gamma"], ar["beta"])
    ma = measure_moments(xa, ca)
    assert ia["model"] == "pearson_i", ia
    assert abs(ma["gamma"] - ar["gamma"]) < 0.02
    assert abs(ma["beta"] - ar["beta"]) < 0.02
    bo = ASHWORTH_ANCHORS[("boron", 40.0, 0)]
    xb = np.linspace(0.0, bo["Rp_um"] + 16 * bo["dRp_um"], 200001)
    _, ib = build_profile(xb, dose, bo["Rp_um"], bo["dRp_um"],
                          bo["gamma"], bo["beta"])
    assert ib["model"] == "pearson_vi", ib
    print("(4d) Both zero-degree anchors build through their Ashworth "
          "types: arsenic type I round-trips, boron type VI dispatches")

    check("4e")
    # Test 4e: the joined half-Gaussian, Gibbons eqs 4.3 to 4.6. Two
    # checks. First it must reproduce Gibbons Table 4.2, which prints
    # s1/dRp and s2/dRp against the third-moment ratio. Second it must
    # round-trip all three of its own moments on a buried profile.
    #
    # The gamma = 0 case matters most: the construction collapses to a
    # single Gaussian and returns beta exactly 3, which is the answer
    # the eq 11 fit cannot give.
    table_4_2 = {0.0: (1.000, 1.000), 0.1: (1.062, 0.936),
                 0.2: (1.123, 0.871), 0.3: (1.182, 0.802),
                 0.4: (1.241, 0.729), 0.5: (1.301, 0.653),
                 0.6: (1.360, 0.570), 0.7: (1.422, 0.478),
                 0.8: (1.486, 0.374), 0.9: (1.554, 0.248),
                 1.0: (1.633, 0.081)}
    for g_t, (p1, p2) in sorted(table_4_2.items()):
        s1, s2, _ = JoinedHalfGaussian(0.8, 1.0, g_t).sigmas()
        assert abs(s1 - p1) < 0.006 and abs(s2 - p2) < 0.006, (g_t, s1, s2)
    print(f"(4e) Joined half-Gaussian reproduces Gibbons Table 4.2 at "
          f"{len(table_4_2)} tabulated ratios, to better than 0.006")

    for g_t in (0.0, 0.2, -0.3530, 0.5, -0.7, 0.9):
        xj = np.linspace(0.0, 2.0, 400001)
        cj = JoinedHalfGaussian(0.80, 0.05, g_t).profile(xj, dose)
        mj = measure_moments(xj, cj)
        assert abs(mj["Rp_um"] - 0.80) < 5e-4, (g_t, mj["Rp_um"])
        assert abs(mj["dRp_um"] - 0.05) < 5e-4, (g_t, mj["dRp_um"])
        assert abs(mj["gamma"] - g_t) < 0.025, (g_t, mj["gamma"])
        assert abs(mj["dose_cm2"] - dose) / dose < 1e-3
    m0 = measure_moments(
        np.linspace(0.0, 2.0, 400001),
        JoinedHalfGaussian(0.80, 0.05, 0.0).profile(
            np.linspace(0.0, 2.0, 400001), dose))
    assert abs(m0["beta"] - 3.0) < 1e-3
    print(f"(4e) Round-trips Rp, dRp and gamma across the skew range "
          f"using three moments only, and returns beta {m0['beta']:.4f} "
          f"at gamma 0, where the eq 11 fit gives 2.800")

    check("4f")
    # Test 4f: the two printed kurtosis relations disagree, and the
    # disagreement is largest exactly where the answer is known. Gibbons
    # adopts beta = 3 + (5/3) gamma^2 for the Edgeworth construction,
    # which is Gaussian-consistent at gamma = 0. The eq 11 fit returns
    # 2.8 there. Neither is a measurement, and both are carried.
    assert abs(edgeworth_beta(0.0) - 3.0) < 1e-12
    print(f"(4f) Two printed kurtosis relations at gamma 0: Edgeworth "
          f"{edgeworth_beta(0.0):.3f}, eq 11 fit 2.800. Only the first "
          f"can represent a Gaussian.")

    check("4g")
    # Test 4g: gamma 0 with beta above 3 is type VII, the symmetric
    # type IV limit. Eq 15 covers it with n = 0, so the moments
    # dispatch to a builder rather than falling back.
    c7, i7 = build_profile(x, dose, 0.40, 0.05, 0.0, 4.0)
    m7 = measure_moments(x, c7)
    print(f"(4g) type VII dispatch at gamma 0, beta 4: model "
          f"{i7['model']}, recovered beta {m7['beta']:.3f}")
    assert i7["model"] == "pearson_vii", i7
    assert abs(m7["gamma"]) < 0.02
    assert abs(m7["beta"] - 4.0) < 0.15
    assert abs(m7["dose_cm2"] - dose) / dose < 1e-3

    check("4h")
    # Test 4h: type III, on its own line. Ashworth eq 14 exists because
    # b2 vanishes at beta = 3 + 1.5 gamma^2, taking the type IV
    # exponent -1/(2 b2) to infinity with it. Check that the dedicated
    # builder round-trips there, and that the type IV builder really
    # does fail on the line, which is why eq 14 is carried.
    g3 = -0.5
    b3 = 3.0 + 1.5 * g3 ** 2
    assert classify_pearson_type(g3, b3) == "III"
    _, _, _, b2_on_line = pearson_iv_coefficients(0.05, g3, b3)
    xi = np.linspace(0.0, 1.2, 200001)
    c3, i3 = build_profile(xi, dose, 0.40, 0.05, g3, b3)
    m3 = measure_moments(xi, c3)
    print(f"(4h) type III on the line beta = {b3:.3f}: b2 = "
          f"{b2_on_line:.2e}, model {i3['model']}, recovered gamma "
          f"{m3['gamma']:+.4f}, beta {m3['beta']:.4f}")
    assert i3["model"] == "pearson_iii", i3
    assert abs(b2_on_line) < 1e-15
    assert abs(m3["gamma"] - g3) < 0.02
    assert abs(m3["beta"] - b3) < 0.05
    assert abs(m3["dose_cm2"] - dose) / dose < 1e-3

    check("4i")
    # Test 4i: the Edgeworth density against Gibbons Table 4.3, which
    # tabulates f(x) = exp(-x^2/2) P(x) directly. This is the only
    # printed check on the construction, and it covers the skew range
    # the joined half-Gaussian refuses.
    #
    # The table's first column is headed 0 but carries no numbers: the
    # word GAUSSIAN is set vertically down it. The tabulated columns
    # start at 0.5.
    table_4_3 = {
        0.5: {2.00: 0.14, 1.00: 0.52, 0.50: 0.79, 0.25: 0.91,
              0.00: 1.00, -0.50: 0.99, -1.00: 0.72, -2.00: 0.10},
        1.0: {2.00: 0.11, 1.00: 0.45, 0.50: 0.72, 0.25: 0.86,
              0.00: 1.00, -0.50: 1.12, -1.00: 0.86, -2.00: 0.02},
        2.0: {2.00: -0.05, 1.00: 0.40, 0.50: 0.63, 0.25: 0.78,
              0.00: 1.00, -0.50: 1.44, -1.00: 1.21, -2.00: -0.23},
        3.0: {2.00: -0.34, 1.00: 0.45, 0.50: 0.62, 0.25: 0.72,
              0.00: 1.00, -0.50: 1.84, -1.00: 1.67, -2.00: -0.61},
    }
    worst = 0.0
    for g_t, rows in sorted(table_4_3.items()):
        e = Edgeworth(0.0, 1.0, g_t)
        for xv, want in rows.items():
            got = float(e.density(np.array([xv]))[0])
            worst = max(worst, abs(got - want))
            assert abs(got - want) < 0.006, (g_t, xv, got, want)
    print(f"(4i) Edgeworth density reproduces Gibbons Table 4.3 at "
          f"{sum(len(r) for r in table_4_3.values())} tabulated points "
          f"across four skewnesses, worst error {worst:.4f}")

    # At gamma 0 the polynomial collapses and only the Gaussian is
    # left, which is the consistency check the table cannot give
    # because that column holds its own heading instead of data.
    xe = np.linspace(-6.0, 6.0, 24001)
    assert np.max(np.abs(Edgeworth(0.0, 1.0, 0.0).density(xe)
                         - np.exp(-0.5 * xe ** 2))) < 1e-12
    print("     At gamma 0 it reduces to exp(-x^2/2) exactly")

    check("4j")
    # Test 4j: the Edgeworth round trip, and the cost Gibbons names.
    # It must return the moments it was built from, and the negative
    # tail area must stay small enough to justify clipping.
    xg2 = np.linspace(0.0, 2.0, 400001)
    for g_t in (0.5, -0.9, 1.1, -1.2):
        ed = Edgeworth(1.0, 0.08, g_t)
        cj = ed.profile(xg2, dose)
        mj = measure_moments(xg2, cj)
        assert ed.within_validity()
        assert ed.is_unimodal(xg2)
        assert abs(mj["Rp_um"] - 1.0) < 0.02, (g_t, mj["Rp_um"])
        assert abs(mj["dose_cm2"] - dose) / dose < 1e-3

    # Past the limit the round trip degrades, which is the practical
    # statement of what VALID_GAMMA marks. The dose still comes back
    # exactly, since normalization is on the kept lobe, but the range
    # no longer does.
    far = Edgeworth(1.0, 0.08, -2.0)
    m_far = measure_moments(xg2, far.profile(xg2, dose))
    assert not far.within_validity()
    assert abs(m_far["Rp_um"] - 1.0) > 0.02

    # The cost Gibbons names, measured rather than assumed. He states
    # the negative regions of the truncated polynomial carry no
    # appreciable area at values met in practice, and warns separately
    # that the series turns oscillatory once the skewness is large.
    # Both are measurable, and the second is the binding one.
    xw = np.linspace(-8.0, 8.0, 160001)
    stray = {g: Edgeworth(0.0, 1.0, g).stray_area_fraction(xw)
             for g in (0.5, 1.0, 1.75, 1.78, 3.0)}
    assert all(b > a for a, b in zip(list(stray.values()),
                                     list(stray.values())[1:]))
    assert stray[1.75] < 0.015 and stray[1.78] > 0.05

    # The binding limit is the earlier one: a second peak inside the
    # profile, well before any lobe detaches.
    assert Edgeworth(0.0, 1.0, 1.20).is_unimodal(xw)
    assert not Edgeworth(0.0, 1.0, 1.22).is_unimodal(xw)
    assert Edgeworth(0.0, 1.0, 1.20).within_validity()
    assert not Edgeworth(0.0, 1.0, 1.22).within_validity()
    assert Edgeworth(0.0, 1.0, 1.5).peak_count(xw) == 2
    print("(4j) Edgeworth round-trips its range and dose past the "
          "|gamma| <= 1 limit that stops the joined half-Gaussian. "
          "Two truncation failures, both measured: a second peak "
          "appears inside the profile between 1.20 and 1.22, and a "
          "detached lobe follows near 1.76, carrying "
          + ", ".join(f"{v:.2%} at {g:.2f}" for g, v in stray.items())
          + f". The earlier one binds, so VALID_GAMMA = "
          f"{Edgeworth.VALID_GAMMA}")

    check("4k")
    # Test 4k: the bell-shape condition, Ashworth eqs 9 and 10. Only
    # bell-shaped curves describe implants, so this is the outer bound
    # on the whole classification.
    assert abs(bell_shape_floor(0.0) - 1.8) < 1e-12
    assert is_bell_shaped(0.0, 3.0)
    assert not is_bell_shaped(0.0, 1.5)
    print(f"(4k) Bell-shape floor from eq 10: beta > "
          f"{bell_shape_floor(0.0):.3f} at gamma 0, so the Gaussian at "
          f"3 qualifies and the lower half of type II does not")

    check("5")
    # Test 5: negative skew should put the tail toward the surface.
    mode_depth = x[np.argmax(cp)]
    print(f"(5) Skew direction: mode {mode_depth:.4f} um vs mean "
          f"{mom['Rp_um']:.4f} um.")
    assert mode_depth > mom["Rp_um"]

    print("Self-test OK: Builders pass round-trip checks through module 1.")


if __name__ == "__main__":
    _selftest()
