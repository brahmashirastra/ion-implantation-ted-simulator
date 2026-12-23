"""
moments.py

Measures the four moments of an implant profile.

Sources. Integrated Circuit Fabrication (ICF) eqs 8.10 to 8.13. The
same four definitions appear in four other places: Ashworth eqs 5 to
7, Athena eqs 3-184 to 3-186, Ryssel eqs 8a to 9c, and the SRIM
manual. Five printings agree, so these definitions are not in
question.

An implanted profile C(x) is a distribution of stopping depths, so it
can be summarized by moments the same way any distribution can.

  8.10  Rp    = (1/Q) integral x C(x) dx
        Projected range: mean stopping depth.

  8.11  dRp   = sqrt[ (1/Q) integral (x - Rp)^2 C(x) dx ]
        Straggle: standard deviation about Rp.

  8.12  gamma = [ integral (x - Rp)^3 C(x) dx ] / (Q dRp^3)
        Skewness, dimensionless. Direction of the asymmetry.
          gamma < 0  tail toward the surface (light ions, boron)
          gamma = 0  symmetric, a Gaussian
          gamma > 0  tail toward the bulk (heavy ions)

  8.13  beta  = [ integral (x - Rp)^4 C(x) dx ] / (Q dRp^4)
        Kurtosis, dimensionless. How heavy the tails are. A Gaussian
        gives exactly 3, so read values against 3.

Q = integral C(x) dx is the dose, the zeroth moment: total ions per
unit area. Dividing by Q separates profile shape from how much was
implanted.

This module goes profile to moments. Later modules go the other way,
building profiles from tabulated moments. Building from four moments
and measuring the same four back is the main consistency check in the
project. It is also how a TRIM simulation (Transport of Ions in
Matter, the Monte Carlo half of SRIM) or a SIMS measurement
(secondary ion mass spectrometry) would be turned into moments this
project can use.

Units: x in um, C in cm^-3, dose in cm^-2 after the um to cm
conversion. Gamma and beta are dimensionless.
"""

from __future__ import annotations

import numpy as np


def measure_moments(x_um, c_cm3):
    """
    Measure Rp, dRp, gamma and beta of a profile.

    Direct transcription of eqs 8.10 to 8.13, integrated by the
    trapezoid rule on whatever grid is supplied. Athena eq 3-186 and
    SRIM eq 8b define the same central moments.

    Parameters
    ----------
    x_um  : depth grid, um. 1-D, need not be evenly spaced.
    c_cm3 : concentration at each depth, cm^-3. Same shape as x_um.

    Returns
    -------
    Dict with Rp_um, dRp_um, gamma, beta, dose_cm2.

    Notes
    -----
    Depth is in um, so the dose integral picks up a factor of 1e-4 to
    put the result in cm^-2. Moments 1 to 4 all divide by Q, so that
    factor cancels there and only affects the reported dose. Moments 2
    to 4 are taken about the measured Rp, not about zero.
    """
    x = np.asarray(x_um, dtype=float)
    c = np.asarray(c_cm3, dtype=float)

    # Zeroth moment: the dose. Trapezoid gives cm^-3 * um; 1e-4 converts
    # the um length to cm.
    Q_area = np.trapezoid(c, x)              # cm^-3 * um
    Q = Q_area * 1e-4                        # cm^-2
    if Q_area <= 0.0:
        raise ValueError("Dose is zero or negative; the profile may be empty.")

    # First moment, eq 8.10. Comes out in um: numerator and denominator
    # share the same units.
    Rp = np.trapezoid(x * c, x) / Q_area

    # Second central moment, eq 8.11. Variance about Rp.
    var = np.trapezoid((x - Rp) ** 2 * c, x) / Q_area
    dRp = np.sqrt(var)

    # Third central moment, eq 8.12. Divided by dRp^3 to make it
    # dimensionless.
    mu3 = np.trapezoid((x - Rp) ** 3 * c, x) / Q_area
    gamma = mu3 / dRp ** 3

    # Fourth central moment, eq 8.13. Divided by dRp^4. Gaussian gives 3.
    mu4 = np.trapezoid((x - Rp) ** 4 * c, x) / Q_area
    beta = mu4 / dRp ** 4

    return {"Rp_um": float(Rp), "dRp_um": float(dRp),
            "gamma": float(gamma), "beta": float(beta),
            "dose_cm2": float(Q)}

# Self-tests. A Gaussian has moments that are known exactly, so it is the
# natural thing to check the integrals against.
def _selftest(check=lambda label: None):
    """Legacy numbered self-test; check(label) is called as each numbered check starts."""
    # Untruncated Gaussian, placed well away from the surface. For mean m
    # and standard deviation s the moments are exactly Rp = m, dRp = s,
    # gamma = 0, beta = 3.
    m, s = 0.40, 0.05                        # um
    dose = 1e14                              # cm^-2
    x = np.linspace(0.0, 0.8, 40001)
    s_cm = s * 1e-4
    peak = dose / (np.sqrt(2.0 * np.pi) * s_cm)
    c = peak * np.exp(-0.5 * ((x - m) / s) ** 2)

    mom = measure_moments(x, c)
    print("Gaussian round trip (exact: Rp=0.4, dRp=0.05, gamma=0, beta=3)")
    print(f"  Rp    = {mom['Rp_um']:.6f} um")
    print(f"  dRp   = {mom['dRp_um']:.6f} um")
    print(f"  gamma = {mom['gamma']:+.6f}")
    print(f"  beta  = {mom['beta']:.6f}")
    print(f"  dose  = {mom['dose_cm2']:.4e} cm^-2  (input {dose:.4e})")

    check("1")
    # Test 1: mean and straggle come back.
    assert abs(mom["Rp_um"] - m) < 1e-6, "Rp, eq 8.10"
    assert abs(mom["dRp_um"] - s) < 1e-6, "dRp, eq 8.11"

    check("2")
    # Test 2: skewness is 0. A symmetric profile cancels its own third
    # moment.
    assert abs(mom["gamma"]) < 1e-6, "Gaussian gamma should be 0"

    check("3")
    # Test 3: kurtosis is 3.
    assert abs(mom["beta"] - 3.0) < 1e-4, "Gaussian beta should be 3"

    check("4")
    # Test 4: dose comes back to numerical precision.
    assert abs(mom["dose_cm2"] - dose) / dose < 1e-4, "dose"

    print("Self-test OK: eqs 8.10 to 8.13 reproduce Gaussian moments.")


if __name__ == "__main__":
    _selftest()
