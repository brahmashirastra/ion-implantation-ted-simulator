"""Input refusals: nonsense inputs raise ValueError instead of returning a number (D-38).

These are physical bounds only (sign, finiteness, the silicon melting point). They are not the fitted
ranges of the parameter sets; a set that prints a range refuses it itself.
"""
from __future__ import annotations

import math

from . import constants

# Melting point of silicon, plummer2023icf printed p.130 (PDF p.142). Upper bound for every temperature input.
SI_MELTING_C = 1417.0


def check_temperature(temp_c):
    """A process temperature in Celsius: above absolute zero and not above the silicon melting point."""
    t = float(temp_c)
    if not (-constants.active().t0_k < t <= SI_MELTING_C):
        raise ValueError(f"temperature {temp_c!r} C is refused: it must be above absolute zero and not "
                         f"above the silicon melting point {SI_MELTING_C:g} C")
    return t


def check_positive(name, value):
    v = float(value)
    if not (math.isfinite(v) and v > 0.0):
        raise ValueError(f"{name} must be finite and positive; got {value!r}")
    return v


def check_nonnegative(name, value):
    v = float(value)
    if not (math.isfinite(v) and v >= 0.0):
        raise ValueError(f"{name} must be finite and not negative; got {value!r}")
    return v
