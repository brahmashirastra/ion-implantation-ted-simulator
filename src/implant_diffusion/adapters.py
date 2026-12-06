"""Unit adapters (milestone I2): temperature arrives in Celsius; kelvin exists only here.

Both functions read the active constants mode (constants.py), so a run in `book_examples` converts with
T_C + 273.0 and k_B = 8.617e-5, and the default `exact` run with T_C + 273.15 and k_B = 8.617333262e-5.
"""
from __future__ import annotations

from . import constants
from .refusals import check_temperature


def celsius_to_kelvin(temp_c: float) -> float:
    """T_K = T_C + T0 of the active mode (Vol I ch01 tab:suite:modes)."""
    return check_temperature(temp_c) + constants.active().t0_k


def kt_ev(temp_c: float) -> float:
    """kT in eV at a Celsius temperature, with the active mode's k_B and T0."""
    c = constants.active()
    return c.k_b_ev * (check_temperature(temp_c) + c.t0_k)
