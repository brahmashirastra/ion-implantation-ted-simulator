"""The wet growth rate of the pile-up example, from ICF Table 6-1 (PDF p264, book p.252) by independent arithmetic."""
import math

import pytest

from implant_diffusion.segregation import WET_1000C_RATE_UM_MIN


def test_rate_is_table_6_1_wet_100_at_0p2_um():
    kt = 8.617333262e-5 * 1273.15                       # eV, CODATA k in eV/K
    b = 7.0 * math.exp(-0.78 / kt)                      # um^2/min
    b_over_a = 2.95e6 * math.exp(-2.05 / kt) / 1.68     # um/min, (111) value divided by 1.68 for (100)
    rate = b / (b / b_over_a + 2 * 0.2)                 # Deal-Grove dx/dt = B/(A + 2x) at x = 0.2 um
    assert WET_1000C_RATE_UM_MIN == pytest.approx(rate, abs=5e-5)   # the constant carries two significant digits
