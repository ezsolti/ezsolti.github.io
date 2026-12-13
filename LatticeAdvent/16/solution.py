"""Day 16 reference: the Dancoff correction.

In a lattice, a neutron that escapes from one rod does not always reach
the moderator: with probability C (the Dancoff correction) it flies
through the water without a collision and enters a neighbouring rod. Seen
from the rod, part of its surface is shadowed, so fewer moderator
neutrons arrive and the resonances are shielded more.

Sauer's approximation for C (as written in Carlvik, AE-257, eqs. 7, 10,
11), with the moderator's mean chord lbar_m = 4 V_m / S:

    C = exp(-tau Sigma lbar_m) / (1 + (1 - tau) Sigma lbar_m),
    tau = (pi/2) y (1 - 2y) / (1 - pi y^2) - 0.08     (square, y = r/d)
    tau = (pi/2) y (1 - 2y) / (sqrt(3)/2 - pi y^2) - 0.12   (hexagonal).

With C, a neutron born in the rod reaches the moderator with

    P_FM = P (1 - C) / (1 - C T),   T = 1 - Sigma_F lbar P,

T being the chance to cross a neighbouring rod without a collision.
"""

import math

import numpy as np

from advent.reference.day12 import sigma_p


def moderator_sigma(N, data):
    """Macroscopic potential scattering of a material, sum N_m 4 pi a_m^2
    (1/cm): the moderator's cross section in the resonance range."""
    return sum(n * sigma_p(data["nuclides"][m]) for m, n in N.items())


def sauer_dancoff(r, pitch, sigma_m, lattice="square"):
    """Sauer's Dancoff correction for a square or hexagonal lattice."""
    y = r / pitch
    if lattice == "square":
        cell = 1.0
        tau = math.pi / 2 * y * (1 - 2 * y) / (1 - math.pi * y * y) - 0.08
    elif lattice == "hex":
        cell = math.sqrt(3.0) / 2
        tau = (math.pi / 2 * y * (1 - 2 * y) / (cell - math.pi * y * y)
               - 0.12)
    else:
        raise ValueError(f"lattice {lattice!r}: 'square' or 'hex'")
    # moderator area per cell over the rod's perimeter, times 4
    lbar_m = 4.0 * (cell * pitch ** 2 - math.pi * r * r) / (2 * math.pi * r)
    x = sigma_m * lbar_m
    return math.exp(-tau * x) / (1.0 + (1.0 - tau) * x)


def lattice_escape(p, x, C):
    """Probability that a neutron born in a rod has its next collision in
    the moderator of a lattice with Dancoff correction C:
    P (1 - C) / (1 - C (1 - x P)), with P the isolated rod's escape
    probability and x = Sigma_F lbar of the rod (arrays welcome)."""
    p = np.asarray(p, dtype=float)
    x = np.asarray(x, dtype=float)
    return p * (1.0 - C) / (1.0 - C * (1.0 - x * p))


from advent.helpers import cylinder_escape, lattice_dancoff


# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
from advent.reference.day01 import number_densities
N = number_densities(cell, data)
sm = moderator_sigma(N["water"], data)
print("Sigma_m of the water:", sm, "/cm")
if sm is not None:
    print("Carlvik's direct Dancoff of our cell:",
          round(lattice_dancoff(cell["r_fuel"], cell["pitch"], sm), 4))
    c = sauer_dancoff(cell["r_fuel"], cell["pitch"], sm)
    print("Sauer:", c)
