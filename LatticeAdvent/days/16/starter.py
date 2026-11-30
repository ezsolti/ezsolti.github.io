import math
import numpy as np
from advent.helpers import cylinder_escape, lattice_dancoff
from advent.reference.day12 import sigma_p


def moderator_sigma(N, data):
    """sum over the nuclides of N_m * 4 pi a_m^2 (1/cm)."""
    pass


def sauer_dancoff(r, pitch, sigma_m, lattice="square"):
    """Sauer: exp(-tau x) / (1 + (1 - tau) x), x = sigma_m * 4 V_m / S."""
    pass


def lattice_escape(p, x, C):
    """p (1 - C) / (1 - C (1 - x p)); p and x may be arrays."""
    pass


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
