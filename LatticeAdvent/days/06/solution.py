"""Day 6 reference: the fission source (Watt spectrum, chi_g, nu)."""

import math

import numpy as np

from advent.reference.day04 import _trapz, group_average


def watt(energy, a, b):
    """Normalised Watt fission spectrum chi(E) (per eV).

    chi(E) = C exp(-E/a) sinh(sqrt(b E)), with
    C = 2 exp(-a b/4) / sqrt(pi a^3 b) so that int_0^inf chi dE = 1.
    a in eV, b in 1/eV.
    """
    e = np.asarray(energy, dtype=float)
    c = 2.0 * math.exp(-a * b / 4.0) / math.sqrt(math.pi * a ** 3 * b)
    return c * np.exp(-e / a) * np.sinh(np.sqrt(b * e))


def chi_groups(bounds, a, b, points=400):
    """Group fission spectrum chi_g = int_g chi(E) dE (fastest group first).

    Each group is integrated on its own log-spaced grid of ``points``.
    """
    out = np.empty(len(bounds) - 1)
    for g, (hi, lo) in enumerate(zip(bounds[:-1], bounds[1:])):
        e = np.geomspace(lo, hi, points)
        out[g] = _trapz(watt(e, a, b), e)
    return out


def mean_energy(a, b):
    """Mean energy of the Watt spectrum, 3a/2 + a^2 b/4 (eV)."""
    return 1.5 * a + 0.25 * a * a * b


def nu_bar(nuc, energy):
    """nu(E) = nu0 + slope E for a fissile nuclide."""
    return nuc["nu"]["nu0"] + nuc["nu"]["slope"] * np.asarray(energy, float)


def nu_fission_groups(energy, fission, nuc, bounds, weight):
    """Group nu*sigma_f = int nu sigma_f w dE / int w dE (b)."""
    return group_average(energy, nu_bar(nuc, energy) * fission, bounds,
                         weight)


from advent.pointwise import fine_grid, pointwise
from advent.reference.day04 import group_average, weight_function


# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
a, b = data["watt"]["a"], data["watt"]["b"]
E = np.geomspace(1e3, 2e7, 500)
chi = watt(E, a, b)
if chi is not None:
    plot(E, {"E·χ(E)": E * chi}, logx=True,
         title="Your Watt spectrum per unit lethargy")
