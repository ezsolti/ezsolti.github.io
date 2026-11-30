"""Day 4 reference: group averages at infinite dilution, resonance integral."""

import numpy as np

from advent.data import K_BOLTZMANN
from advent.pointwise import fine_grid, pointwise

#: The Maxwellian joins the 1/E slowing-down spectrum at this many kT.
JOIN_KT = 5.0


def _trapz(y, x):
    """Trapezoidal rule (numpy renamed trapz to trapezoid in 2.0)."""
    return float(np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(x)))


def group_average(energy, sigma, bounds, weight):
    """Weighted group averages sigma_g = int sigma w dE / int w dE.

    Args:
        energy: pointwise grid (eV), ascending, containing every boundary.
        sigma, weight: values on ``energy``.
        bounds: group boundaries (eV), descending (group 0 is the fastest).

    Returns:
        numpy array of the G group averages, fastest group first.
    """
    e = np.asarray(energy, dtype=float)
    s = np.asarray(sigma, dtype=float)
    w = np.asarray(weight, dtype=float)
    out = np.empty(len(bounds) - 1)
    for g, (hi, lo) in enumerate(zip(bounds[:-1], bounds[1:])):
        m = (e >= lo) & (e <= hi)
        out[g] = _trapz(s[m] * w[m], e[m]) / _trapz(w[m], e[m])
    return out


def weight_function(energy, temperature):
    """Standard group-collapsing weight: Maxwellian below 5 kT, 1/E above.

    Below E_j = 5 kT: w = C E exp(-E/kT), with C = exp(5)/E_j^2 so that w is
    continuous with 1/E at E_j. (Libraries usually also join a fission
    spectrum above ~1 MeV; we keep 1/E there.)

    Args:
        energy: eV; temperature: moderator temperature (K).
    """
    e = np.asarray(energy, dtype=float)
    kt = K_BOLTZMANN * temperature
    ej = JOIN_KT * kt
    c = np.exp(JOIN_KT) / ej ** 2
    return np.where(e < ej, c * e * np.exp(-e / kt), 1.0 / e)


def resonance_integral(energy, sigma, e_low=0.5):
    """Infinite-dilution resonance integral int_{e_low} sigma dE/E (b)."""
    e = np.asarray(energy, dtype=float)
    m = e >= e_low
    return _trapz(np.asarray(sigma, dtype=float)[m] / e[m], e[m])


def infinite_dilution(data, temperature, t_spectrum):
    """Group cross sections of every nuclide and reaction at infinite
    dilution, weighted with :func:`weight_function` at ``t_spectrum``.

    Args:
        temperature: material temperature (K) for Doppler broadening.
        t_spectrum: moderator temperature (K) for the thermal weight.

    Returns:
        ``{nuclide: {reaction: array(G)}}`` for capture, fission, elastic,
        inelastic and total, plus ``"energy"`` (the fine grid used).
    """
    bounds = np.asarray(data["groups"], dtype=float)
    e = fine_grid(data, temperature)
    w = weight_function(e, t_spectrum)
    out = {"energy": e}
    for name, nuc in data["nuclides"].items():
        xs = pointwise(nuc, e, temperature)
        out[name] = {r: group_average(e, v, bounds, w)
                     for r, v in xs.items()}
    return out


import math


# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
E = fine_grid(data, 900.0)
print(len(E), "energies from", E[0], "to", E[-1], "eV")
w = weight_function(E, cell["T_water"])
if w is not None:
    plot(E, {"E·w(E)": E * w}, logx=True,
         title="Your weight per unit lethargy")
