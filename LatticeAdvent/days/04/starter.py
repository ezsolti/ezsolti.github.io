import math
import numpy as np
from advent.data import K_BOLTZMANN
from advent.pointwise import fine_grid, pointwise


def weight_function(E, T):
    """Weighting spectrum: a Maxwellian below 5 kT, 1/E above.

    Parameters
    ----------
    E : numpy.ndarray
        Neutron energies in eV.
    T : float
        Temperature of the moderator in K.

    Returns
    -------
    numpy.ndarray
        w(E), continuous at E = 5 kT, one value per energy.
    """
    pass


def group_average(E, sigma, bounds, weight):
    """Weighted average of a cross section in each group.

    Parameters
    ----------
    E : numpy.ndarray
        Ascending energy grid in eV that contains every group boundary.
    sigma : numpy.ndarray
        Cross section in b on E.
    bounds : numpy.ndarray
        The G+1 group boundaries in eV, descending.
    weight : numpy.ndarray
        The weight w(E) on E.

    Returns
    -------
    numpy.ndarray
        The G group cross sections in b, fastest group first.
    """
    pass


def resonance_integral(E, sigma, e_low=0.5):
    """Infinitely dilute resonance integral.

    Parameters
    ----------
    E : numpy.ndarray
        Ascending energy grid in eV.
    sigma : numpy.ndarray
        Cross section in b on E.
    e_low : float, optional
        Lower limit in eV. Default 0.5 (the cadmium cut-off).

    Returns
    -------
    float
        The integral of sigma dE/E from e_low to the end of the grid, in b.
    """
    pass


def infinite_dilution(data, T, t_spectrum):
    """Infinitely dilute group cross sections of all nuclides.

    Parameters
    ----------
    data : dict
        The nuclear data.
    T : float
        Temperature of the cross sections in K (the fuel).
    t_spectrum : float
        Temperature of the weight function in K (the water).

    Returns
    -------
    dict
        {"energy": E, name: {reaction: numpy.ndarray of G values}},
        where E is fine_grid(data, T).
    """
    pass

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
