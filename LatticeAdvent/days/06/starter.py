import math
import numpy as np
from advent.pointwise import fine_grid, pointwise
from advent.reference.day04 import group_average, weight_function


def watt(E, a, b):
    """Normalised Watt fission spectrum.

    Parameters
    ----------
    E : numpy.ndarray
        Neutron energies in eV.
    a : float
        Watt parameter a in eV.
    b : float
        Watt parameter b in 1/eV.

    Returns
    -------
    numpy.ndarray
        chi(E) in 1/eV, one value per energy.
    """
    pass


def chi_groups(bounds, a, b):
    """Fraction of fission neutrons born in each group.

    Parameters
    ----------
    bounds : numpy.ndarray
        The G+1 group boundaries in eV, descending.
    a : float
        Watt parameter a in eV.
    b : float
        Watt parameter b in 1/eV.

    Returns
    -------
    numpy.ndarray
        chi_g for the G groups, fastest group first. They add up to 1.
    """
    pass


def mean_energy(a, b):
    """Mean energy of the Watt spectrum.

    Parameters
    ----------
    a : float
        Watt parameter a in eV.
    b : float
        Watt parameter b in 1/eV.

    Returns
    -------
    float
        The mean energy in eV.
    """
    pass


def nu_bar(nuc, E):
    """Average number of neutrons per fission.

    Parameters
    ----------
    nuc : dict
        One fissile nuclide. Uses nuc["nu"]["nu0"] and nuc["nu"]["slope"]
        (per eV).
    E : numpy.ndarray
        Energies of the incident neutron in eV.

    Returns
    -------
    numpy.ndarray
        nu(E), one value per energy.
    """
    pass


def nu_fission_groups(E, fission, nuc, bounds, weight):
    """Group production cross section nu sigma_f (given).

    Parameters
    ----------
    E : numpy.ndarray
        Ascending energy grid in eV.
    fission : numpy.ndarray
        Pointwise fission cross section in b, on E.
    nuc : dict
        The fissile nuclide, for nu.
    bounds : numpy.ndarray
        The G+1 group boundaries in eV, descending.
    weight : numpy.ndarray
        The weight w(E) on E.

    Returns
    -------
    numpy.ndarray
        (nu sigma_f)_g for the G groups in b, fastest group first.
    """
    return group_average(E, nu_bar(nuc, E) * fission, bounds, weight)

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
