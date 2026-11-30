import math
import numpy as np
from advent.data import K_BOLTZMANN
from advent.helpers import erf, erfc, group_transfer

maxwellian = lambda E, T: E / (K_BOLTZMANN * T) ** 2 * np.exp(-E / (K_BOLTZMANN * T))   # Step 1


def free_gas_xs(E, T, A, sigma_free):
    """Scattering cross section of a free gas.

    Parameters
    ----------
    E : numpy.ndarray
        Neutron energies in eV.
    T : float
        Temperature of the gas in K.
    A : float
        Mass of the nucleus divided by the neutron mass.
    sigma_free : float
        Free-atom scattering cross section in b.

    Returns
    -------
    numpy.ndarray
        sigma_s(E) in b, one value per energy.
    """
    pass


def free_gas_kernel(E, Ep, T, A, sigma_free):
    """Free-gas scattering kernel sigma(E -> E').

    Parameters
    ----------
    E : numpy.ndarray
        Energies before the collision in eV.
    Ep : numpy.ndarray
        Energies after the collision in eV. E and Ep broadcast, so
        E[:, None] and Ep[None, :] give a matrix.
    T : float
        Temperature of the gas in K.
    A : float
        Mass of the nucleus divided by the neutron mass.
    sigma_free : float
        Free-atom scattering cross section in b.

    Returns
    -------
    numpy.ndarray
        sigma(E -> E') in b/eV.
    """
    pass


def thermal_matrix(bounds, T, A, sigma_free, n_sub=16, weight=None, tol=1e-2):
    """Free-gas group transfer matrix (given).

    Parameters
    ----------
    bounds : numpy.ndarray
        Group boundaries in eV, descending.
    T : float
        Temperature of the gas in K.
    A : float
        Mass of the nucleus divided by the neutron mass.
    sigma_free : float
        Free-atom scattering cross section in b.
    n_sub : int, optional
        Starting points per group. Default 16.
    weight : callable, optional
        The weight w(E) inside each group. Default None: the Maxwellian.
    tol : float, optional
        Tolerance of the refinement of the points. Default 1e-2.

    Returns
    -------
    numpy.ndarray
        G x G array in b. Row g is the group before the collision,
        column h the group after it, fastest group first.
    """
    w = weight if weight is not None else (lambda E: maxwellian(E, T))
    kernel = lambda E, Ep: free_gas_kernel(E, Ep, T, A, sigma_free)
    return group_transfer(kernel, bounds, w, n_sub, tol)


# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
T = cell["T_water"]
print("kT =", K_BOLTZMANN * T, "eV")
print("sigma_s(H) at 0.0253 eV:", free_gas_xs(0.0253, T, 1.0, 20.4), "b")

E_in = 0.1
Ep = np.linspace(1e-4, 0.4, 800)
k = free_gas_kernel(E_in, Ep, T, 1.0, 20.4)
if k is not None:
    plot(Ep, {f"H, {E_in} eV -> E'": k}, title="Your free-gas kernel (b/eV)")
    print("check: integral over E' =", np.sum(0.5 * (k[1:] + k[:-1]) * np.diff(Ep)), "b")
