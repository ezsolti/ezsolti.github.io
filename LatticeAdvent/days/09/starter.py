import math
import numpy as np
from advent.helpers import erf, rk4
from advent.reference.day09 import s_free

sigma_t = lambda y, gamma: s_free(y) + gamma / np.sqrt(y)   # left side of (1), per phi


def ww_derivatives(y, z, gamma):
    """Right-hand side of the Wigner-Wilkins equations.

    Parameters
    ----------
    y : float
        Neutron energy in units of kT.
    z : numpy.ndarray
        The three values [F, P, q] at y.
    gamma : float
        Strength of the 1/v absorber, sigma_a(kT) / sigma_free.

    Returns
    -------
    numpy.ndarray
        The three derivatives [F', P', q'] at y.
    """
    pass


def wigner_wilkins(gamma, y_max=40.0, n=3000, y_min=1e-6):
    """Wigner-Wilkins spectrum of a proton gas with a 1/v absorber.

    Parameters
    ----------
    gamma : float
        Strength of the 1/v absorber, sigma_a(kT) / sigma_free.
    y_max : float, optional
        Highest energy in units of kT. Default 40.
    n : int, optional
        Number of points of the grid. Default 3000.
    y_min : float, optional
        Lowest energy in units of kT. Default 1e-6.

    Returns
    -------
    y : numpy.ndarray
        The n energies in units of kT, logarithmically spaced.
    phi : numpy.ndarray
        The flux per unit y on that grid: q(y_max) = 1, or
        int phi dy = 1 when gamma = 0.
    """
    pass


# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
print("s_free at y = 0.01, 1, 10:", s_free(0.01), s_free(1.0), s_free(10.0))
print("[F', P', q'] at y = 1 for F = 0.5, P = 1, q = 0, gamma = 0.1:",
      ww_derivatives(1.0, np.array([0.5, 1.0, 0.0]), 0.1))

curves = {}
for gamma in (0.0, 0.2):
    res = wigner_wilkins(gamma)
    if res is not None:
        y, phi = res
        m = y < 12
        curves[f"gamma = {gamma}"] = phi[m] / phi[m].max()
if curves:
    plot(y[m], curves, title="Your Wigner-Wilkins spectra (peak = 1)")
