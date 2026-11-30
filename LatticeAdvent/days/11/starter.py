import math
import numpy as np
from advent.helpers import erf, rk4, tabulated, water_gh
from advent.reference.day09 import s_free


def proton_gas_gh(y):
    """G and H of the free proton gas.

    Parameters
    ----------
    y : numpy.ndarray
        Neutron energies in units of kT.

    Returns
    -------
    G : numpy.ndarray
        G(y), one value per energy.
    H : numpy.ndarray
        H(y), one value per energy.
    """
    y = np.asarray(y, dtype=float)
    r = np.sqrt(y)
    e = erf(r)
    N = (y + 0.5) * e + r / math.sqrt(math.pi) * np.exp(-y)   # N = y s(y)
    dN = e + np.exp(-y) / np.sqrt(math.pi * y)
    return y * y * dN / N ** 2, y / N


def cadilhac_derivatives(y, z, G, H, sigma_a):
    """Right-hand side of Cadilhac's equations.

    Parameters
    ----------
    y : float
        Neutron energy in units of kT.
    z : numpy.ndarray
        The two values [u, q] at y.
    G, H : callable
        The functions G(y) and H(y) of the moderator.
    sigma_a : callable
        The absorption sigma_a(y), in units of sigma_free.

    Returns
    -------
    numpy.ndarray
        The two derivatives [u', q'] at y.
    """
    pass


def cadilhac(G, H, sigma_a, y_max=80.0, n=4000, y_min=1e-5):
    """Spectrum of Cadilhac's model.

    Parameters
    ----------
    G, H : callable
        The functions G(y) and H(y) of the moderator.
    sigma_a : callable
        The absorption sigma_a(y), in units of sigma_free.
    y_max : float, optional
        Highest energy in units of kT. Default 80 (4 eV at 580 K).
    n : int, optional
        Number of points of the grid. Default 4000.
    y_min : float, optional
        Lowest energy in units of kT. Default 1e-5.

    Returns
    -------
    y : numpy.ndarray
        The n energies in units of kT, logarithmically spaced.
    phi : numpy.ndarray
        The flux on that grid: q(y_max) = 1, or int phi dy = 1
        without absorption.
    """
    y = np.geomspace(y_min, y_max, n)
    z = rk4(lambda t, v: cadilhac_derivatives(t, v, G, H, sigma_a), np.array([1.0, 0.0]), y)
    u, q = z[:, 0], z[:, 1]
    a = np.array([sigma_a(t) for t in y])
    h = np.array([H(t) for t in y])
    phi = y * u / (1.0 + h * a)
    if q[-1] > 0:
        return y, phi / q[-1]
    return y, phi / np.sum(0.5 * (phi[1:] + phi[:-1]) * np.diff(y))


# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
law = data["thermal_laws"]["H_in_H2O"]
y = np.geomspace(1e-3, 80, 300)
Gw, Hw = water_gh(y, law)
Gp, Hp = proton_gas_gh(y)
plot(y, {"G, water": Gw, "H, water": Hw, "G, proton gas": Gp, "H, proton gas": Hp},
     logx=True, title="What the model knows about the moderator")

# G and H wrapped for speed: the ODE calls them thousands of times.
G = tabulated(lambda t: water_gh(t, law)[0])
H = tabulated(lambda t: water_gh(t, law)[1])
sigma_a = lambda t: 0.3 / math.sqrt(t)
d = cadilhac_derivatives(1.0, np.array([1.0, 0.0]), G, H, sigma_a)
print("[u', q'] at y = 1 for u = 1, q = 0:", d)
if d is not None:                     # cadilhac needs your derivatives
    ys, phi = cadilhac(G, H, sigma_a)
    heavy = cadilhac(lambda t: 1.0, lambda t: 0.0, sigma_a)
    plot(ys, {"water": ys * phi, "heavy gas": heavy[0] * heavy[1]}, logx=True,
         title="y phi(y) with a 1/v absorber, gamma = 0.3")
