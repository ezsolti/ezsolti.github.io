import math
import numpy as np
from advent.data import K_BOLTZMANN
from advent.helpers import ive

TINY = 1e-12   # lines below this amplitude are dropped (Step 3)

translation = lambda alpha, beta, w: np.exp(-(beta + w * alpha) ** 2 / (4 * w * alpha)) / np.sqrt(4 * math.pi * w * alpha)   # Step 1


def oscillator(alpha, beta_i, w):
    """Lines of one Einstein oscillator.

    Parameters
    ----------
    alpha : float
        Momentum transfer.
    beta_i : float
        Energy of one quantum in units of kT.
    w : float
        Weight of the oscillator (inverse mass of the mode).

    Returns
    -------
    shifts : numpy.ndarray
        The energy transfers m * beta_i of the lines, m = -M..M.
    amplitudes : numpy.ndarray
        The amplitudes a_m of the lines.
    """
    pass


def nelkin_lines(alpha, T, law):
    """Lines of all oscillators of the law, combined.

    Parameters
    ----------
    alpha : float
        Momentum transfer.
    T : float
        Temperature of the water in K.
    law : dict
        The model, data["thermal_laws"]["H_in_H2O"].

    Returns
    -------
    shifts : numpy.ndarray
        Energy transfers of the combined lines, in units of kT.
    amplitudes : numpy.ndarray
        Their amplitudes.
    """
    pass


def nelkin_law(alpha, beta, T, law):
    """Scattering law S(alpha, beta) of hydrogen in water (Nelkin).

    Parameters
    ----------
    alpha : float
        Momentum transfer.
    beta : numpy.ndarray
        Energy transfers in units of kT.
    T : float
        Temperature of the water in K.
    law : dict
        The model, data["thermal_laws"]["H_in_H2O"].

    Returns
    -------
    numpy.ndarray
        S(alpha, beta), one value per beta.
    """
    pass


# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
law = data["thermal_laws"]["H_in_H2O"]
T = cell["T_water"]
kT = K_BOLTZMANN * T
print("modes (energy eV, weight):", law["oscillators"], "translation", law["translation"])
print("rotation in units of kT: beta_i =", 0.06 / kT)

res = oscillator(2.0, 0.06 / kT, 8 / 18)
if res is not None:
    c, a = res
    print("rotation at alpha = 2: sum a =", a.sum(), " sum c a =", (c * a).sum(),
          " (expect 1 and", -8 / 18 * 2.0, ")")

beta = np.linspace(-30, 8, 1500)
curves = {}
for alpha in (0.5, 5.0):
    s = nelkin_law(alpha, beta, T, law)
    if s is not None:
        curves[f"alpha = {alpha}"] = np.maximum(s, 1e-12)
if curves:
    plot(beta, curves, logy=True, title="Your S(alpha, beta) of H in water")
