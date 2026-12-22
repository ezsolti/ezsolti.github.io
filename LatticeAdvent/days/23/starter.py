import math
import numpy as np
from advent.checks.day23 import b1_cell


def b1_alpha(B2, sigma):
    """B1 factor alpha(B^2, Sigma) of each group (given).

    Parameters
    ----------
    B2 : float
        Buckling in 1/cm^2, positive or negative.
    sigma : numpy.ndarray
        Total cross section of each group in 1/cm.

    Returns
    -------
    numpy.ndarray
        alpha, one value per group.
    """
    s = np.asarray(sigma, dtype=float)
    x2 = B2 / s ** 2
    out = np.empty_like(s)
    small = np.abs(x2) < 1e-4
    out[small] = 1 + 4 / 15 * x2[small] - 12 / 175 * x2[small] ** 2
    big = ~small
    if B2 > 0:
        x = np.sqrt(x2[big])
        a = np.arctan(x)
        out[big] = x * x * a / (3 * (x - a))
    elif B2 < 0:
        y = np.sqrt(-x2[big])
        a = np.arctanh(np.minimum(y, 1 - 1e-12))
        out[big] = y * y * a / (3 * (a - y))
    return out


def b1_spectrum(total, S0, S1, nu_fission, chi, B2, b1=True):
    """Fundamental-mode spectrum at a given buckling.

    Parameters
    ----------
    total : numpy.ndarray
        Total cross section of each group in 1/cm (not transport corrected).
    S0, S1 : numpy.ndarray
        G x G scattering matrices, P0 and P1, [g, h] from g to h.
    nu_fission : numpy.ndarray
        nuSigma_f of each group in 1/cm.
    chi : numpy.ndarray
        Fission spectrum.
    B2 : float
        Buckling in 1/cm^2.
    b1 : bool, optional
        True for B1, False for P1 (alpha = 1).

    Returns
    -------
    k : float
        Multiplication factor at this buckling.
    psi : numpy.ndarray
        Spectrum per fission neutron.
    D : numpy.ndarray
        Diffusion coefficient of each group in cm.
    """
    pass


def critical_buckling(total, S0, S1, nu_fission, chi, b1=True, tol=1e-7,
                      max_it=50):
    """Buckling at which the lattice is critical.

    Parameters
    ----------
    total, S0, S1, nu_fission, chi
        As in b1_spectrum.
    b1 : bool, optional
        True for B1, False for P1.
    tol : float, optional
        Stop when |k - 1| is below this.
    max_it : int, optional
        Largest number of secant steps.

    Returns
    -------
    B2 : float
        Critical buckling in 1/cm^2.
    k_inf : float
        k at B2 = 0.
    history : list of tuple
        (B2, k) of every step, the two starting points included.
    """
    pass


# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
total, S0, S1, nu_fission, chi = b1_cell("ours")   # the homogenised cell
b = np.array(data["groups"])
print("38 groups; total (1/cm) at the top and bottom:",
      round(total[0], 4), round(total[-1], 4))
print("mean cosine of scattering per group, top and bottom:",
      round(S1[0].sum() / S0[0].sum(), 3), round(S1[-1].sum() / S0[-1].sum(), 3))
a = b1_alpha(0.0074, total)
if a is not None:
    print("alpha at B^2 = 0.0074 /cm^2, top and bottom group:",
          np.round(np.asarray(a)[[0, -1]], 5))
