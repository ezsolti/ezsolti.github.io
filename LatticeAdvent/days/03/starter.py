import math
import numpy as np
from advent.data import K_BOLTZMANN
from advent.helpers import faddeeva, resonance_grid
from advent.reference.day02 import wavenumber


def psi_chi(x, zeta):
    """Doppler broadening functions psi and chi.

    Parameters
    ----------
    x : numpy.ndarray
        Distance from the resonance, x = 2(E - E0)/Gamma.
    zeta : float
        Natural width divided by the Doppler width, Gamma/Gamma_D.

    Returns
    -------
    tuple of numpy.ndarray
        (psi, chi), one value of each per x.
    """
    pass


def slbw_doppler(E, nuc, T):
    """SLBW cross sections Doppler-broadened to the temperature T.

    Parameters
    ----------
    E : numpy.ndarray
        Neutron energies in eV.
    nuc : dict
        One nuclide, for example data["nuclides"]["U238"].
    T : float
        Temperature in K, larger than 0.

    Returns
    -------
    dict
        {"capture": ..., "fission": ..., "elastic": ..., "total": ...},
        each a numpy.ndarray in b, one value per energy.
    """
    pass

# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
u8 = data["nuclides"]["U238"]
E = np.linspace(6.0, 7.4, 2001)
curves = {}
for T in (300.0, 900.0, 2000.0):
    xs = slbw_doppler(E, u8, T)
    if xs is not None:
        curves[f"{T:g} K"] = xs["capture"]
if curves:
    plot(E, curves, logy=True, title="Your Doppler-broadened capture")
