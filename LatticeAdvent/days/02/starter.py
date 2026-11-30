import math
import numpy as np
from advent.helpers import linearize, resonance_grid


def wavenumber(E, awr):
    """Wavenumber of the neutron in the centre-of-mass frame.

    Parameters
    ----------
    E : numpy.ndarray
        Neutron energies in eV (laboratory frame).
    awr : float
        Mass of the target nucleus divided by the neutron mass.

    Returns
    -------
    numpy.ndarray
        k in 1e12 1/cm, one value per energy.
    """
    pass


def slbw(E, nuc):
    """Cross sections at 0 K from single-level Breit-Wigner, s-waves only.

    Parameters
    ----------
    E : numpy.ndarray
        Neutron energies in eV.
    nuc : dict
        One nuclide, for example data["nuclides"]["U238"]. Uses "awr",
        "spin", "ap", "resonances" and "background".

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
print("first U-238 resonance [E0, J, Gn, Gg, Gf]:", u8["resonances"][0])
E = np.linspace(6.0, 7.4, 2001)
xs = slbw(E, u8)
if xs is not None:
    plot(E, {"capture": xs["capture"], "elastic": xs["elastic"]},
         logy=True, title="Your SLBW near 6.67 eV")
    E = resonance_grid(u8, 1.0, 200.0)
    fine = linearize(lambda x: slbw(x, u8)["capture"], E)
    if fine is not None:
        print(f"resonance_grid: {len(E)} points, linearized: {len(fine)}")
