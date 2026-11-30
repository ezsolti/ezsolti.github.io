import math
from advent.data import AVOGADRO
from advent.helpers import hellstrand_ri, XI


def number_densities(cell, data):
    """Number densities of the nuclides in the fuel and in the water.

    Parameters
    ----------
    cell : dict
        The cell. Uses "enrichment" (weight fraction of U-235 in the
        uranium), "rho_fuel" and "rho_water" (both in g/cm3).
    data : dict
        The nuclear data. Uses data["nuclides"][name]["mass"] (in u).

    Returns
    -------
    dict
        {"fuel": {"U235": N, "U238": N, "O16": N},
         "water": {"H1": N, "O16": N}}, with N in atoms/(b cm).
    """
    pass


def cell_volumes(cell):
    """Areas of the fuel and the water, and the Wigner-Seitz radius.

    Parameters
    ----------
    cell : dict
        The cell. Uses "pitch" (cm), "r_fuel" (cm) and "lattice"
        ("square" or "hex").

    Returns
    -------
    dict
        {"r_cell": radius in cm, "fuel": area in cm2, "water": area in cm2}.
    """
    pass


def macroscopic(composition, data, reaction, group="thermal"):
    """Macroscopic cross section of one region.

    Parameters
    ----------
    composition : dict
        {nuclide: N} in atoms/(b cm), for example N["fuel"].
    data : dict
        The nuclear data.
    reaction : str
        A key of the stored cross sections ("capture", "fission",
        "scatter", ...), or "absorption" or "nu_fission".
    group : str, optional
        "thermal" (2200 m/s values) or "fast". Default "thermal".

    Returns
    -------
    float
        Sigma in 1/cm.
    """
    pass


def fast_fission_factor(cell, N, data):
    """Fast fission factor from a one-group estimate in the fuel.

    Parameters
    ----------
    cell : dict
        The cell. Uses "r_fuel" (cm).
    N : dict
        Number densities, as returned by number_densities.
    data : dict
        The nuclear data. Uses the "fast" cross sections of the fuel
        nuclides and data["fast_fraction"].

    Returns
    -------
    float
        The fast fission factor epsilon. Take nu as the fuel's
        nu-fission divided by its fission cross section.
    """
    pass


def k_inf_four_factor(cell, N, V, data, ri=None):
    """k-infinity of the lattice from the four-factor formula.

    Parameters
    ----------
    cell : dict
        The cell.
    N : dict
        Number densities, as returned by number_densities.
    V : dict
        Areas, as returned by cell_volumes.
    data : dict
        The nuclear data.
    ri : float, optional
        Effective resonance integral of U-238 in barns. If None, use
        Hellstrand's measured value, hellstrand_ri(cell).

    Returns
    -------
    dict
        {"eta": ..., "f": ..., "p": ..., "epsilon": ..., "k": ...}.
    """
    pass

# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
print("cell:", cell)
print("U-235:", data["nuclides"]["U235"]["thermal"])
N = number_densities(cell, data)
print("N (atoms/b-cm):", N)
V = cell_volumes(cell)
print("V (cm^2):", V)
