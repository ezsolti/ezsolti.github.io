import numpy as np
from advent.pointwise import fine_grid, pointwise
from advent.reference.day04 import group_average, weight_function

SIGMA0_GRID = [1.0, 10.0, 30.0, 100.0, 300.0, 1e3, 1e4, 1e10]


def nr_flux(E, total, sigma0, weight):
    """Narrow-resonance flux in an infinite homogeneous mixture.

    Parameters
    ----------
    E : numpy.ndarray
        Neutron energies in eV.
    total : numpy.ndarray
        Total cross section of the absorber in b, on E.
    sigma0 : float
        Background cross section per absorber atom in b.
    weight : numpy.ndarray
        The smooth weight w(E) on E.

    Returns
    -------
    numpy.ndarray
        The flux w(E) sigma0 / (total + sigma0) on E.
    """
    pass


def bondarenko(E, xs, bounds, sigma0, weight):
    """Self-shielded group cross sections at one background cross section.

    Parameters
    ----------
    E : numpy.ndarray
        Ascending energy grid in eV.
    xs : dict
        Pointwise cross sections of the absorber, as pointwise() returns
        them. xs["total"] goes into the flux.
    bounds : numpy.ndarray
        The G+1 group boundaries in eV, descending.
    sigma0 : float
        Background cross section per absorber atom in b.
    weight : numpy.ndarray
        The smooth weight w(E) on E.

    Returns
    -------
    dict
        {reaction: numpy.ndarray of G values in b}, one entry per
        reaction in xs.
    """
    pass


def bondarenko_table(E, xs, bounds, t_spectrum, sigma0_grid=SIGMA0_GRID):
    """Self-shielded group cross sections on a grid of dilutions.

    Parameters
    ----------
    E : numpy.ndarray
        Ascending energy grid in eV.
    xs : dict
        Pointwise cross sections of the absorber.
    bounds : numpy.ndarray
        The G+1 group boundaries in eV, descending.
    t_spectrum : float
        Temperature of the weight function in K (the water).
    sigma0_grid : list of float, optional
        The background cross sections in b. Default SIGMA0_GRID.

    Returns
    -------
    dict
        {reaction: numpy.ndarray of shape (len(sigma0_grid), G)},
        one row per dilution.
    """
    pass


def shielding_factors(table):
    """Self-shielding factors of a Bondarenko table.

    Parameters
    ----------
    table : dict
        {reaction: array of shape (n_sigma0, G)}, as bondarenko_table
        returns it. The last row is infinite dilution.

    Returns
    -------
    dict
        {reaction: array of the same shape}, each row divided by the
        last row. Where the last row is 0, the factor is 1.
    """
    pass

# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
u8 = data["nuclides"]["U238"]
E = np.linspace(6.2, 7.2, 2001)
xs = pointwise(u8, E, cell["T_fuel"])
w = weight_function(E, cell["T_water"])
curves = {}
for s0 in (1e4, 100.0, 10.0):
    phi = nr_flux(E, xs["total"], s0, w)
    if phi is not None:
        curves[f"σ0 = {s0:g} b"] = E * phi
if curves:
    plot(E, curves, title="Your NR flux in the 6.67 eV resonance")
