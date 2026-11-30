import math
import numpy as np
from advent.pointwise import fine_grid, pointwise
from advent.reference.day04 import _trapz, weight_function

alpha = lambda A: ((A - 1) / (A + 1)) ** 2   # Step 1


def xi(A):
    """Average lethargy gain per elastic collision.

    Parameters
    ----------
    A : float
        Mass of the nucleus divided by the neutron mass.

    Returns
    -------
    float
        xi = 1 + alpha ln(alpha)/(1 - alpha); exactly 1 when alpha = 0.
    """
    pass


def landing(E, a, lo, hi):
    """Probability that an elastic collision sends the neutron into [lo, hi].

    Parameters
    ----------
    E : numpy.ndarray
        Energies of the neutron before the collision in eV.
    a : float
        alpha of the nucleus.
    lo, hi : float
        Lower and upper boundary of the destination group in eV.

    Returns
    -------
    numpy.ndarray
        P(E -> [lo, hi]), one value per energy.
    """
    pass


def elastic_matrix(E, sigma_s, weight, bounds, A):
    """Elastic transfer cross sections of one nuclide.

    Parameters
    ----------
    E : numpy.ndarray
        Ascending energy grid in eV that contains every group boundary.
    sigma_s : numpy.ndarray
        Elastic cross section in b, on E.
    weight : numpy.ndarray
        The weight w(E) on E.
    bounds : numpy.ndarray
        The G+1 group boundaries in eV, descending.
    A : float
        Mass of the nucleus divided by the neutron mass.

    Returns
    -------
    numpy.ndarray
        G x G array in b. Row g is the group before the collision,
        column h the group after it, fastest group first.
    """
    pass


def slowing_down(scatter, total, source):
    """Group fluxes in an infinite medium, with downscattering only.

    Parameters
    ----------
    scatter : numpy.ndarray
        G x G macroscopic transfer matrix in 1/cm, row = from,
        column = to.
    total : numpy.ndarray
        The G macroscopic total cross sections in 1/cm.
    source : numpy.ndarray
        The G group sources, for example chi_g of Day 6.

    Returns
    -------
    numpy.ndarray
        The G group fluxes, fastest group first.
    """
    pass


# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
for name in ("H1", "O16", "U238"):
    A = data["nuclides"][name]["awr"]
    print(name, "A =", A, "alpha =", alpha(A), "xi =", xi(A))

u238 = data["nuclides"]["U238"]
E = np.linspace(1.0, 1000.0, 5)
print("U-238, 10-30 eV landing fractions:", landing(E, alpha(u238["awr"]), 10.0, 30.0))

bounds = np.array(data["groups"])
E = fine_grid(data, cell["T_fuel"])
o16 = data["nuclides"]["O16"]
S = elastic_matrix(E, pointwise(o16, E, cell["T_fuel"])["elastic"],
                   weight_function(E, cell["T_water"]), bounds, o16["awr"])
if S is not None:
    row = 10
    plot(np.arange(len(bounds) - 1), {f"O-16 from group {row}": S[row]},
         title="Where oxygen sends neutrons from group 10 (destination group)")
