import math
import numpy as np
from advent.helpers import annular_tracks
from advent.library import wigner_seitz_radii, micro_ours
from advent.reference.day19 import collision_probabilities
from advent.checks.day19 import regions

surface_collisions = lambda volumes, sigma, P_esc, radius: 4 * np.asarray(volumes) * np.asarray(sigma) * np.asarray(P_esc) / (2 * math.pi * radius)   # Step 1


def white_boundary(P, P_esc, volumes, sigma, radius):
    """Collision probabilities of a cell closed by a white surface.

    Parameters
    ----------
    P : numpy.ndarray
        N x N first-flight collision probabilities from Day 19.
    P_esc : numpy.ndarray
        Escape probability of each ring.
    volumes : numpy.ndarray
        Ring areas V_i in cm^2.
    sigma : numpy.ndarray
        Total cross section of each ring in 1/cm.
    radius : float
        Outer radius of the cell in cm.

    Returns
    -------
    numpy.ndarray
        N x N array, P^w[i, j].
    """
    pass


def cell_operators(regions, tracks, chi, collision_probabilities):
    """Scattering and fission operators of the closed cell.

    Parameters
    ----------
    regions : list of dict
        Group data of each ring, as from Day 18's region_library.
    tracks : dict
        Chords from annular_tracks, with "volumes" and "radii".
    chi : numpy.ndarray
        Fission spectrum, one value per group.
    collision_probabilities : callable
        Day 19's function, (tracks, sigma) -> (P, P_esc).

    Returns
    -------
    M : numpy.ndarray
        (N G) x (N G) scattering operator, index i * G + g.
    F : numpy.ndarray
        (N G) x (N G) fission operator, same index.
    """
    pass


def power_iteration(M, F, w, tol=1e-9, max_it=500):
    """Fundamental mode of phi = M phi + F phi / k.

    Parameters
    ----------
    M, F : numpy.ndarray
        The operators from cell_operators.
    w : numpy.ndarray
        Production weights V_i nuSigma_f,i,g, flattened as i * G + g.
    tol : float, optional
        Stop when k changes by less than this.
    max_it : int, optional
        Largest number of iterations.

    Returns
    -------
    k : float
        The multiplication factor.
    phi : numpy.ndarray
        The flux vector, index i * G + g.
    history : list of float
        k after every iteration.
    """
    pass


# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
t = annular_tracks(wigner_seitz_radii(3, 3))
regs = regions(micro_ours())            # Day 18's library, one per ring
b = np.array(data["groups"])
g = int(np.argmin(np.abs(b[:-1] - 0.1)))
sig = np.array([r["total"][g] for r in regs])
P, E = collision_probabilities(t, sig)
print("0.1 eV group, Sigma per ring (1/cm):", np.round(sig, 3))
print("first flight, row sums + escape:", np.round(P.sum(axis=1) + E, 6))
print("escape from each ring:", np.round(E, 3))
W = white_boundary(P, E, t["volumes"], sig, t["radii"][-1])
if W is not None:
    print("white boundary, row sums:", np.round(np.asarray(W).sum(axis=1), 6))
