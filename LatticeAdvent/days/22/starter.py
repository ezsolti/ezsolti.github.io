import math
import numpy as np
from advent.helpers import annular_tracks
from advent.reference.day19 import collision_probabilities
from advent.library import cluster_eigenvalue


def cell_response(P, P_esc, volumes, sigma, radius):   # Step 1
    P_s = 4 * np.asarray(volumes) * np.asarray(sigma) * np.asarray(P_esc) / (2 * math.pi * radius)
    return {"P": np.asarray(P), "esc": np.asarray(P_esc), "P_s": P_s, "P_ss": 1 - P_s.sum()}


def incoming(out):
    """Neutrons that enter each cell of a cluster, by DP0.

    Parameters
    ----------
    out : numpy.ndarray
        (ny, nx) array, the outgoing neutrons of each cell.

    Returns
    -------
    numpy.ndarray
        (ny, nx) array, the incoming neutrons of each cell.
    """
    pass


def group_solve(cells, q, nx, ny):
    """Ring fluxes and outgoing currents of the cluster in one group.

    Parameters
    ----------
    cells : list of dict
        One dict per cell, row by row, with "V" (ring areas in cm^2),
        "sigma" (total, 1/cm), "self" (within-group scattering, 1/cm)
        and "resp" (from cell_response), one value per ring.
    q : list of numpy.ndarray
        The other sources of each ring of each cell.
    nx, ny : int
        Size of the cluster.

    Returns
    -------
    phi : list of numpy.ndarray
        Ring fluxes of each cell.
    out : numpy.ndarray
        (ny, nx) array, the outgoing neutrons of each cell.
    """
    pass


# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
out = np.zeros((3, 3))
out[1, 1] = 4.0                          # only the centre sends neutrons out
print("incoming, centre lit:")
print(incoming(out))
t = annular_tracks([0.3, 0.45, 0.7])
sig = np.array([0.5, 0.5, 1.2])
P, E = collision_probabilities(t, sig)
r = cell_response(P, E, t["volumes"], sig, 0.7)
if r is not None:
    print("P_s:", np.round(r["P_s"], 4), " P_ss:", round(float(r["P_ss"]), 4))
