import math
import numpy as np
from advent.helpers import annular_tracks
from advent.reference.day19 import collision_probabilities


def cell_response(P, P_esc, volumes, sigma, radius):
    """{"P": P, "esc": P_esc, "P_s": 4 V Sigma P_esc / S, "P_ss": 1 - sum P_s}
    of one cell in one group, S = 2 pi radius."""
    pass


def incoming(out):
    """Neutrons entering each cell of a (ny, nx) cluster: a quarter of the
    outgoing neutrons of each face neighbour; at the cluster's edge the
    cell's own quarter comes back."""
    pass


def group_solve(cells, q, nx, ny):
    """One group of the cluster: solve for every cell's ring fluxes phi and
    outgoing neutrons out, with
        Sigma_i V_i phi_i = sum_j V_j (q_j + s_j phi_j) P_ji + in P_s,i
        out = sum_j V_j (q_j + s_j phi_j) esc_j + in P_ss,  in = incoming(out).
    cells: dicts with V, sigma, self (s) and resp; q: sources per ring.
    Return (list of phi per cell, out as (ny, nx))."""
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
