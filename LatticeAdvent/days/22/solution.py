"""Day 22 reference: a real lattice by interface currents (DP0).

A cluster of nx x ny pin cells, each a Wigner-Seitz cylinder of rings as
on Days 19-20, coupled through their surfaces. In each group, each cell
answers to two kinds of source with Day 19's probabilities:

* neutrons born in ring j collide in ring i with P_ji and leave the cell
  with P_j,esc;
* neutrons entering the cell isotropically collide in i with
  P_si = 4 V_i Sigma_i P_i,esc / S and cross it with P_ss = 1 - sum P_si.

DP0: a cell's outgoing neutrons are shared equally by its four faces, and
what enters a cell through a face is a quarter of what its neighbour
across that face sends out. At the cluster's edge a reflective face
returns the cell's own quarter. With all cells equal, in = out everywhere
and the cluster is Day 20's white cell.
"""

import math

import numpy as np


def cell_response(P, P_esc, volumes, sigma, radius):
    """Response of one cell in one group: {P, esc, P_s, P_ss}."""
    S = 2.0 * math.pi * radius
    ps = 4.0 * np.asarray(volumes, float) * np.asarray(sigma, float) \
        * np.asarray(P_esc, float) / S
    return {"P": np.asarray(P, float), "esc": np.asarray(P_esc, float),
            "P_s": ps, "P_ss": float(1.0 - ps.sum())}


def incoming(out):
    """Neutrons entering each cell of a (ny, nx) cluster, DP0.

    Each face passes a quarter of the outgoing neutrons of the cell behind
    it; faces on the cluster's edge reflect the cell's own quarter."""
    o = np.asarray(out, dtype=float)
    q = o / 4.0
    pad = np.pad(q, 1, mode="edge")          # edge: the cell itself
    return (pad[:-2, 1:-1] + pad[2:, 1:-1] + pad[1:-1, :-2] + pad[1:-1, 2:])


def group_solve(cells, q, nx, ny):
    """Fluxes and outgoing neutrons of the cluster in one group.

    cells: row-major list of dicts with volumes V, sigma (total), self
    (within-group scattering, 1/cm) and resp (cell_response) per ring;
    q: matching list of the other sources per ring (n/cm^3/s, isotropic).
    Unknowns per cell c: phi_c (rings) and out_c:

        Sigma_i V_i phi_i = sum_j V_j (q_j + s_j phi_j) P_ji + in_c P_s,i
        out_c = sum_j V_j (q_j + s_j phi_j) esc_j + in_c P_ss
        in = incoming(out)

    Returns:
        (phi: list of arrays, out: (ny, nx) array).
    """
    nc = len(cells)
    sizes = [len(c["V"]) for c in cells]
    off = np.concatenate([[0], np.cumsum(sizes)])
    nphi = int(off[-1])
    N = nphi + nc
    A = np.zeros((N, N))
    b = np.zeros(N)
    # in_c as a linear map of out: in = W @ out
    W = np.array([incoming(np.eye(nc)[k].reshape(ny, nx)).reshape(-1)
                  for k in range(nc)]).T                  # W[c, k]
    for c, cell in enumerate(cells):
        V = np.asarray(cell["V"], float)
        sig = np.asarray(cell["sigma"], float)
        s = np.asarray(cell["self"], float)
        r = cell["resp"]
        qc = np.asarray(q[c], float)
        rows = slice(off[c], off[c + 1])
        n = sizes[c]
        # collisions: sig_i V_i phi_i - sum_j V_j s_j P_ji phi_j - in P_s,i
        A[rows, rows] = np.diag(sig * V) - (V * s)[None, :] * r["P"].T
        b[rows] = (V * qc) @ r["P"]
        # out_c - sum_j V_j s_j esc_j phi_j - P_ss in_c = sum V q esc
        A[nphi + c, rows] = -(V * s) * r["esc"]
        A[nphi + c, nphi + c] += 1.0
        b[nphi + c] = (V * qc) @ r["esc"]
        for k in range(nc):
            if W[c, k]:
                A[rows, nphi + k] -= W[c, k] * r["P_s"]
                A[nphi + c, nphi + k] -= W[c, k] * r["P_ss"]
    x = np.linalg.solve(A, b)
    phi = [x[off[c]:off[c + 1]] for c in range(nc)]
    return phi, x[nphi:].reshape(ny, nx)


from advent.helpers import annular_tracks
from advent.reference.day19 import collision_probabilities
from advent.library import cluster_eigenvalue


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
