"""Day 20 reference: closing the cell and iterating on the fission source.

Day 19's P_ij are first-flight probabilities of an isolated cylinder: a
neutron that reaches the surface is lost. In the lattice it enters a
neighbour, and an identical neighbour sends one back. The white boundary
returns every escaping neutron isotropically and uniformly over the surface.
By reciprocity an entering neutron collides in i with

    P_si = 4 V_i Sigma_i P_i,esc / S,     P_ss = 1 - sum_i P_si,

and the returns repeat until a collision:

    P^w_ij = P_ij + P_i,esc P_sj / (1 - P_ss).

With P^w per group the balance of collisions,

    Sigma_i V_i phi_i,g = sum_j V_j P^w_ji,g Q_j,g,
    Q_j,g = sum_h S_j(h -> g) phi_j,h + chi_g sum_h nuSigma_f,j,h phi_j,h / k,

is linear in the fluxes: phi = M phi + F phi / k. The scattering part is
solved directly, (I - M) y = F x, and the fission source is power-iterated.
"""

import math

import numpy as np


def surface_collisions(volumes, sigma, P_esc, radius):
    """P_s,i = 4 V_i Sigma_i P_i,esc / S, S = 2 pi radius: first collisions
    of a neutron entering through the white surface (reciprocity)."""
    return 4 * np.asarray(volumes, float) * np.asarray(sigma, float) \
        * np.asarray(P_esc, float) / (2 * math.pi * radius)


def white_boundary(P, P_esc, volumes, sigma, radius):
    """P^w of a cylinder of the given radius closed by a white surface."""
    ps = surface_collisions(volumes, sigma, P_esc, radius)
    return np.asarray(P, float) + np.outer(P_esc, ps) / ps.sum()


def cell_operators(regions, tracks, chi, collision_probabilities):
    """Scattering and fission operators of the closed cell.

    Unknowns are phi[i, g] flattened as i * G + g. Row (i, g) of M holds
    the flux in (i, g) per unit flux in (j, h) through scattering h -> g in
    j: V_j P^w_ji,g / (Sigma_i,g V_i) S_j(h -> g); F likewise with
    chi_g nuSigma_f,j,h.

    Returns:
        (M, F) as (n G, n G) arrays.
    """
    V = np.asarray(tracks["volumes"], dtype=float)
    n, G = len(regions), len(chi)
    T = np.array([np.asarray(r["total"], float) for r in regions])
    S = [np.asarray(r["scatter"], float) for r in regions]
    nf = np.array([np.asarray(r["nu_fission"], float) for r in regions])
    chi = np.asarray(chi, dtype=float)
    M = np.zeros((n, G, n, G))
    F = np.zeros((n, G, n, G))
    R = tracks["radii"][-1]
    for g in range(G):
        P, E = collision_probabilities(tracks, T[:, g])
        PW = white_boundary(P, E, V, T[:, g], R)
        C = V[:, None] * PW / (T[:, g] * V)[None, :]     # C[j, i]
        for j in range(n):
            M[:, g, j, :] += C[j][:, None] * S[j][:, g][None, :]
            F[:, g, j, :] += C[j][:, None] * chi[g] * nf[j][None, :]
    return M.reshape(n * G, n * G), F.reshape(n * G, n * G)


def power_iteration(M, F, w, tol=1e-9, max_it=500):
    """Fundamental mode of phi = M phi + F phi / k.

    A = (I - M)^-1 F once; then x <- A x / k with k = w.(A x) / w.x, w
    the production weights (V_i nuSigma_f,i,g flattened), from x = 1 until
    k changes by less than tol.

    Returns:
        (k, x, history) with history the k of every iteration.
    """
    A = np.linalg.solve(np.eye(len(M)) - np.asarray(M), np.asarray(F))
    w = np.asarray(w, dtype=float)
    x, k, hist = np.ones(len(M)), 1.0, []
    for _ in range(max_it):
        y = A @ x
        k_new = float(w @ y / (w @ x))
        hist.append(k_new)
        x = y / k_new
        if abs(k_new - k) < tol:
            k = k_new
            break
        k = k_new
    return k, x, hist


from advent.helpers import annular_tracks
from advent.library import wigner_seitz_radii, micro_ours
from advent.reference.day19 import collision_probabilities
from advent.checks.day19 import regions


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
