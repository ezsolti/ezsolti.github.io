"""Day 19 reference: first-flight collision probabilities in an annular cell.

The pin cell becomes a cylinder (the Wigner-Seitz cell of the same area)
cut into annuli: rings of fuel, rings of water. With a flat, isotropic
source in each annulus, P_ij is the probability that a neutron born in i
has its first collision in j; P_i,esc that it leaves the cylinder first.

Along a chord in the plane, a neutron moving out of the plane at polar
angle theta sees the chord stretched by 1/sin theta; integrating the
exponential attenuation over theta turns e^{-tau} into the Bickley function
Ki_3 (Day 14). For a segment of optical length t_a, then a gap g, then a
segment t_b, the neutrons born in a (per unit length of chord, one
direction) that collide in b number

    Ki3(g) - Ki3(g + t_a) - Ki3(g + t_b) + Ki3(g + t_a + t_b),

those born in a that collide in a itself t_a - [Ki3(0) - Ki3(t_a)], and
those that leave through the end of the chord, g further on,
Ki3(g) - Ki3(g + t_a). Summed over the chords with their quadrature
weights (dy), these are V_i Sigma_i P_ij and V_i Sigma_i P_i,esc for one
direction along the chords; the other direction gives the transpose, and
the average of the two directions is the answer:

    V_i Sigma_i P_ij = V_j Sigma_j P_ji        (reciprocity).
"""

import numpy as np

from advent.helpers import ki3_fast


def pair_kernel(ta, tb, gap):
    """Collisions in b of neutrons born in a, gap between them (optical)."""
    return (ki3_fast(gap) - ki3_fast(gap + ta) - ki3_fast(gap + tb)
            + ki3_fast(gap + ta + tb))


def self_kernel(t):
    """Collisions in a segment of the neutrons born in it."""
    t = np.asarray(t, dtype=float)
    return t - (ki3_fast(0.0) - ki3_fast(t))


def escape_kernel(t, gap):
    """Neutrons born in a segment that leave the chord's end, gap away."""
    return ki3_fast(gap) - ki3_fast(gap + t)


def collision_probabilities(tracks, sigma):
    """First-flight P_ij and escape of an annular cylinder.

    Args:
        tracks: helpers.annular_tracks(radii).
        sigma: total (transport) cross section of each annulus (1/cm).

    Returns:
        (P, P_esc): P[i, j] from i to a first collision in j, P_esc[i] to
        the outer surface; P.sum(axis=1) + P_esc = 1.
    """
    s = np.asarray(sigma, dtype=float)
    n = len(s)
    w, reg, ln = tracks["weights"], tracks["regions"], tracks["lengths"]
    tau = np.append(s, 0.0)[reg] * ln          # padding (-1) -> 0
    K, L = tau.shape
    cum = np.concatenate([np.zeros((K, 1)), np.cumsum(tau, axis=1)], axis=1)
    ia, ib = np.triu_indices(L, 1)              # segment a before b
    gap = cum[:, ib] - cum[:, ia + 1]
    A = np.zeros((n + 1, n + 1))               # row/col n: padding
    np.add.at(A, (reg[:, ia], reg[:, ib]),
              w[:, None] * pair_kernel(tau[:, ia], tau[:, ib], gap))
    np.add.at(A, (reg, reg), w[:, None] * self_kernel(tau))
    E = np.zeros(n + 1)
    np.add.at(E, reg, w[:, None] * escape_kernel(tau, cum[:, -1:] - cum[:, 1:]))
    A, E = A[:n, :n], E[:n]
    off = A - np.diag(np.diag(A))
    vsp = np.diag(np.diag(A)) + 0.5 * (off + off.T)
    vs = np.asarray(tracks["volumes"]) * s
    return vsp / vs[:, None], E / vs


import math
from advent.helpers import annular_tracks, ki3_fast, cylinder_escape
from advent.library import wigner_seitz_radii


# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
radii = wigner_seitz_radii(3, 3)        # 3 fuel rings, 3 water rings (cm)
t = annular_tracks(radii)
print("radii:", np.round(radii, 4))
print("chords:", len(t["weights"]), " segments per chord:", t["lengths"].shape[1])
print("first chord, regions:", t["regions"][0], " lengths:", np.round(t["lengths"][0], 4))
