import math
import numpy as np
from advent.helpers import annular_tracks
from advent.library import wigner_seitz_radii, micro_ours
from advent.reference.day19 import collision_probabilities
from advent.checks.day19 import regions


def white_boundary(P, P_esc, volumes, sigma, radius):
    """P^w = P + outer(P_esc, P_s) / sum(P_s), with P_s,i = 4 V_i Sigma_i
    P_i,esc / S the collisions of an entering neutron and S = 2 pi radius."""
    pass


def cell_operators(regions, tracks, chi, collision_probabilities):
    """(M, F), each (n G, n G) with index i * G + g: the flux in (i, g) per
    unit flux in (j, h) through scattering h -> g in region j (M) and
    through fission in j born in g (F), via V_j P^w_ji,g / (Sigma_i,g V_i)."""
    pass


def power_iteration(M, F, w, tol=1e-9, max_it=500):
    """A = (I - M)^-1 F once; from x = 1, y = A x, k = w.y / w.x, x = y / k,
    until k changes by less than tol. Return (k, x, history of k)."""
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
