import math
import numpy as np
from advent.helpers import annular_tracks, ki3_fast, cylinder_escape
from advent.library import wigner_seitz_radii


def pair_kernel(ta, tb, gap):
    """Ki3(gap) - Ki3(gap + ta) - Ki3(gap + tb) + Ki3(gap + ta + tb)."""
    pass


def self_kernel(t):
    """t - (Ki3(0) - Ki3(t))."""
    pass


def escape_kernel(t, gap):
    """Ki3(gap) - Ki3(gap + t)."""
    pass


def collision_probabilities(tracks, sigma):
    """(P, P_esc) of an annular cylinder: sum the kernels over the chords of
    tracks (weights, regions, lengths), symmetrise the pair part, divide each row
    by V_i Sigma_i."""
    pass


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
