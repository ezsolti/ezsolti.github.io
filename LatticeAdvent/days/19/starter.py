import math
import numpy as np
from advent.helpers import annular_tracks, ki3_fast, cylinder_escape
from advent.library import wigner_seitz_radii

pair_kernel = lambda ta, tb, gap: ki3_fast(gap) - ki3_fast(gap + ta) - ki3_fast(gap + tb) + ki3_fast(gap + ta + tb)   # Step 2
self_kernel = lambda t: np.asarray(t, dtype=float) - (ki3_fast(0.0) - ki3_fast(t))   # Step 2
escape_kernel = lambda t, gap: ki3_fast(gap) - ki3_fast(gap + t)   # Step 2


def collision_probabilities(tracks, sigma):
    """First-flight collision probabilities of an annular cell.

    Parameters
    ----------
    tracks : dict
        Chords from annular_tracks: rings crossed, lengths, weights
        and ring areas.
    sigma : numpy.ndarray
        Total cross section of each ring in one energy group, in 1/cm.

    Returns
    -------
    P : numpy.ndarray
        N x N array, P[i, j] = P_ij.
    P_esc : numpy.ndarray
        Escape probability of each ring through the outer surface.
    """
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
