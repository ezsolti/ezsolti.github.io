import math
import numpy as np
from advent.helpers import cylinder_escape, lattice_dancoff
from advent.reference.day12 import sigma_p

moderator_sigma = lambda N, data: sum(n * sigma_p(data["nuclides"][m]) for m, n in N.items())   # Step 1
lattice_escape = lambda p, x, C: np.asarray(p) * (1 - C) / (1 - C * (1 - np.asarray(x) * np.asarray(p)))   # Step 3


def sauer_dancoff(r, pitch, sigma_m, lattice="square"):
    """Sauer's approximation of the Dancoff correction.

    Parameters
    ----------
    r : float
        Radius of the rod in cm.
    pitch : float
        Pitch of the lattice in cm.
    sigma_m : float
        Macroscopic cross section of the moderator in 1/cm.
    lattice : str, optional
        "square" (default) or "hex".

    Returns
    -------
    float
        The Dancoff correction C.
    """
    pass


# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
from advent.reference.day01 import number_densities
N = number_densities(cell, data)
sm = moderator_sigma(N["water"], data)
print("Sigma_m of the water:", sm, "/cm")
if sm is not None:
    print("Carlvik's direct Dancoff of our cell:",
          round(lattice_dancoff(cell["r_fuel"], cell["pitch"], sm), 4))
    c = sauer_dancoff(cell["r_fuel"], cell["pitch"], sm)
    print("Sauer:", c)
