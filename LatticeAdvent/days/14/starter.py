import math
import numpy as np
from advent.helpers import cylinder_escape, slowing_down_exact
from advent.pointwise import pointwise


def mean_chord(volume, surface):
    """Mean chord length 4V/S of a convex body (cm)."""
    pass


def wigner_escape(sigma_t, lbar):
    """Wigner's rational escape probability 1/(1 + sigma_t lbar); sigma_t in 1/cm, may be an array."""
    pass


def rod_flux(energy, xs, N_r, sigma_b, lam, sigma_p, escape):
    """IR flux in the rod: ((1 - P)(lam sigma_p + sigma_b) + P s) / (s E), s = sigma_a + lam sigma_s + sigma_b,
    P = escape(N_r * s)."""
    pass


def resonance_integral(energy, capture, phi, e_low, e_high):
    """Trapezoidal integral of capture * phi dE over the points of energy in [e_low, e_high] (b)."""
    pass


# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
r = cell["r_fuel"]
print("radius", r, "cm; exact P_esc at Sigma_t = 1/cm:",
      round(float(cylinder_escape(1.0, r)), 4))
lbar = mean_chord(math.pi * r ** 2, 2 * math.pi * r)
if lbar is not None and wigner_escape(1.0, lbar) is not None:
    x = np.geomspace(0.01, 100.0, 81)                  # Sigma_t lbar
    plot(x, {"exact": cylinder_escape(x / lbar, r),
             "Wigner": wigner_escape(x / lbar, lbar)},
         logx=True, logy=True, title="Escape probability from the rod")
