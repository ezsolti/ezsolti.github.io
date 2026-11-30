import numpy as np
from advent.helpers import cylinder_escape
from advent.reference.day12 import ir_flux


def rational_escape(sigma_t, lbar, alphas, betas):
    """sum_n beta_n alpha_n / (sigma_t lbar + alpha_n); sigma_t may be an array."""
    pass


def bell_factor(x, p):
    """The a that makes a / (x + a) equal to p at x = sigma_t lbar: a = x p / (1 - p)."""
    pass


def equivalent_flux(energy, xs, N_r, sigma_b, lam, sigma_p, lbar, alphas, betas):
    """sum_n beta_n ir_flux(energy, xs, sigma_b + alpha_n / (N_r lbar), lam, sigma_p)."""
    pass


# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
x = np.geomspace(0.01, 100.0, 81)                 # Sigma_t lbar, with lbar = 1
exact = cylinder_escape(x, 0.5)
if rational_escape(1.0, 1.0, [1.0], [1.0]) is not None:
    plot(x, {"Wigner": rational_escape(x, 1.0, [1.0], [1.0]) / exact - 1,
             "Carlvik": rational_escape(x, 1.0, [2.0, 3.0], [2.0, -1.0]) / exact - 1},
         logx=True, title="Rational escape probabilities: relative error")
