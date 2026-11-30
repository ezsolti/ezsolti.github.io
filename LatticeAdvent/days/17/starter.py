import math
import numpy as np
from advent.reference.day12 import ir_group, sigma_p


def dancoff_coefficients(C):
    """alphas, betas of Carlvik's two terms for a rod with Dancoff correction C:
    alphas are the roots of a^2 - (5 + C) a + 6 (1 - C),
    beta_n alpha_n = (1 - C)(6 - alpha_n) / (alpha_m - alpha_n)."""
    pass


def ir_table(energy, xs, bounds, sigma0_grid, lam, sigma_pot,
             reactions=("capture", "fission", "total")):
    """{reaction: array [sigma0, group]} of IR group averages (Day 12's ir_group)."""
    pass


def equivalence(table, sigma0_grid, sigma0s, betas, lam, sigma_pot):
    """(xs_eff, phi): look up each sigma0_n (linear in ln sigma0), weight each
    term by beta_n times its IR group flux, divide by the summed flux."""
    pass


def collocation_coefficients(x_points, p_points, C):
    """alphas, betas of ((1 - C) x + d0) / (x^2 + d1 x + d0) through the two points
    (x_i, p_i): solve the 2 x 2 linear system for d0, d1, then the partial fractions."""
    pass


# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
for C in (0.0, 0.3):
    print("C =", C, "->", dancoff_coefficients(C))
