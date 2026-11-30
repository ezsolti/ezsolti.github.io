"""Day 17 reference: equivalence theory with the Dancoff correction.

Day 16's escape into the lattice's moderator, with Carlvik's two-term P
of the isolated rod,

    P_FM(x) = P (1 - C) / (1 - C (1 - x P)),  P = 4/(x+2) - 3/(x+3),

is again rational with a quadratic denominator:

    P_FM(x) = (1 - C)(x + 6) / (x^2 + (5 + C) x + 6 (1 - C))
            = sum_n beta_n alpha_n / (x + alpha_n),

alpha_1,2 the roots' negatives, alpha_1 + alpha_2 = 5 + C,
alpha_1 alpha_2 = 6 (1 - C), and beta_n alpha_n = (1 - C)(6 - alpha_n) /
(alpha_m - alpha_n). C = 0 gives back (2, 3) and (2, -1). So the rod in
its lattice is still two homogeneous mixtures, with backgrounds
sigma0_n = sigma_b + alpha_n / (N_r lbar), and every group cross section
is a beta-weighted combination of two lookups in a self-shielding table.
This is Stamm'ler's method: a two-term rational approximation of the
rod's collision probability that interpolates tabulated resonance
integrals. Hebert and Marleau generalized it by finding the two terms by
collocation on the escape probability of the real geometry instead
(collocation_coefficients).
"""

import math

import numpy as np

from advent.reference.day12 import ir_group


def dancoff_coefficients(C):
    """Carlvik's two-term alpha_n, beta_n for a rod with Dancoff
    correction C (0 <= C < 1). Returns (alphas, betas)."""
    s = 5.0 + C
    root = math.sqrt(s * s - 24.0 * (1.0 - C))
    a1, a2 = 0.5 * (s - root), 0.5 * (s + root)
    b1 = (1.0 - C) * (6.0 - a1) / ((a2 - a1) * a1)
    b2 = (1.0 - C) * (6.0 - a2) / ((a1 - a2) * a2)
    return (a1, a2), (b1, b2)


def collocation_coefficients(x_points, p_points, C):
    """Two terms fitted to any escape probability (Hebert and Marleau's
    generalization of Stamm'ler's method): the form

        P_FM(x) = ((1 - C) x + d0) / (x^2 + d1 x + d0)

    keeps P(0) = 1 and the black limit (1 - C)/x, and d0, d1 are fixed by
    collocation, P_FM(x_i) = p_i at the two x_points. Its partial
    fractions sum_n beta_n alpha_n/(x + alpha_n) give the terms.

    Returns:
        (alphas, betas); complex pairs if the denominator has no real
        roots (then no table lookup is possible: choose other points).
    """
    (x1, x2), (p1, p2) = x_points, p_points
    # p (x^2 + d1 x + d0) = (1 - C) x + d0  ->  linear in d0, d1
    A = np.array([[p1 - 1.0, p1 * x1], [p2 - 1.0, p2 * x2]])
    y = np.array([(1.0 - C) * x1 - p1 * x1 ** 2,
                  (1.0 - C) * x2 - p2 * x2 ** 2])
    d0, d1 = np.linalg.solve(A, y)
    root = np.sqrt(complex(d1 * d1 - 4.0 * d0))
    a1, a2 = 0.5 * (d1 - root), 0.5 * (d1 + root)
    b1 = (d0 - (1.0 - C) * a1) / ((a2 - a1) * a1)
    b2 = (d0 - (1.0 - C) * a2) / ((a1 - a2) * a2)
    if abs(root.imag) == 0.0:
        return (a1.real, a2.real), (b1.real, b2.real)
    return (a1, a2), (b1, b2)


def ir_table(energy, xs, bounds, sigma0_grid, lam, sigma_pot,
             reactions=("capture", "fission", "total")):
    """Self-shielding table with Day 12's IR flux: {reaction: array of
    shape (len(sigma0_grid), groups)}, the group averages at each sigma0
    for one lambda."""
    return {r: np.array([ir_group(energy, xs, bounds, s0, lam, sigma_pot, r)
                         for s0 in sigma0_grid])
            for r in reactions}


def equivalence(table, sigma0_grid, sigma0s, betas, lam, sigma_pot):
    """Shielded group cross sections of a rod from a table and the
    backgrounds of its rational terms.

    For each term n, the table is interpolated at sigma0_n (linearly in
    ln sigma0), and the group's IR flux is
    phi_n = (lam sigma_p + sigma0_n) / (sigma_a + lam sigma_s + sigma0_n)
    with the interpolated group values. Each reaction is then

        sigma_eff = sum_n beta_n sigma_n phi_n / sum_n beta_n phi_n.

    Returns:
        (xs_eff {reaction: array(G)}, phi array(G)), phi = sum_n beta_n
        phi_n, the group flux per unit lethargy relative to the moderator's.
    """
    lg = np.log(np.asarray(sigma0_grid, dtype=float))

    def at(r, s0):
        t = np.asarray(table[r], dtype=float)
        return np.array([np.interp(math.log(s0), lg, t[:, g])
                         for g in range(t.shape[1])])

    num = {r: 0.0 for r in table}
    flux = 0.0
    for s0, b in zip(sigma0s, betas):
        v = {r: at(r, s0) for r in table}
        sa = v["capture"] + v["fission"]
        ss = v["total"] - sa
        phi = (lam * sigma_pot + s0) / (sa + lam * ss + s0)
        for r in table:
            num[r] = num[r] + b * v[r] * phi
        flux = flux + b * phi
    return {r: num[r] / flux for r in table}, flux


from advent.reference.day12 import ir_group, sigma_p


# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
for C in (0.0, 0.3):
    print("C =", C, "->", dancoff_coefficients(C))
