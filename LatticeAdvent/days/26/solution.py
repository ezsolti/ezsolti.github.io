"""Bonus day reference: probability tables from moments (Ribon).

Day 13 binned the sampled cross sections of U-238 by sigma_t and averaged
within each bin. Ribon and Maillard (CEA-N-2485, 1986) build the table the
other way round: choose the bands so that the table reproduces moments of
the cross sections exactly. A table of N bands has 2N numbers (p_b and
sigma_b), so it can match 2N moments of the total cross section,

    M_n = <sigma_t^n>,  n = I, I+1, ..., I+2N-1,

where <.> is the lethargy average over the group. Ribon takes I = 1 - N,
so the moments run from 1-N to N: the negative ones fix the table where
the background is small (sigma0 -> 0, the flux ~ 1/sigma_t), the positive
ones where it is large (sigma0 -> infinity, an expansion in sigma_t/sigma0).

The bands are a Gauss quadrature. With c_k = M_{I+k}, k = 0 ... 2N-1, the
moments of the weight sigma^I p(sigma), the abscissae sigma_b are the roots
of the degree-N orthogonal polynomial Q_N(x) = x^N + a_{N-1} x^{N-1} + ...
+ a_0, whose coefficients solve the Hankel system

    sum_j a_j c_{k+j} = -c_{k+N},  k = 0 ... N-1,

and the Gauss weights w_b solve sum_b w_b sigma_b^k = c_k, k = 0 ... N-1.
The band probabilities are p_b = w_b sigma_b^(-I). Ribon and Maillard
reach the same numbers through the Pade approximant of the moment series;
for a positive density all p_b come out positive.

A partial cross section (capture) gets N band values from N mixed moments,

    sum_b p_b sigma_x,b sigma_b^m = <sigma_x sigma_t^m>,
    m = -floor(N/2) ... N - 1 - floor(N/2),

again both negative and positive powers. Day 13's ``table_shielding`` uses
the result unchanged.
"""

import numpy as np


def moments(sigma_t, weight, orders, sigma_x=None):
    """Weighted moments <sigma_x sigma_t^n> / <1> for every n in orders.

    Args:
        sigma_t: total cross section at the points (b).
        weight: the points' weights (lethargy: 1/E on an even grid).
        orders: the powers n (integers, negative allowed).
        sigma_x: a partial cross section at the same points; None for 1,
            which gives the plain moments of sigma_t.

    Returns:
        numpy array, one moment per order (M_0 = 1 when sigma_x is None).
    """
    st = np.asarray(sigma_t, dtype=float)
    w = np.asarray(weight, dtype=float)
    wx = w if sigma_x is None else w * np.asarray(sigma_x, dtype=float)
    norm = w.sum()
    return np.array([np.sum(wx * st ** n) / norm for n in orders])


def moment_table(m, n_bands, first):
    """The N-band table that reproduces 2N moments of sigma_t.

    Args:
        m: the moments M_first ... M_(first + 2N - 1) (length 2N).
        n_bands: N.
        first: I, the lowest power (Ribon: 1 - N).

    Returns:
        (p, sigma) as numpy arrays, sigma ascending, with
        sum_b p_b sigma_b^n = M_n for every n in the range.
    """
    N = int(n_bands)
    c = np.asarray(m, dtype=float)[:2 * N]
    # Work in sigma / s with s the geometric step of the moments: the
    # Hankel matrix then has entries of order one.
    s = (c[-1] / c[0]) ** (1.0 / (2 * N - 1)) if N > 1 else c[1] / c[0]
    cs = c / s ** np.arange(2 * N)
    H = np.array([cs[k:k + N] for k in range(N)])
    a = np.linalg.solve(H, -cs[N:2 * N])
    x = np.sort(np.roots(np.r_[1.0, a[::-1]]).real)
    w = np.linalg.solve(np.vander(x, N, increasing=True).T, cs[:N])
    sigma = x * s
    return w * sigma ** (-first), sigma


def partial_table(p, sigma, mx, first=None):
    """Band values of a partial cross section from N mixed moments.

    Args:
        p, sigma: the table (N bands).
        mx: <sigma_x sigma_t^m> for m = first ... first + N - 1.
        first: the lowest power, default -floor(N/2) (Ribon).

    Returns:
        numpy array sigma_x,b, with sum_b p_b sigma_x,b sigma_b^m = mx_m.
    """
    p = np.asarray(p, dtype=float)
    sigma = np.asarray(sigma, dtype=float)
    N = len(p)
    first = -(N // 2) if first is None else first
    # Scale the powers again, so that the Vandermonde system stays sane.
    s = np.sqrt(sigma.min() * sigma.max())
    m = np.arange(first, first + N)
    V = (sigma[None, :] / s) ** m[:, None]
    y = np.linalg.solve(V, np.asarray(mx, dtype=float)[:N] / s ** m)
    return y / p


from advent.reference.day13 import probability_table, table_shielding
from advent.checks.day13 import groups, group_points, params
from advent.reference import day13


# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
idx, b = groups()
g = idx[-1]                                     # 200-450 eV, Day 13's ladders
st, sc, w, _ = group_points(vars(day13), b[g + 1], b[g])
print(len(st), "points, sigma_t from", round(st.min(), 1), "to", round(st.max()), "b")
M = moments(st, w, range(-3, 5))
print("moments -3 ... 4:", M)
table = moment_table(moments(st, w, range(-3, 5)), 4, -3)
if table is not None:
    p, s = table
    print("4 bands: p =", p, "sigma_t =", s)
