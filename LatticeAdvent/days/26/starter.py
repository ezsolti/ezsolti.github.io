import numpy as np
from advent.reference.day13 import probability_table, table_shielding
from advent.checks.day13 import groups, group_points, params
from advent.reference import day13


def moments(sigma_t, weight, orders, sigma_x=None):
    """Array of sum w sigma_x sigma_t^n / sum w, one per n in orders
    (sigma_x = 1 when None, so M_0 = 1)."""
    pass


def moment_table(m, n_bands, first):
    """(p, sigma), sigma ascending: the N-band Gauss quadrature that keeps the
    moments M_first to M_(first + 2N - 1) given in m. Scale: s = (m[-1]/m[0])^(1/(2N-1)),
    c_k = m[k]/s^k; Hankel solve sum_j a_j c_(k+j) = -c_(k+N) for Q_N's coefficients;
    roots x_b; weights from sum_b w_b x_b^k = c_k (k < N); sigma = s x, p = w sigma^(-first)."""
    pass


def partial_table(p, sigma, mx, first=None):
    """sigma_x per band from sum_b p_b sigma_x,b sigma_b^m = mx[m - first],
    m = first to first + N - 1, first = -(N // 2) by default."""
    pass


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
