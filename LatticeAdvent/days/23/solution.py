"""Day 23 reference: leakage by the B1 fundamental mode.

A large homogeneous reactor made of our cells has, far from its edges, a
flux phi(r, E) = psi(E) exp(i B.r) and a current J(E) along B. Expanding
the angular flux to first order in direction (P1) gives, per group,

    Sigma_g psi_g - sum_h S0(h->g) psi_h + i B J_g = chi_g,
    3 alpha_g Sigma_g J_g - 3 sum_h S1(h->g) J_h = -i B psi_g     (B1),

alpha = 1 for P1. With J = -i B D psi, D^-1 = 3 diag(alpha Sigma) - 3 S1^T:

    (diag(Sigma) - S0^T + B^2 D) psi = chi,     k = nuSigma_f . psi.

B^2 = 0 is the infinite medium; the critical buckling is the B^2 with
k = 1, found by the secant method (Stamm'ler and Abbate, ch. X). The B1
factor alpha(B, Sigma) makes the streaming exact for an exponential mode
in a medium with isotropic scattering in group g:

    alpha = (1/3) x^2 arctan(x) / (x - arctan(x)),   x = B / Sigma,

and for B^2 < 0 (x = i y) arctan becomes artanh.
"""

import math

import numpy as np


def b1_alpha(B2, sigma):
    """alpha(B^2, Sigma) of the B1 approximation, elementwise in sigma."""
    s = np.asarray(sigma, dtype=float)
    x2 = B2 / s ** 2
    out = np.empty_like(s)
    small = np.abs(x2) < 1e-4
    # series: 1 + 4/15 x^2 - 12/175 x^4
    out[small] = 1.0 + 4.0 / 15.0 * x2[small] - 12.0 / 175.0 * x2[small] ** 2
    big = ~small
    if B2 > 0:
        x = np.sqrt(x2[big])
        a = np.arctan(x)
        out[big] = x * x * a / (3.0 * (x - a))
    elif B2 < 0:
        y = np.sqrt(-x2[big])
        a = np.arctanh(np.minimum(y, 1.0 - 1e-12))
        out[big] = y * y * a / (3.0 * (a - y))
    return out


def b1_spectrum(total, S0, S1, nu_fission, chi, B2, b1=True):
    """Fundamental-mode spectrum at buckling B2 (1/cm^2).

    Args:
        total: Sigma_t per group (not transport corrected).
        S0, S1: P0 and P1 scattering matrices, [g, h] from g to h.
        b1: alpha from b1_alpha if True, alpha = 1 (P1) if False.

    Returns:
        (k, psi, D) with D[g] = (D psi)_g / psi_g, the group diffusion
        coefficient that the mode's current defines.
    """
    t = np.asarray(total, dtype=float)
    alpha = b1_alpha(B2, t) if b1 else np.ones_like(t)
    Dinv = 3.0 * np.diag(alpha * t) - 3.0 * np.asarray(S1, float).T
    D = np.linalg.inv(Dinv)
    A = np.diag(t) - np.asarray(S0, float).T + B2 * D
    psi = np.linalg.solve(A, np.asarray(chi, dtype=float))
    k = float(np.asarray(nu_fission, float) @ psi)
    return k, psi, (D @ psi) / psi


def critical_buckling(total, S0, S1, nu_fission, chi, b1=True, tol=1e-7,
                      max_it=50):
    """B^2 with k = 1 by the secant method, from B^2 = 0 and +-1e-3.

    Returns:
        (B2, k_inf, history of (B2, k)).
    """
    f = lambda B2: b1_spectrum(total, S0, S1, nu_fission, chi, B2, b1)[0]
    k_inf = f(0.0)
    x0, k0 = 0.0, k_inf
    x1 = 1e-3 if k_inf > 1 else -1e-3
    k1 = f(x1)
    hist = [(x0, k0), (x1, k1)]
    for _ in range(max_it):
        if abs(k1 - 1.0) < tol:
            break
        x0, x1 = x1, x1 + (1.0 - k1) * (x1 - x0) / (k1 - k0)
        k0, k1 = k1, f(x1)
        hist.append((x1, k1))
    return x1, k_inf, hist


from advent.checks.day23 import b1_cell


# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
total, S0, S1, nu_fission, chi = b1_cell("ours")   # the homogenised cell
b = np.array(data["groups"])
print("38 groups; total (1/cm) at the top and bottom:",
      round(total[0], 4), round(total[-1], 4))
print("mean cosine of scattering per group, top and bottom:",
      round(S1[0].sum() / S0[0].sum(), 3), round(S1[-1].sum() / S0[-1].sum(), 3))
a = b1_alpha(0.0074, total)
if a is not None:
    print("alpha at B^2 = 0.0074 /cm^2, top and bottom group:",
          np.round(np.asarray(a)[[0, -1]], 5))
