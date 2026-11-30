import math
import numpy as np
from advent.checks.day23 import b1_cell


def b1_alpha(B2, sigma):
    """alpha = x^2 arctan(x) / (3 (x - arctan x)), x = B / Sigma, per group;
    artanh for B2 < 0; the series 1 + 4x^2/15 - 12x^4/175 for small x^2."""
    pass


def b1_spectrum(total, S0, S1, nu_fission, chi, B2, b1=True):
    """D = (3 diag(alpha total) - 3 S1^T)^-1 (alpha = 1 if not b1);
    solve (diag(total) - S0^T + B2 D) psi = chi; k = nu_fission . psi.
    Return (k, psi, (D psi) / psi)."""
    pass


def critical_buckling(total, S0, S1, nu_fission, chi, b1=True, tol=1e-7,
                      max_it=50):
    """Secant method on B2 from 0 and +-1e-3 (the sign of k_inf - 1) until
    |k - 1| < tol. Return (B2, k_inf, history of (B2, k))."""
    pass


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
