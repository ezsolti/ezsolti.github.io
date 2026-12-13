"""Day 15 reference: Carlvik's two-term rational escape probability.

Wigner's 1/(1 + x), x = Sigma lbar, is the simplest rational function with
the right limits. A sum of such terms keeps the property that makes it
useful (each term turns the rod into a homogeneous mixture) and can follow
the exact curve much better:

    P(x) = sum_n beta_n alpha_n / (x + alpha_n),   sum_n beta_n = 1.

Carlvik's choice for a cylinder is alpha = (2, 3), beta = (2, -1). Put into
Day 14's rod flux, P of this form gives a beta-weighted sum of Day 12's IR
fluxes, one per term, each with its own background
sigma0_n = sigma_b + alpha_n / (N_r lbar). That is equivalence theory.
"""

import numpy as np

from advent.reference.day12 import ir_flux

#: Carlvik's two-term coefficients for a cylinder; Wigner is ((1,), (1,)).
CARLVIK = ((2.0, 3.0), (2.0, -1.0))
WIGNER = ((1.0,), (1.0,))


def rational_escape(sigma_t, lbar, alphas, betas):
    """Rational escape probability sum_n beta_n alpha_n / (Sigma lbar +
    alpha_n). Wigner: alphas = betas = (1,); Carlvik: (2, 3), (2, -1).

    Args:
        sigma_t: macroscopic total(s) of the body (1/cm), any shape.
        lbar: mean chord (cm).
    """
    x = np.asarray(sigma_t, dtype=float) * lbar
    return sum(b * a / (x + a) for a, b in zip(alphas, betas))


def bell_factor(x, p):
    """The Bell factor a that makes Wigner's form a/(x + a) exact at x:
    a = x P / (1 - P). Constant a would mean one term is enough."""
    x = np.asarray(x, dtype=float)
    p = np.asarray(p, dtype=float)
    return x * p / (1.0 - p)


def equivalent_flux(energy, xs, N_r, sigma_b, lam, sigma_pot, lbar,
                    alphas, betas):
    """The rod flux of a rational escape probability as a sum of
    homogeneous IR fluxes:

        phi = sum_n beta_n phi_IR(sigma0_n),
        sigma0_n = sigma_b + alpha_n / (N_r lbar).
    """
    return sum(b * ir_flux(energy, xs, sigma_b + a / (N_r * lbar), lam,
                           sigma_pot)
               for a, b in zip(alphas, betas))


from advent.helpers import cylinder_escape


# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
x = np.geomspace(0.01, 100.0, 81)                 # Sigma_t lbar, with lbar = 1
exact = cylinder_escape(x, 0.5)
plot(x, {"Bell factor a": bell_factor(x, exact)}, logx=True,         # Step 1
     title="Bell factor of the exact cylinder")
if rational_escape(1.0, 1.0, [1.0], [1.0]) is not None:
    plot(x, {"Wigner": rational_escape(x, 1.0, [1.0], [1.0]) / exact - 1,
             "Carlvik": rational_escape(x, 1.0, [2.0, 3.0], [2.0, -1.0]) / exact - 1},
         logx=True, title="Rational escape probabilities: relative error")
