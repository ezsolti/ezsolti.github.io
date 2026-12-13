import numpy as np
from advent.helpers import cylinder_escape
from advent.reference.day12 import ir_flux

bell_factor = lambda x, p: np.asarray(x) * np.asarray(p) / (1 - np.asarray(p))   # Step 1


def rational_escape(sigma_t, lbar, alphas, betas):
    """Rational escape probability with any number of terms.

    Parameters
    ----------
    sigma_t : numpy.ndarray
        Macroscopic total cross sections of the body in 1/cm.
    lbar : float
        Mean chord of the body in cm.
    alphas, betas : sequence of float
        The coefficients alpha_n and beta_n, e.g. (2, 3) and (2, -1).

    Returns
    -------
    numpy.ndarray
        P, one value per sigma_t.
    """
    pass


def equivalent_flux(energy, xs, N_r, sigma_b, lam, sigma_p, lbar, alphas, betas):
    """Flux in the rod as a sum of homogeneous IR fluxes.

    Parameters
    ----------
    energy : numpy.ndarray
        Energies in eV.
    xs : dict
        Pointwise cross sections of U-238 in b, on energy.
    N_r : float
        Number density of U-238 in the fuel in 1/(b cm).
    sigma_b : float
        Background of the other fuel nuclides per U-238 atom in b.
    lam : float
        lambda of U-238.
    sigma_p : float
        Potential scattering of U-238 in b.
    lbar : float
        Mean chord of the rod in cm.
    alphas, betas : sequence of float
        The coefficients of the rational escape probability.

    Returns
    -------
    numpy.ndarray
        phi(E), one value per energy.
    """
    pass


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
