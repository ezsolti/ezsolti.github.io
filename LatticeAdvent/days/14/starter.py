import math
import numpy as np
from advent.helpers import cylinder_escape, slowing_down_exact
from advent.pointwise import pointwise

mean_chord = lambda volume, surface: 4 * volume / surface   # Step 1
wigner_escape = lambda sigma_t, lbar: 1 / (1 + np.asarray(sigma_t) * lbar)   # Step 2


def rod_flux(energy, xs, N_r, sigma_b, lam, sigma_p, escape):
    """IR flux in a fuel rod in an infinite moderator with a 1/E flux.

    Parameters
    ----------
    energy : numpy.ndarray
        Energies in eV.
    xs : dict
        Pointwise cross sections of U-238 in b, on energy:
        "capture", "fission" and "total".
    N_r : float
        Number density of U-238 in the fuel in 1/(b cm).
    sigma_b : float
        Background of the other fuel nuclides per U-238 atom in b.
    lam : float
        lambda of U-238 (Day 12).
    sigma_p : float
        Potential scattering of U-238 in b.
    escape : callable
        Escape probability as a function of the macroscopic total
        cross section in 1/cm, e.g. lambda S: wigner_escape(S, lbar).

    Returns
    -------
    numpy.ndarray
        phi(E) per unit energy, one value per energy.
    """
    pass


def resonance_integral(energy, capture, phi, e_low, e_high):
    """Integral of capture * phi dE from e_low to e_high (given).

    Parameters
    ----------
    energy : numpy.ndarray
        Ascending energy grid in eV.
    capture, phi : numpy.ndarray
        Capture cross section in b and flux, on energy.
    e_low, e_high : float
        Limits of the integral in eV.

    Returns
    -------
    float
        The integral in b.
    """
    m = (energy >= e_low) & (energy <= e_high)
    f = capture[m] * phi[m]
    return float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(energy[m])))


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
