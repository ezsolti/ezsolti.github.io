"""Day 14 reference: escape from the fuel rod.

So far the pin was smeared into one mixture, and the rod entered only as
Day 5's "escape term" 1/(N lbar) added to sigma0. Today that term gets its
origin. A neutron that collides in the fuel at energy E was either sent
there by a collision in the fuel itself, or arrived from the moderator.
With P(E) the probability that a neutron born in the fuel escapes without
a collision, reciprocity turns the second source into P times the fuel's
own total, and the flux in the rod is (per absorber atom, IR form of
Day 12, sigma* = sigma_a + lambda sigma_s + sigma_b)

    phi(E) = [(1 - P) (lambda sigma_p + sigma_b) + P sigma*] / (sigma* E).

Wigner's rational approximation P = 1/(1 + Sigma lbar), with the mean
chord lbar = 4V/S, turns this into Day 12's IR flux with
sigma0 = sigma_b + 1/(N lbar). The exact P of a cylinder
(helpers.cylinder_escape) is up to 18 % larger.
"""

import numpy as np


def mean_chord(volume, surface):
    """Mean chord length 4V/S of a convex body (Cauchy), in cm.

    For an infinite cylinder per unit height V = pi r^2, S = 2 pi r, so
    lbar = 2 r; a sphere gives 4r/3, a slab of thickness d gives 2d."""
    return 4.0 * volume / surface


def wigner_escape(sigma_t, lbar):
    """Wigner's rational escape probability 1/(1 + Sigma_t lbar).

    Args:
        sigma_t: macroscopic total cross section(s) of the body (1/cm).
        lbar: its mean chord (cm).
    """
    return 1.0 / (1.0 + np.asarray(sigma_t, dtype=float) * lbar)


def rod_flux(energy, xs, N_r, sigma_b, lam, sigma_pot, escape):
    """Flux per unit energy in a fuel rod surrounded by a moderator with
    the undisturbed 1/E flux, IR form.

    Args:
        energy: eV.
        xs: pointwise reactions of the absorber (capture, fission, total).
        N_r: absorber number density in the fuel (1/(b cm)).
        sigma_b: the fuel's own background per absorber atom (b), the
            other fuel nuclides (Day 12's background_sigma0).
        lam: lambda of the absorber (one number, or one per energy).
        sigma_pot: the absorber's potential scattering (b).
        escape: function of the macroscopic total (1/cm) returning the
            escape probability, e.g. lambda S: wigner_escape(S, lbar).

    Returns:
        phi(E); 1/E away from resonances.
    """
    e = np.asarray(energy, dtype=float)
    sa = np.asarray(xs["capture"]) + np.asarray(xs["fission"])
    ss = np.asarray(xs["total"]) - sa
    s_star = sa + lam * ss + sigma_b
    p = np.asarray(escape(N_r * s_star), dtype=float)
    return ((1.0 - p) * (lam * sigma_pot + sigma_b) + p * s_star) / (s_star * e)


def resonance_integral(energy, capture, phi, e_low, e_high):
    """int_{e_low}^{e_high} sigma_c(E) phi(E) dE by the trapezoidal rule on
    the points of ``energy`` (ascending) in [e_low, e_high] (b).

    With phi = 1/E and an infinitely dilute absorber this is the resonance
    integral of Day 4; with a shielded flux it is the effective one."""
    e = np.asarray(energy, dtype=float)
    m = (e >= e_low) & (e <= e_high)
    f = np.asarray(capture)[m] * np.asarray(phi)[m]
    return float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(e[m])))


import math
from advent.helpers import cylinder_escape, slowing_down_exact
from advent.pointwise import pointwise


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
