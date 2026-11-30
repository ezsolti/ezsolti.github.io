"""Day 5 reference: Bondarenko self-shielding tables (narrow resonance)."""

import numpy as np

from .day04 import group_average, weight_function

#: Background cross sections (b) of the tables, infinite dilution last.
SIGMA0_GRID = [1.0, 10.0, 30.0, 100.0, 300.0, 1e3, 1e4, 1e10]


def nr_flux(energy, total, sigma0, weight):
    """Narrow-resonance flux of the absorber diluted in a background sigma0.

    phi(E) = w(E) * sigma0 / (sigma_t(E) + sigma0): the smooth spectrum w
    (1/E in the slowing-down range) depressed where the absorber's total
    cross section is large compared with the background. Normalised so that
    phi -> w far from resonances (sigma_t << sigma0).
    """
    t = np.asarray(total, dtype=float)
    return np.asarray(weight, dtype=float) * sigma0 / (t + sigma0)


def bondarenko(energy, xs, bounds, sigma0, weight):
    """Self-shielded group cross sections of one nuclide at one sigma0.

    Args:
        energy: fine grid (eV), containing every boundary.
        xs: pointwise reactions of the absorber, including ``total``.
        bounds: group boundaries (eV), descending.
        sigma0: background cross section per absorber atom (b).
        weight: smooth spectrum on ``energy`` (Day 4 weight function).

    Returns:
        ``{reaction: array(G)}`` for every reaction in ``xs``.
    """
    phi = nr_flux(energy, xs["total"], sigma0, weight)
    return {r: group_average(energy, v, bounds, phi) for r, v in xs.items()}


def bondarenko_table(energy, xs, bounds, temperature_spectrum,
                     sigma0_grid=SIGMA0_GRID):
    """Tables sigma_g(sigma0) for every reaction: arrays [n_sigma0, G]."""
    w = weight_function(energy, temperature_spectrum)
    rows = [bondarenko(energy, xs, bounds, s0, w) for s0 in sigma0_grid]
    return {r: np.array([row[r] for row in rows]) for r in xs}


def shielding_factors(table):
    """Bondarenko f-factors f = sigma_g(sigma0) / sigma_g(infinite dilution).

    The last row of each table is infinite dilution. Groups where the
    infinite-dilution value is zero get f = 1.
    """
    out = {}
    for r, t in table.items():
        inf = t[-1]
        safe = np.where(inf > 0, inf, 1.0)
        out[r] = np.where(inf > 0, t / safe, 1.0)
    return out
