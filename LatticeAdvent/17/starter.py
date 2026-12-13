import math
import numpy as np
from advent.reference.day12 import ir_group, sigma_p

def lattice_terms(C):
    """Two rational terms of the escape probability of a rod in a lattice.

    Parameters
    ----------
    C : float
        Dancoff correction of the lattice, 0 <= C < 1 (Day 16).

    Returns
    -------
    alphas : tuple of float
        The two alpha_n, smallest first.
    betas : tuple of float
        The two beta_n.
    """
    pass

def ir_table(energy, xs, bounds, sigma0_grid, lam, sigma_pot,
             reactions=("capture", "fission", "total")):
    """Self-shielding table with the IR flux (given).

    Parameters
    ----------
    energy, xs, bounds, lam, sigma_pot
        As in Day 12's ir_group.
    sigma0_grid : numpy.ndarray
        The backgrounds of the table in b.
    reactions : tuple of str, optional
        The reactions to tabulate.

    Returns
    -------
    dict
        {reaction: array of shape (len(sigma0_grid), number of groups)}.
    """
    return {r: np.array([ir_group(energy, xs, bounds, s0, lam, sigma_pot, r)
                         for s0 in sigma0_grid])
            for r in reactions}

def equivalence(table, sigma0_grid, sigma0s, betas, lam, sigma_pot):
    """Shielded group cross sections of a rod from a table.

    Parameters
    ----------
    table : dict
        The table from ir_table.
    sigma0_grid : numpy.ndarray
        Its backgrounds in b.
    sigma0s : sequence of float
        The backgrounds sigma_0,n of the rod's terms in b.
    betas : sequence of float
        Their weights beta_n.
    lam : float
        lambda of the absorber.
    sigma_pot : float
        Potential scattering of the absorber in b.

    Returns
    -------
    xs_eff : dict
        {reaction: shielded group values in b}.
    phi : numpy.ndarray
        Group flux per unit lethargy, relative to the moderator's.
    """
    pass

# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
for C in (0.0, 0.3):
    print("C =", C, "->", lattice_terms(C))
