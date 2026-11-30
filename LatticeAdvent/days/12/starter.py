import math
import numpy as np
from advent.helpers import slowing_down_exact
from advent.reference.day04 import group_average


def ir_flux(energy, xs, sigma0, lam, sigma_p):
    """Goldstein-Cohen intermediate-resonance flux.

    Parameters
    ----------
    energy : numpy.ndarray
        Energies in eV.
    xs : dict
        Pointwise cross sections of the absorber in b, on energy:
        "capture", "fission" and "total".
    sigma0 : float
        Background cross section per absorber atom in b.
    lam : float
        lambda of the absorber, from 0 (WR) to 1 (NR).
    sigma_p : float
        Potential scattering of the absorber in b.

    Returns
    -------
    numpy.ndarray
        phi(E) per unit energy, one value per energy.
    """
    pass


def ir_group(energy, xs, bounds, sigma0, lam, sigma_p, reaction="capture"):
    """Group averages with the IR flux as the weight (given).

    Parameters
    ----------
    energy : numpy.ndarray
        Ascending energy grid in eV that contains every group boundary.
    xs : dict
        Pointwise cross sections of the absorber in b, on energy.
    bounds : numpy.ndarray
        Group boundaries in eV, descending.
    sigma0 : float
        Background cross section per absorber atom in b.
    lam : float or numpy.ndarray
        lambda, one number or one value per group.
    sigma_p : float
        Potential scattering of the absorber in b.
    reaction : str, optional
        The reaction to average. Default "capture".

    Returns
    -------
    numpy.ndarray
        One group value in b per group.
    """
    bounds = np.asarray(bounds, dtype=float)
    lams = np.broadcast_to(np.asarray(lam, dtype=float), (len(bounds) - 1,))
    out = np.empty(len(bounds) - 1)
    for g in range(len(bounds) - 1):
        phi = ir_flux(energy, xs, sigma0, lams[g], sigma_p)
        out[g] = group_average(energy, xs[reaction], bounds[g:g + 2], phi)[0]
    return out


def fit_lambda(energy, xs, bounds, group, sigma0, sigma_p, target,
               reaction="capture", iterations=40):
    """lambda whose IR group value equals a target.

    Parameters
    ----------
    energy, xs, bounds, sigma0, sigma_p, reaction
        As in ir_group.
    group : int
        Index of the group to fit.
    target : float
        The group value to reach in b, e.g. from the exact flux.
    iterations : int, optional
        Number of bisection steps. Default 40.

    Returns
    -------
    float
        lambda in [0, 1]; the closer end if no lambda reaches the target.
    """
    b = np.asarray(bounds, dtype=float)[group:group + 2]

    def miss(lam):
        return ir_group(energy, xs, b, sigma0, lam, sigma_p, reaction)[0] - target

    lo, hi = 0.0, 1.0
    f_lo, f_hi = miss(lo), miss(hi)
    if f_lo * f_hi > 0:
        return lo if abs(f_lo) < abs(f_hi) else hi
    for _ in range(iterations):
        mid = 0.5 * (lo + hi)
        f_mid = miss(mid)
        if f_lo * f_mid <= 0:
            hi, f_hi = mid, f_mid
        else:
            lo, f_lo = mid, f_mid
    return 0.5 * (lo + hi)


def background_sigma0(N, absorber, lam, data):
    """Background cross section of a mixture per absorber atom.

    Parameters
    ----------
    N : dict
        Number densities of one material, {nuclide: 1/(b cm)}.
    absorber : str
        The nuclide being shielded, e.g. "U238".
    lam : dict
        {nuclide: lambda}; a nuclide not listed counts with 1 (NR).
    data : dict
        The evaluation (for the scattering radii).

    Returns
    -------
    float
        sigma0 in b.
    """
    pass


# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
u8 = data["nuclides"]["U238"]
sp = 4 * math.pi * u8["ap"] ** 2
print("U-238 potential scattering:", round(sp, 2), "b")
bounds = data["groups"][12:25]                  # 1000 eV ... 3 eV
E, phi, xs = slowing_down_exact(u8, cell["T_fuel"], 8.0, bounds=bounds)
print(len(E), "points; exact capture per group:",
      np.round(group_average(E, xs["capture"], bounds, phi), 3))
m = (E > 6.2) & (E < 7.2)
curves = {"exact": (E * phi)[m]}
part = {k: v[m] for k, v in xs.items()}
nr = ir_flux(E[m], part, 8.0, 1.0, sp)
if nr is not None:
    curves["NR"] = E[m] * nr
    curves["WR"] = E[m] * ir_flux(E[m], part, 8.0, 0.0, sp)
plot(E[m], curves, title="E phi(E) in the 6.67 eV resonance, sigma0 = 8 b")
