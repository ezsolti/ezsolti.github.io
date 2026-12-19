import numpy as np
from advent.checks.day21 import cell

thermal = lambda bounds, cut=0.625: np.asarray(bounds, dtype=float)[:-1] <= cut * 1.0001   # Steps 1, 2
two_group_k = lambda c: float(np.asarray(c["nu_fission"]) @ np.linalg.solve(
    np.diag(c["total"]) - np.asarray(c["scatter"]).T, c["chi"]))   # Step 5


def rate_factors(regions, volumes, phi, bounds, fuel, cut=0.625):
    """Four factors of the cell from its reaction rates.

    Parameters
    ----------
    regions : list of dict
        Group data of each ring, with "absorption" and "nu_fission" in 1/cm.
    volumes : numpy.ndarray
        Ring areas V_i in cm^2.
    phi : numpy.ndarray
        Flux phi[i, g] of each ring and group.
    bounds : numpy.ndarray
        Group bounds in eV, from high to low.
    fuel : sequence of bool
        True for the fuel rings.
    cut : float, optional
        Thermal cut in eV.

    Returns
    -------
    dict
        {"epsilon": ..., "p": ..., "f": ..., "eta": ...}.
    """
    pass


def disadvantage_factor(phi, volumes, fuel, bounds, cut=0.625):
    """Thermal flux of the water over that of the fuel.

    Parameters
    ----------
    phi : numpy.ndarray
        Flux phi[i, g] of each ring and group.
    volumes : numpy.ndarray
        Ring areas V_i in cm^2.
    fuel : sequence of bool
        True for the fuel rings.
    bounds : numpy.ndarray
        Group bounds in eV.
    cut : float, optional
        Thermal cut in eV.

    Returns
    -------
    float
        The disadvantage factor zeta.
    """
    pass


def homogenize(regions, volumes, phi):
    """Flux-volume weighted group data of the whole cell.

    Parameters
    ----------
    regions : list of dict
        Group data of each ring: "total", "absorption", "nu_fission",
        "dtr" (one value per group) and "scatter" (G x G, from g to h).
    volumes : numpy.ndarray
        Ring areas V_i in cm^2.
    phi : numpy.ndarray
        Flux phi[i, g] of each ring and group.

    Returns
    -------
    dict
        The same keys for the cell, plus "phi", the cell-averaged flux
        of each group.
    """
    pass


def collapse(cell, bounds, chi, cut=0.625):
    """Two-group constants (fast, thermal) of a homogenised cell (given).

    Parameters
    ----------
    cell : dict
        The output of homogenize.
    bounds : numpy.ndarray
        Group bounds in eV.
    chi : numpy.ndarray
        Fission spectrum per group.
    cut : float, optional
        Thermal cut in eV.

    Returns
    -------
    dict
        Two values each for "total", "absorption", "nu_fission", "chi",
        "D" and "phi", and the 2 x 2 "scatter".
    """
    th = thermal(bounds, cut)
    groups = [~th, th]
    phi = np.asarray(cell["phi"], dtype=float)
    out = {"phi": np.array([phi[m].sum() for m in groups])}
    for key in ("total", "absorption", "nu_fission"):
        x = np.asarray(cell[key], dtype=float)
        out[key] = np.array([(x[m] * phi[m]).sum() / phi[m].sum() for m in groups])
    S = np.asarray(cell["scatter"], dtype=float)
    out["scatter"] = np.array([[(S[np.ix_(a, c)] * phi[a][:, None]).sum() / phi[a].sum()
                                for c in groups] for a in groups])
    out["chi"] = np.array([np.asarray(chi)[m].sum() for m in groups])
    out["D"] = 1.0 / (3.0 * out["total"])
    return out



# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
regs, V, phi, chi, k = cell("ours")     # Day 20's converged cell
b = np.array(data["groups"])
fuel = [True] * 3 + [False] * 3
print("k-inf of the cell:", round(k, 5))
print("ring areas (cm^2):", np.round(V, 4))
print("flux per ring, group 0 and the coldest group:")
print(np.round(phi[:, [0, -1]], 3))
f = rate_factors(regs, V, phi, b, fuel)
if f is not None:
    print({q: round(float(x), 4) for q, x in f.items()})
