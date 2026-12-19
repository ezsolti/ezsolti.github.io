"""Day 21 reference: what the cell says.

The converged ring fluxes phi[i, g] hold everything a lattice code passes
on: reaction rates (hence the four factors, now as exact rate ratios), the
spectrum in each material, the disadvantage factor, and cell-averaged
group constants. Flux-volume weighting preserves every reaction rate of
the cell, so homogenised and collapsed data give back the same k-inf.
"""

import numpy as np


def thermal(bounds, cut=0.625):
    """True for the thermal groups: upper bound at most cut (eV); the factor
    1.0001 allows for rounding in the stored bounds."""
    return np.asarray(bounds, dtype=float)[:-1] <= cut * 1.0001


def rate_factors(regions, volumes, phi, bounds, fuel, cut=0.625):
    """Four factors from reaction rates with a thermal cut (eV):
    eps = nuF / nuF_th, p = A_th / A, f = A_th,fuel / A_th,
    eta = nuF_th / A_th,fuel; their product is nuF / A = k-inf."""
    b = np.asarray(bounds, dtype=float)
    t = b[:-1] <= cut * 1.0001
    ab = np.array([v * np.asarray(r["absorption"]) * p
                   for r, v, p in zip(regions, volumes, phi)])
    nf = np.array([v * np.asarray(r["nu_fission"]) * p
                   for r, v, p in zip(regions, volumes, phi)])
    m = np.asarray(fuel, dtype=bool)
    a_th, a_th_f, nf_th = ab[:, t].sum(), ab[m][:, t].sum(), nf[:, t].sum()
    return {"epsilon": float(nf.sum() / nf_th),
            "p": float(a_th / ab.sum()), "f": float(a_th_f / a_th),
            "eta": float(nf_th / a_th_f)}


def disadvantage_factor(phi, volumes, fuel, bounds, cut=0.625):
    """Volume-averaged thermal flux of the moderator over that of the
    fuel (> 1 when the fuel's flux is depressed)."""
    b = np.asarray(bounds, dtype=float)
    t = b[:-1] <= cut * 1.0001
    v = np.asarray(volumes, dtype=float)
    th = np.asarray(phi, dtype=float)[:, t].sum(axis=1)
    m = np.asarray(fuel, dtype=bool)
    return float((th[~m] @ v[~m] / v[~m].sum()) / (th[m] @ v[m] / v[m].sum()))


def homogenize(regions, volumes, phi):
    """Flux-volume weighted cell data in every group.

    X_g = sum_i V_i phi_i,g X_i,g / sum_i V_i phi_i,g for total,
    absorption, nu_fission and dtr; scatter[g, h] weighted with the flux
    of the source group g. Also returns phi, the cell-averaged flux
    sum_i V_i phi_i,g / sum_i V_i.
    """
    v = np.asarray(volumes, dtype=float)
    p = np.asarray(phi, dtype=float)
    w = v[:, None] * p                                   # [i, g]
    ws = w.sum(axis=0)
    out = {}
    for key in ("total", "absorption", "nu_fission", "dtr"):
        if key in regions[0]:
            x = np.array([np.asarray(r[key], float) for r in regions])
            out[key] = (w * x).sum(axis=0) / ws
    S = sum(wi[:, None] * np.asarray(r["scatter"], float)
            for wi, r in zip(w, regions))
    out["scatter"] = S / ws[:, None]
    out["phi"] = ws / v.sum()
    return out


def collapse(cell, bounds, chi, cut=0.625):
    """Two-group constants (1 fast, 2 thermal) of a homogenised cell.

    With phi_g the cell flux: X_G = sum_{g in G} X_g phi_g / sum phi_g for
    total, absorption, nu_fission; scatter[G, H] = sum_{g in G, h in H}
    S[g, h] phi_g / sum_{g in G} phi_g; chi_G = sum_{g in G} chi_g;
    D_G = 1 / (3 Sigma_tr,G) with Sigma_tr the (transport-corrected) total.

    Returns:
        dict of 2-arrays (total, absorption, nu_fission, chi, D, phi) and
        the 2 x 2 scatter.
    """
    b = np.asarray(bounds, dtype=float)
    th = b[:-1] <= cut * 1.0001
    groups = [~th, th]
    phi = np.asarray(cell["phi"], dtype=float)
    out = {"phi": np.array([phi[m].sum() for m in groups])}
    for key in ("total", "absorption", "nu_fission"):
        x = np.asarray(cell[key], dtype=float)
        out[key] = np.array([(x[m] * phi[m]).sum() / phi[m].sum()
                             for m in groups])
    S = np.asarray(cell["scatter"], dtype=float)
    out["scatter"] = np.array([[(S[np.ix_(a, c)] * phi[a][:, None]).sum()
                                / phi[a].sum() for c in groups]
                               for a in groups])
    chi = np.asarray(chi, dtype=float)
    out["chi"] = np.array([chi[m].sum() for m in groups])
    out["D"] = 1.0 / (3.0 * out["total"])
    return out


def two_group_k(c):
    """k-inf of two-group data: removal A = diag(Sigma_t) - S^T,
    A phi = chi, k = nuSigma_f . phi."""
    A = np.diag(np.asarray(c["total"], float)) - np.asarray(c["scatter"],
                                                           float).T
    phi = np.linalg.solve(A, np.asarray(c["chi"], dtype=float))
    return float(np.asarray(c["nu_fission"], float) @ phi)


from advent.checks.day21 import cell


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
