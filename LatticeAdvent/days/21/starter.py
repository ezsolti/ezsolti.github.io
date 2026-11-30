import numpy as np
from advent.checks.day21 import cell


def rate_factors(regions, volumes, phi, bounds, fuel, cut=0.625):
    """eps = nuF / nuF_th, p = A_th / A, f = A_th,fuel / A_th,
    eta = nuF_th / A_th,fuel, rates summed over rings (volume times
    cross section times flux) and groups below cut (eV) for _th."""
    pass


def disadvantage_factor(phi, volumes, fuel, bounds, cut=0.625):
    """Volume-averaged thermal flux of the moderator rings over that of the
    fuel rings."""
    pass


def homogenize(regions, volumes, phi):
    """Flux-volume weighted total, absorption, nu_fission, dtr per group;
    scatter[g, h] weighted with the flux of g; phi = sum V phi / sum V."""
    pass


def collapse(cell, bounds, chi, cut=0.625):
    """Two groups (fast, thermal): flux-weighted total, absorption,
    nu_fission; scatter[G, H] weighted with the flux of the source groups;
    chi summed; D = 1 / (3 total); phi summed."""
    pass


def two_group_k(c):
    """Solve (diag(total) - scatter^T) phi = chi; k = nu_fission . phi."""
    pass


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
