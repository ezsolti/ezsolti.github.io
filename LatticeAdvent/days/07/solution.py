"""Day 7 reference: elastic slowing down on nuclei at rest.

A neutron of energy E scattering elastically (isotropic in the centre of
mass) off a nucleus of mass ratio A at rest leaves with E' uniform on
[alpha E, E], alpha = ((A-1)/(A+1))^2. Group transfer cross sections
follow by weighting the fraction of that interval landing in each group.
The matrices then drive an infinite homogeneous medium slowing-down sweep.
"""

import math

import numpy as np

from advent.reference.day04 import _trapz


def alpha(A):
    """Smallest E'/E after one elastic collision: ((A-1)/(A+1))^2."""
    return ((A - 1.0) / (A + 1.0)) ** 2


def xi(A):
    """Mean lethargy gain per collision, 1 + alpha ln(alpha)/(1-alpha).

    The limit for A = 1 (alpha = 0) is 1.
    """
    a = alpha(A)
    if a == 0.0:
        return 1.0
    return 1.0 + a * math.log(a) / (1.0 - a)


def landing(energy, a, lo, hi):
    """Fraction of the outgoing range [a E, E] that falls in [lo, hi].

    E' is uniform on [a E, E], so the fraction is the overlap length divided
    by (1 - a) E.

    Args:
        energy: incoming energies (eV), scalar or array.
        a: alpha of the target.
        lo, hi: bounds of the destination group (eV).
    """
    e = np.asarray(energy, dtype=float)
    top = np.minimum(e, hi)
    bottom = np.maximum(a * e, lo)
    return np.maximum(top - bottom, 0.0) / ((1.0 - a) * e)


def elastic_matrix(energy, sigma_s, weight, bounds, A):
    """Group-to-group elastic transfer cross sections of one nuclide.

        S[g, h] = int_g sigma_s(E) w(E) landing(E, h) dE / int_g w(E) dE

    Args:
        energy: fine grid (eV), ascending, containing every boundary.
        sigma_s: scattering cross section on ``energy`` (b).
        weight: weight function on ``energy``.
        bounds: group boundaries (eV), descending.
        A: mass ratio of the target (``awr``).

    Returns:
        G x G numpy array (b), row = from, column = to, fastest first.
        Row sums equal the group scattering cross section (up to what lands
        below the lowest boundary).
    """
    e = np.asarray(energy, dtype=float)
    s = np.asarray(sigma_s, dtype=float)
    w = np.asarray(weight, dtype=float)
    a = alpha(A)
    G = len(bounds) - 1
    out = np.zeros((G, G))
    for g in range(G):
        m = (e >= bounds[g + 1]) & (e <= bounds[g])
        eg, sw = e[m], s[m] * w[m]
        norm = _trapz(w[m], eg)
        for h in range(g, G):         # nuclei at rest: never up
            frac = landing(eg, a, bounds[h + 1], bounds[h])
            out[g, h] = _trapz(sw * frac, eg) / norm
    return out


def slowing_down(scatter, total, source):
    """Infinite-medium multigroup flux with downscatter only.

    Balance in group g:
        total_g phi_g = source_g + sum_{g' <= g} scatter[g', g] phi_g'
    solved from the fastest group down (one Gauss-Seidel sweep is exact
    without upscatter).

    Args:
        scatter: G x G macroscopic transfer matrix (1/cm), from -> to.
        total: G macroscopic total cross sections (1/cm).
        source: G source densities.

    Returns:
        numpy array of the G group fluxes.
    """
    S = np.asarray(scatter, dtype=float)
    t = np.asarray(total, dtype=float)
    q = np.asarray(source, dtype=float)
    phi = np.zeros(len(t))
    for g in range(len(t)):
        inscatter = S[:g, g] @ phi[:g]
        phi[g] = (q[g] + inscatter) / (t[g] - S[g, g])
    return phi


from advent.pointwise import fine_grid, pointwise
from advent.reference.day04 import _trapz, weight_function


# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
for name in ("H1", "O16", "U238"):
    A = data["nuclides"][name]["awr"]
    print(name, "A =", A, "alpha =", alpha(A), "xi =", xi(A))

u238 = data["nuclides"]["U238"]
E = np.linspace(1.0, 1000.0, 5)
print("U-238, 10-30 eV landing fractions:", landing(E, alpha(u238["awr"]), 10.0, 30.0))

bounds = np.array(data["groups"])
E = fine_grid(data, cell["T_fuel"])
o16 = data["nuclides"]["O16"]
S = elastic_matrix(E, pointwise(o16, E, cell["T_fuel"])["elastic"],
                   weight_function(E, cell["T_water"]), bounds, o16["awr"])
if S is not None:
    row = 10
    plot(np.arange(len(bounds) - 1), {f"O-16 from group {row}": S[row]},
         title="Where oxygen sends neutrons from group 10 (destination group)")
