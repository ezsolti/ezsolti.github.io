"""Day 18 reference: the cell library.

Everything so far went into four factors. From today the cell is described
the way a lattice code sees it: per region, per group, a total cross
section, an absorption, a production nu Sigma_f, a scattering matrix
Sigma_s(g -> h) and a fission spectrum chi. Three things are new.

Inelastic scattering. Until now the inelastic cross section was lumped with
elastic scattering, as if a neutron that excites U-238 lost only the few
per mille an elastic collision takes. In reality it loses most of its
energy. Weisskopf's evaporation model, the pioneers' tool for it: the
nucleus is a hot drop with temperature theta = sqrt(E/a), a = A/10 per MeV,
and boils off the neutron with the spectrum

    f(E') = E'/theta^2 exp(-E'/theta),   0 <= E' <= E (renormalised).

The transport correction. The collision-probability days treat scattering
as isotropic in the lab. A forward-peaked scatter moves the neutron less
than an isotropic one, which is mimicked by removing the forward part,
Delta_tr = mu_bar Sigma_s, from the total and from the self-scatter alike:

    Sigma_tr = Sigma_t - Delta_tr,   Sigma_s(g -> g) -> Sigma_s(g -> g) - Delta_tr.

Absorption and the removal from the group are unchanged; only the
streaming between regions feels it. In an infinite homogeneous medium it
changes nothing at all.

The mean cosine. 2/(3A) is the lab mean cosine of scattering that is
isotropic in the centre of mass off a nucleus at rest: the slowing-down
range. Above it heavy nuclei scatter forward in the centre of mass; for a
linearly anisotropic CM distribution with mean mu_c the lab mean is exactly
(Szatmary, eq. 42.14)

    mu_lab = 2/(3A) + mu_c (1 - 3/(5A^2)).

Below it the nucleus is neither at rest nor free: for hydrogen in water
the mean cosine follows from the first Legendre moment of the scattering
law, mu_g = sum_h sigma1(g -> h) / sum_h sigma0(g -> h).

The infinite-medium multigroup k. Smear the regions over the cell (flux
flat in space) and solve the group balance

    Sigma_t,g phi_g = sum_h Sigma_s(h -> g) phi_h + chi_g,   k = sum nu Sigma_f phi

for a source of one neutron: every neutron is absorbed, and k is what one
fission neutron produces in the next generation.
"""

import numpy as np

from advent.helpers import group_transfer


def evaporation_matrix(energy, sigma_in, weight, bounds, A, a_per_mev=0.1):
    """Inelastic group-to-group matrix (b) from Weisskopf evaporation.

    Args:
        energy: fine grid (eV), ascending, containing every boundary.
        sigma_in: inelastic cross section on it (b).
        weight: in-group weight on it.
        bounds: group boundaries (eV), descending.
        A: mass of the nucleus in neutron masses.
        a_per_mev: level density parameter per unit A (a = A a_per_mev
            per MeV).

    Returns:
        M[g, h], the weight-averaged inelastic cross section from g to h;
        row sums are the group inelastic cross sections.
    """
    e = np.asarray(energy, dtype=float)
    s = np.asarray(sigma_in, dtype=float)
    w = np.asarray(weight, dtype=float)
    b = np.asarray(bounds, dtype=float)
    G = len(b) - 1
    a = A * a_per_mev * 1e-6                       # per eV
    M = np.zeros((G, G))
    for g in range(G):
        m = (e >= b[g + 1]) & (e <= b[g])
        E, sg, wg = e[m], s[m], w[m]
        if len(E) < 2 or not np.any(sg > 0):
            continue
        theta = np.sqrt(E / a)

        def cdf(x):                                # of x e^-x, x = E'/theta
            x = np.minimum(x, E) / theta
            return 1.0 - (1.0 + x) * np.exp(-x)

        norm = cdf(E)
        den = np.sum(0.5 * (wg[1:] + wg[:-1]) * np.diff(E))
        for h in range(g, G):
            frac = (cdf(np.full_like(E, b[h])) - cdf(np.full_like(E, b[h + 1]))) / norm
            f = sg * frac * wg
            M[g, h] = np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(E)) / den
    return M


def mean_cosine(A, mu_c):
    """Lab mean cosine of scattering off a nucleus at rest whose
    centre-of-mass distribution is linear, (1 + 3 mu_c mu_c')/2 (Szatmary,
    eq. 42.14, exact for that shape):

        mu_lab = 2/(3A) + mu_c (1 - 3/(5A^2)).

    mu_c = 0 gives 2/(3A); A = 1 gives 2/3 + 0.4 mu_c.
    """
    return 2.0 / (3.0 * A) + np.asarray(mu_c, dtype=float) * (1.0 - 0.6 / A ** 2)


def thermal_mean_cosine(kernel, kernel_p1, bounds, weight):
    """Group mean cosines in the thermal range from a scattering law:
    sum_h sigma1(g -> h) / sum_h sigma0(g -> h), both group matrices made
    with ``group_transfer`` (Day 8's method, weight w) on the same points."""
    s0, s1 = group_transfer(kernel, bounds, weight, also=kernel_p1)
    return s1.sum(axis=1) / s0.sum(axis=1)


def region_library(N, micro):
    """Macroscopic data of one region (1/cm).

    Args:
        N: number densities {nuclide: 1/(b cm)}.
        micro: {nuclide: {capture, fission, nu_fission, scatter (G x G),
            mu}} in barns.

    Returns:
        dict with absorption, nu_fission, scatter (G x G), total =
        absorption + row sums of scatter, and dtr = sum N mu sigma_s (the
        transport correction, sigma_s the row sum).
    """
    out = {"absorption": 0.0, "nu_fission": 0.0, "scatter": 0.0, "dtr": 0.0}
    for n, d in N.items():
        m = micro[n]
        S = np.asarray(m["scatter"], dtype=float)
        out["absorption"] = out["absorption"] + d * (np.asarray(m["capture"])
                                                     + np.asarray(m["fission"]))
        out["nu_fission"] = out["nu_fission"] + d * np.asarray(m["nu_fission"])
        out["scatter"] = out["scatter"] + d * S
        out["dtr"] = out["dtr"] + d * np.asarray(m["mu"]) * S.sum(axis=1)
    out["total"] = out["absorption"] + out["scatter"].sum(axis=1)
    return out


def transport_corrected(lib):
    """The region's data with the transport correction applied: dtr
    removed from the total and from the diagonal of the scattering
    matrix. Other entries are copied."""
    out = dict(lib)
    d = np.asarray(lib["dtr"], dtype=float)
    out["total"] = np.asarray(lib["total"], dtype=float) - d
    out["scatter"] = np.asarray(lib["scatter"], dtype=float) - np.diag(d)
    return out


def k_homogeneous(regions, volumes, chi):
    """k-inf of the regions smeared over the cell (flat flux).

    Args:
        regions: list of region dicts (total, scatter, nu_fission).
        volumes: their areas (or volumes).
        chi: fission spectrum per group (sums to 1).

    Returns:
        (k, phi): phi per group for a source of one fission neutron.
    """
    v = np.asarray(volumes, dtype=float)
    vt = v.sum()
    tot = sum(vi * np.asarray(r["total"]) for vi, r in zip(v, regions)) / vt
    S = sum(vi * np.asarray(r["scatter"]) for vi, r in zip(v, regions)) / vt
    nf = sum(vi * np.asarray(r["nu_fission"]) for vi, r in zip(v, regions)) / vt
    phi = np.linalg.solve(np.diag(tot) - S.T, np.asarray(chi, dtype=float))
    return float(nf @ phi), phi


import math
from advent.library import micro_ours, micro_endf, chi_ours
from advent.library import cell_geometry, library_weight


# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
N, V = cell_geometry()
print("Fuel:", N["fuel"])
print("Water:", N["water"])
print("Areas (cm^2):", V)
m = micro_endf()
print("ENDF/B-VIII.0 U-238 capture in the 5-9.5 eV group (b):",
      round(m["fuel"]["U238"]["capture"][21], 2))
u8 = data["nuclides"]["U238"]
mu = mean_cosine(u8["awr"], [row[1] for row in u8["mu_cm"]])
if mu is not None:
    print("U-238 mean cosine in the lab from the CM table:",
          [round(float(v), 3) for v in mu])
