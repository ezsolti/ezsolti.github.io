import math
import numpy as np
from advent.library import micro_ours, micro_endf, chi_ours
from advent.library import cell_geometry, library_weight
from advent.helpers import group_transfer


def evaporation_matrix(energy, sigma_in, weight, bounds, A, a_per_mev=0.1):
    """M[g, h]: weight-averaged sigma_in(E) times the share of the evaporation
    spectrum E'/theta^2 exp(-E'/theta), theta = sqrt(E / a), a = A a_per_mev per MeV,
    that lands in group h (renormalised on 0 <= E' <= E)."""
    pass


def mean_cosine(A, mu_c):
    """Lab mean cosine for a linear centre-of-mass distribution with mean mu_c
    (Szatmary eq. 42.14): 2/(3A) + mu_c (1 - 3/(5A^2)); mu_c may be an array."""
    pass


def thermal_mean_cosine(kernel, kernel_p1, bounds, weight):
    """Group mean cosines sum_h sigma1(g->h) / sum_h sigma0(g->h), both matrices
    from group_transfer(kernel, bounds, weight, also=kernel_p1)."""
    pass


def region_library(N, micro):
    """{absorption, nu_fission, scatter, total, dtr} of one region (1/cm):
    sums of N_m times the micro data; total = absorption + row sums of scatter;
    dtr = sum N_m mu_m sigma_s,m (sigma_s the row sum)."""
    pass


def transport_corrected(lib):
    """A copy of lib with dtr taken off the total and off the diagonal of scatter."""
    pass


def k_homogeneous(regions, volumes, chi):
    """Smear the regions by volume, solve (diag(Sigma_t) - S^T) phi = chi,
    return (k = nu Sigma_f . phi, phi)."""
    pass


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
