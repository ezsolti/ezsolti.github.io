import math
import numpy as np
from advent.library import micro_ours, micro_endf, chi_ours
from advent.library import cell_geometry, library_weight
from advent.helpers import group_transfer

mean_cosine = lambda A, mu_c: 2 / (3 * A) + np.asarray(mu_c, dtype=float) * (1 - 0.6 / A ** 2)   # Step 2

def evaporation_matrix(energy, sigma_in, weight, bounds, A, a_per_mev=0.1):
    """Group matrix of inelastic scattering with an evaporation spectrum.

    Parameters
    ----------
    energy : numpy.ndarray
        Ascending energy grid in eV that contains every group boundary.
    sigma_in : numpy.ndarray
        Inelastic cross section in b, on energy.
    weight : numpy.ndarray
        The weight w(E), on energy.
    bounds : numpy.ndarray
        The G+1 group boundaries in eV, descending.
    A : float
        Mass of the nucleus divided by the neutron mass.
    a_per_mev : float, optional
        Level density parameter per unit of A, in 1/MeV. Default 0.1.

    Returns
    -------
    numpy.ndarray
        G x G array in b, row = from, column = to.
    """
    pass

def thermal_mean_cosine(kernel, kernel_p1, bounds, weight):
    """Group mean cosines in the thermal range from a kernel (given).

    Parameters
    ----------
    kernel, kernel_p1 : callable
        sigma(E -> E') and its first Legendre moment, in b/eV.
    bounds : numpy.ndarray
        Thermal group boundaries in eV, descending.
    weight : callable
        The weight w(E) inside each group.

    Returns
    -------
    numpy.ndarray
        The mean cosine of each group.
    """
    s0, s1 = group_transfer(kernel, bounds, weight, also=kernel_p1)
    return s1.sum(axis=1) / s0.sum(axis=1)

def region_library(N, micro):
    """Macroscopic group data of one region (given).

    Parameters
    ----------
    N : dict
        Number densities of the region, {nuclide: 1/(b cm)}.
    micro : dict
        Micro data per nuclide, {nuclide: {"capture", "fission",
        "nu_fission", "scatter", "mu"}}.

    Returns
    -------
    dict
        {"absorption", "nu_fission", "scatter", "total", "dtr"}
        in 1/cm; "scatter" is the G x G matrix.
    """
    out = {"absorption": 0.0, "nu_fission": 0.0, "scatter": 0.0, "dtr": 0.0}
    for nuclide, n in N.items():
        m = micro[nuclide]
        S = np.asarray(m["scatter"], dtype=float)
        out["absorption"] = out["absorption"] + n * (np.asarray(m["capture"])
                                                     + np.asarray(m["fission"]))
        out["nu_fission"] = out["nu_fission"] + n * np.asarray(m["nu_fission"])
        out["scatter"] = out["scatter"] + n * S
        out["dtr"] = out["dtr"] + n * np.asarray(m["mu"]) * S.sum(axis=1)
    out["total"] = out["absorption"] + out["scatter"].sum(axis=1)
    return out

def transport_corrected(lib):
    """Group data with the transport correction.

    Parameters
    ----------
    lib : dict
        Group data of a region, from region_library.

    Returns
    -------
    dict
        A copy with "total" replaced by Sigma_tr and the diagonal of
        "scatter" reduced by dtr.
    """
    pass

def k_homogeneous(regions, volumes, chi):
    """k-infinity of the regions smeared into one mixture.

    Parameters
    ----------
    regions : dict
        {region: group data from region_library}.
    volumes : dict
        {region: volume (area) in cm2}.
    chi : numpy.ndarray
        Fission spectrum per group.

    Returns
    -------
    k : float
        k-infinity.
    phi : numpy.ndarray
        Group fluxes for one fission neutron.
    """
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
