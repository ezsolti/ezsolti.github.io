"""Day 1 reference: number densities, cell volumes, macroscopic cross
sections and a four-factor k-inf with a computed fast-fission factor."""

import math

from advent.data import AVOGADRO
from advent.helpers import XI, hellstrand_ri

def number_densities(cell, data):
    """Number densities of the fuel (UO2) and the water.

    Args:
        cell: cell parameters (``enrichment`` = U-235 weight fraction in U,
            ``rho_fuel``, ``rho_water`` in g/cm^3).
        data: the evaluation; ``data["nuclides"][name]["mass"]`` in u.

    Returns:
        ``{"fuel": {"U235", "U238", "O16"}, "water": {"H1", "O16"}}`` in
        atoms/(b*cm).
    """
    m = {n: v["mass"] for n, v in data["nuclides"].items()}
    w = cell["enrichment"]
    # Uranium molar mass from weight fractions; atom fraction of U-235.
    m_u = 1.0 / (w / m["U235"] + (1.0 - w) / m["U238"])
    a5 = w * m_u / m["U235"]
    n_u = cell["rho_fuel"] * AVOGADRO / (m_u + 2.0 * m["O16"])
    n_h2o = cell["rho_water"] * AVOGADRO / (2.0 * m["H1"] + m["O16"])
    return {
        "fuel": {"U235": a5 * n_u, "U238": (1.0 - a5) * n_u, "O16": 2.0 * n_u},
        "water": {"H1": 2.0 * n_h2o, "O16": n_h2o},
    }


def cell_volumes(cell):
    """Wigner-Seitz radius and region volumes per unit height.

    The square (or hexagonal) cell is replaced by a cylinder of equal area.

    Returns:
        ``{"r_cell": cm, "fuel": cm^2, "water": cm^2}``.
    """
    p = cell["pitch"]
    if cell.get("lattice", "square") == "square":
        area = p * p
    elif cell["lattice"] == "hex":
        area = math.sqrt(3.0) / 2.0 * p * p
    else:
        raise ValueError(f"unknown lattice {cell['lattice']!r}")
    v_fuel = math.pi * cell["r_fuel"] ** 2
    if v_fuel >= area:
        raise ValueError("fuel does not fit in the cell")
    return {"r_cell": math.sqrt(area / math.pi), "fuel": v_fuel,
            "water": area - v_fuel}


def macroscopic(composition, data, reaction, group="thermal"):
    """Macroscopic cross section Sigma = sum_i N_i sigma_i (1/cm).

    Args:
        composition: ``{nuclide: N}`` in atoms/(b*cm), e.g. ``N["fuel"]``.
        data: the evaluation.
        reaction: a key of the nuclide's ``group`` block (``"capture"``,
            ``"fission"``, ``"scatter"``, ``"total"``, ...), or
            ``"absorption"`` = capture + fission, or ``"nu_fission"``.
        group: ``"thermal"`` (2200 m/s values) or ``"fast"``.
    """
    total = 0.0
    for name, n in composition.items():
        xs = data["nuclides"][name][group]
        if reaction == "absorption":
            sigma = xs["capture"] + xs["fission"]
        elif reaction == "nu_fission":
            sigma = xs["nu"] * xs["fission"]
        else:
            sigma = xs[reaction]
        total += n * sigma
    return total


def fast_fission_factor(cell, N, data):
    """Fast fission factor from a one-group collision estimate in the pin.

    A fraction x = ``data["fast_fraction"]`` of fission neutrons is born
    above the U-238 threshold. Born uniformly in the fuel, a fast neutron
    collides there with probability P = Sigma_t l/(1 + Sigma_t l) (Wigner's
    rational approximation, l = 2 r_fuel). A collision in the fuel is a
    fission with probability Sigma_f/Sigma_t, or an elastic scattering
    (Sigma_el/Sigma_t) after which the neutron is taken to be still fast and
    in the fuel; anything else (inelastic, capture) ends its fast life. Fast
    fissions per fast neutron:

        F = P (Sigma_f/Sigma_t) / (1 - P Sigma_el/Sigma_t)

    Each fast fission removes one neutron and adds nu, of which x are fast
    again; summing the generations,

        epsilon = 1 + x F (nu - 1) / (1 - x F nu).

    Returns:
        epsilon (dimensionless).
    """
    fuel = N["fuel"]
    lbar = 2.0 * cell["r_fuel"]
    sig_t = macroscopic(fuel, data, "total", "fast")
    sig_f = macroscopic(fuel, data, "fission", "fast")
    sig_el = macroscopic(fuel, data, "elastic", "fast")
    nu = macroscopic(fuel, data, "nu_fission", "fast") / sig_f
    p_coll = sig_t * lbar / (1.0 + sig_t * lbar)
    fast_fis = p_coll * (sig_f / sig_t) / (1.0 - p_coll * sig_el / sig_t)
    x = data["fast_fraction"]
    return 1.0 + x * fast_fis * (nu - 1.0) / (1.0 - x * fast_fis * nu)


def k_inf_four_factor(cell, N, V, data, ri=None):
    """Four-factor k-inf: one thermal group, one fast group.

    eta and f use 2200 m/s macroscopic cross sections (no thermal spectrum,
    no flux disadvantage); p = exp(-N8 V_F I / (xi Sigma_s V_M)) with the
    water's slowing-down power; epsilon from :func:`fast_fission_factor`.

    Args:
        cell, N, V: as returned by the functions above.
        data: the evaluation.
        ri: U-238 effective resonance integral (b); Hellstrand if None.

    Returns:
        ``{"eta", "f", "p", "epsilon", "k"}``.
    """
    fuel, water = N["fuel"], N["water"]
    sa_fuel = macroscopic(fuel, data, "absorption")
    sa_water = macroscopic(water, data, "absorption")
    eta = macroscopic(fuel, data, "nu_fission") / sa_fuel
    f = sa_fuel * V["fuel"] / (sa_fuel * V["fuel"] + sa_water * V["water"])
    xi_ss = sum(n * data["nuclides"][name]["thermal"]["scatter"] * XI[name]
                for name, n in water.items())
    if ri is None:
        ri = hellstrand_ri(cell)
    p = math.exp(-fuel["U238"] * V["fuel"] * ri / (xi_ss * V["water"]))
    eps = fast_fission_factor(cell, N, data)
    return {"eta": eta, "f": f, "p": p, "epsilon": eps,
            "k": eps * p * f * eta}


from advent.helpers import hellstrand_ri, XI


# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
print("cell:", cell)
print("U-235:", data["nuclides"]["U235"]["thermal"])
N = number_densities(cell, data)
print("N (atoms/b-cm):", N)
V = cell_volumes(cell)
print("V (cm^2):", V)
