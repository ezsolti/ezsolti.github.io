"""Day 6 checks: Watt spectrum, group chi, nu*sigma_f."""

import math

import numpy as np

from ..data import default_cell, load_evaluation
from ..pointwise import fine_grid, pointwise
from ..reference import day01, day04, day06 as ref
from . import close, require, run_all

FUNCS = ["watt", "chi_groups", "mean_energy", "nu_bar", "nu_fission_groups"]


def _watt_ab():
    w = load_evaluation()["watt"]
    return w["a"], w["b"]


def check_watt(ns):
    """chi(E) is normalised, peaks below 1 MeV, matches the formula."""
    a, b = _watt_ab()
    e = np.geomspace(1e-5, 1e8, 200001)
    chi = np.asarray(ns["watt"](e, a, b))
    total = float(np.sum(0.5 * (chi[1:] + chi[:-1]) * np.diff(e)))
    close(total, 1.0, 1e-6, "int chi dE")
    close(chi[::1000], ref.watt(e[::1000], a, b), 1e-10, "chi(E)")
    peak = e[np.argmax(chi)]
    require(5e5 < peak < 1e6, f"chi peaks at {peak:.3g} eV; expected "
            f"0.5-1 MeV")
    # Another (a, b): Pu-239-like, so constants are not hard-coded.
    e2 = np.array([1e5, 1e6, 3e6])
    close(ns["watt"](e2, 0.966e6, 2.842e-6), ref.watt(e2, 0.966e6, 2.842e-6),
          1e-10, "chi for a = 0.966 MeV, b = 2.842 /MeV")


def check_groups(ns):
    """chi_g sums to 1 and matches the reference; mean energy closed form."""
    a, b = _watt_ab()
    bounds = np.asarray(load_evaluation()["groups"], dtype=float)
    chi = np.asarray(ns["chi_groups"](bounds, a, b))
    close(float(chi.sum()), 1.0, 1e-5, "sum of chi_g")
    close(chi, ref.chi_groups(bounds, a, b), 1e-5, "chi_g")
    require(chi[np.asarray(bounds[1:]) < 1.0].sum() < 1e-6,
            "no fission neutrons should be born below 1 eV")
    close(ns["mean_energy"](a, b), 1.5 * a + 0.25 * a * a * b, 1e-12,
          "mean energy")
    close(ns["mean_energy"](a, b) / 1e6, 2.03, 5e-3, "mean energy (MeV)")


def check_nu(ns):
    """nu(E) and group nu*sigma_f of U-235 and U-238."""
    data = load_evaluation()
    bounds = np.asarray(data["groups"], dtype=float)
    e = fine_grid(data, 0.0)
    w = day04.weight_function(e, 580.0)
    for name in ("U235", "U238"):
        nuc = data["nuclides"][name]
        close(ns["nu_bar"](nuc, np.array([0.0253, 2e6])),
              ref.nu_bar(nuc, np.array([0.0253, 2e6])), 1e-12, f"{name} nu")
        fis = pointwise(nuc, e)["fission"]
        got = np.asarray(ns["nu_fission_groups"](e, fis, nuc, bounds, w))
        close(got, ref.nu_fission_groups(e, fis, nuc, bounds, w), 1e-9,
              f"{name} nu*sigma_f per group")
        sf = day04.group_average(e, fis, bounds, w)
        nu_g = np.where(sf > 0, got / np.where(sf > 0, sf, 1), 0)
        lo = ref.nu_bar(nuc, bounds[1:])
        hi = ref.nu_bar(nuc, bounds[:-1])
        ok = (sf <= 0) | ((nu_g >= lo - 1e-9) & (nu_g <= hi + 1e-9))
        require(np.all(ok), f"{name}: nu_g must lie between nu at the "
                "group's edges")


CHECKS = [
    ("Watt spectrum", check_watt),
    ("Group spectrum and mean energy", check_groups),
    ("nu and nu*sigma_f", check_nu),
]


def run(ns):
    """Run the Day 6 checks on the reader's namespace."""
    return run_all(CHECKS, ns)


def k_four_factor(data, chi, ri=None):
    """Four-factor k-inf of the default cell from ``data`` with p from
    Day 5's Bondarenko tables (Wigner sigma0), or from the effective
    resonance integral ``ri`` (b) if given, and x from the group ``chi``.

    Returns the k-meter dict (k, factors) plus x and the effective RI; later
    days call this with their own thermal data.
    """
    from ..helpers import sigma0_wigner
    from ..reference import day05
    from .day05 import group_ri
    bounds = np.asarray(data["groups"], dtype=float)
    x = float(np.asarray(chi)[bounds[1:] >= data["e_fast"]].sum())
    cell = default_cell()
    N = day01.number_densities(cell, data)
    V = day01.cell_volumes(cell)
    if ri is None:
        t = cell["T_fuel"]
        e = fine_grid(data, t)
        xs = pointwise(data["nuclides"]["U238"], e, t)
        table = day05.bondarenko_table(e, xs, bounds, cell["T_water"])
        ri = group_ri(table, sigma0_wigner(cell, N, V, data), bounds)
    r = day01.k_inf_four_factor(cell, N, V, dict(data, fast_fraction=x),
                                ri=ri)
    return {"k": r["k"], "factors": {k: r[k] for k in ("epsilon", "p", "f",
                                                       "eta")},
            "x": x, "ri": ri}


def kmeter(ns):
    """Day 5's k-inf with the fast fraction x from the reader's chi_g."""
    data = load_evaluation()
    a, b = _watt_ab()
    chi = ns["chi_groups"](np.asarray(data["groups"], dtype=float), a, b)
    r = k_four_factor(data, chi)
    return {"k": r["k"], "factors": r["factors"],
            "note": f"fast fraction from your chi_g: x = {r['x']:.4f} "
                    f"(I_eff = {r['ri']:.1f} b from Day 5)"}


def figures(ns):
    """chi(E) against chi_g; nu(E); U-235 nu*sigma_f per group."""
    from .. import figs
    data = load_evaluation()
    a, b = _watt_ab()
    bounds = np.asarray(data["groups"], dtype=float)
    e = np.geomspace(1e3, 2e7, 1500)
    chi = np.asarray(ns["chi_groups"](bounds, a, b))
    du = np.log(bounds[:-1] / bounds[1:])
    nus = [figs.line(e, ns["nu_bar"](data["nuclides"][n], e), n)
           for n in ("U235", "U238")]
    return [
        figs.figure("Fission spectrum per unit lethargy: E·χ(E) and "
                    "χg/Δu", "E (eV)", "per unit lethargy",
                    [figs.line(e, e * np.asarray(ns["watt"](e, a, b)),
                               "E·χ(E)"),
                     figs.steps(bounds, chi / du, "χg / Δug")],
                    logx=True, xlim=[1e3, 2e7],
                    about="Your `watt` with the evaluation's $a$ and $b$, "
                          "times $E$ so that areas on a log axis are "
                          "probabilities, and your `chi_groups` divided by "
                          "each group's lethargy width. The steps follow "
                          "the curve: $\\chi_g$ is just its integral over "
                          "the group.",
                    recipe="""
                        import numpy as np
                        a, b = data["watt"]["a"], data["watt"]["b"]
                        E = np.geomspace(1e3, 2e7, 1500)
                        bounds = np.array(data["groups"])
                        du = np.log(bounds[:-1] / bounds[1:])      # lethargy widths
                        plot(E, {"E·χ(E)": E * watt(E, a, b),
                                 "χg / Δu": (bounds, chi_groups(bounds, a, b) / du)},
                             logx=True, xlim=[1e3, 2e7])
                    """),
        figs.figure("Neutrons per fission ν(E)", "E (eV)", "ν", nus,
                    logx=True,
                    about="Your `nu_bar` for U-235 and U-238 from 1 keV to "
                          "20 MeV. Both are nearly flat below 1 MeV (2.43 "
                          "and 2.30) and then grow by about 0.1–0.15 "
                          "neutrons per MeV.",
                    recipe="""
                        import numpy as np
                        E = np.geomspace(1e3, 2e7, 1500)
                        plot(E, {n: nu_bar(data["nuclides"][n], E)
                                 for n in ("U235", "U238")}, logx=True)
                    """),
    ]
