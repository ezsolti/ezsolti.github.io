"""Day 1 checks: number densities, Wigner-Seitz cell, four-factor k-inf."""

import math

from ..data import AVOGADRO, default_cell, load_evaluation
from ..reference import day01 as ref
from . import close, require, run_all

FUNCS = ["number_densities", "cell_volumes", "macroscopic",
         "fast_fission_factor", "k_inf_four_factor"]

_CELLS = [default_cell(),
          default_cell(enrichment=0.05, rho_fuel=10.0, rho_water=1.0),
          default_cell(enrichment=0.0072, rho_fuel=10.96, rho_water=0.5)]


def _mass(data, n):
    return data["nuclides"][n]["mass"]


def check_fuel_density(ns):
    """Densities reproduce the fuel and water mass densities and enrichment."""
    data = load_evaluation()
    for cell in _CELLS:
        N = ns["number_densities"](cell, data)
        fuel, water = N["fuel"], N["water"]
        rho_f = sum(fuel[n] * _mass(data, n) for n in fuel) / AVOGADRO
        close(rho_f, cell["rho_fuel"], 1e-6, "UO2 density from your N")
        m5 = fuel["U235"] * _mass(data, "U235")
        m8 = fuel["U238"] * _mass(data, "U238")
        close(m5 / (m5 + m8), cell["enrichment"], 1e-6,
              "U-235 weight fraction from your N")
        close(fuel["O16"], 2 * (fuel["U235"] + fuel["U238"]), 1e-9,
              "O/U ratio")
        rho_w = sum(water[n] * _mass(data, n) for n in water) / AVOGADRO
        close(rho_w, cell["rho_water"], 1e-6, "water density from your N")
        close(water["H1"], 2 * water["O16"], 1e-9, "H/O ratio")


def check_reference_densities(ns):
    """Number densities agree with the reference to 1e-6."""
    data = load_evaluation()
    cell = _CELLS[1]
    got = ns["number_densities"](cell, data)
    want = ref.number_densities(cell, data)
    for mat in want:
        for n in want[mat]:
            close(got[mat][n], want[mat][n], 1e-6, f"N[{mat}][{n}]")


def check_volumes(ns):
    """Equal-area cylinder; square and hexagonal pitch."""
    for lattice, area_f in (("square", 1.0), ("hex", math.sqrt(3) / 2)):
        cell = default_cell(pitch=1.5, r_fuel=0.5, lattice=lattice)
        V = ns["cell_volumes"](cell)
        area = area_f * 1.5 ** 2
        close(V["fuel"] + V["water"], area, 1e-12, f"{lattice}: total area")
        close(math.pi * V["r_cell"] ** 2, area, 1e-12,
              f"{lattice}: pi r_cell^2")
        close(V["fuel"], math.pi * 0.25, 1e-12, f"{lattice}: fuel area")


def check_macroscopic(ns):
    """Sigma = sum N sigma for every reaction and group; linear in N."""
    data = load_evaluation()
    comp = {"U235": 1e-3, "U238": 2e-2, "O16": 4e-2, "H1": 5e-2}
    for group, reactions in (("thermal", ("capture", "fission", "scatter",
                                          "absorption", "nu_fission")),
                             ("fast", ("fission", "elastic", "total",
                                       "nu_fission"))):
        for r in reactions:
            got = ns["macroscopic"](comp, data, r, group)
            want = ref.macroscopic(comp, data, r, group)
            close(got, want, 1e-12, f"Sigma_{r} ({group})")
            double = ns["macroscopic"]({k: 2 * v for k, v in comp.items()},
                                       data, r, group)
            close(double, 2 * got, 1e-12, f"Sigma_{r} ({group}) at 2N")
    close(ns["macroscopic"]({"U235": 1.0}, data, "absorption"), 683.9, 1e-9,
          "Sigma_a of U-235 at N = 1 (= sigma_c + sigma_f)")


def check_fast_fission(ns):
    """epsilon: thin-rod limit 1, grows with the rod, matches the reference."""
    data = load_evaluation()
    eps = []
    for r in (1e-4, 0.3, 0.6, 1.2):
        cell = default_cell(r_fuel=r, pitch=3.0)
        N = ref.number_densities(cell, data)
        eps.append(ns["fast_fission_factor"](cell, N, data))
        close(eps[-1], ref.fast_fission_factor(cell, N, data), 1e-9,
              f"epsilon at r_fuel = {r} cm")
    require(abs(eps[0] - 1.0) < 1e-4,
            f"a hair-thin rod should give epsilon -> 1, got {eps[0]:.6f}")
    require(all(a < b for a, b in zip(eps, eps[1:])),
            "epsilon should grow with the fuel radius")


def check_four_factors(ns):
    """k = eps p f eta, each factor as the reference, ri argument honoured."""
    data = load_evaluation()
    for cell in _CELLS:
        N = ref.number_densities(cell, data)
        V = ref.cell_volumes(cell)
        got = ns["k_inf_four_factor"](cell, N, V, data)
        want = ref.k_inf_four_factor(cell, N, V, data)
        close(got["k"], got["epsilon"] * got["p"] * got["f"] * got["eta"],
              1e-12, "k vs eps*p*f*eta")
        for key in ("eta", "f", "p", "epsilon", "k"):
            close(got[key], want[key], 1e-6, f"{key} (enrichment "
                  f"{cell['enrichment']})")
    got = ns["k_inf_four_factor"](cell, N, V, data, ri=1.0)
    want = ref.k_inf_four_factor(cell, N, V, data, ri=1.0)
    close(got["p"], want["p"], 1e-6, "p with ri=1 b")
    require(got["p"] > 0.98, "p with ri=1 b should be close to 1")


CHECKS = [
    ("Masses add up: densities, enrichment, O/U, H/O", check_fuel_density),
    ("Number densities match the reference", check_reference_densities),
    ("Wigner-Seitz cell: square and hexagonal", check_volumes),
    ("Macroscopic cross sections", check_macroscopic),
    ("Fast fission factor", check_fast_fission),
    ("Four factors and their product", check_four_factors),
]


def run(ns):
    """Run the Day 1 checks on the reader's namespace."""
    return run_all(CHECKS, ns)


def kmeter(ns):
    """k-inf of the default cell from the reader's Day 1 functions."""
    data = load_evaluation()
    cell = default_cell()
    N = ns["number_densities"](cell, data)
    V = ns["cell_volumes"](cell)
    r = ns["k_inf_four_factor"](cell, N, V, data)
    return {"k": r["k"], "factors": {k: r[k] for k in ("epsilon", "p", "f",
                                                       "eta")},
            "note": "2200 m/s data, one fast group, Hellstrand resonance "
                    "integral"}


def figures(ns):
    """Number densities, macroscopic cross sections and the four factors."""
    from .. import figs
    data = load_evaluation()
    cell = default_cell()
    N = ns["number_densities"](cell, data)
    V = ns["cell_volumes"](cell)
    r = ns["k_inf_four_factor"](cell, N, V, data)
    mac = ns["macroscopic"]
    sig = {"Σa fuel": mac(N["fuel"], data, "absorption"),
           "νΣf fuel": mac(N["fuel"], data, "nu_fission"),
           "Σa water": mac(N["water"], data, "absorption"),
           "Σs water": mac(N["water"], data, "scatter")}
    return [
        figs.figure(
            "Atoms per barn·cm (×10⁻³)", None, "N × 1000",
            [figs.bars(["U-235", "U-238", "O fuel", "H", "O water"],
                       [1e3 * N["fuel"]["U235"], 1e3 * N["fuel"]["U238"],
                        1e3 * N["fuel"]["O16"], 1e3 * N["water"]["H1"],
                        1e3 * N["water"]["O16"]])],
            about="Your `number_densities` for the default cell. Hydrogen "
                  "and the oxygen of the fuel are the most numerous atoms; "
                  "U-235 is only 3 % of the uranium atoms.",
            recipe="""
                N = number_densities(cell, data)
                plot(["U-235", "U-238", "O fuel", "H", "O water"],
                     {"N x 1000": [1e3 * N["fuel"]["U235"], 1e3 * N["fuel"]["U238"],
                                   1e3 * N["fuel"]["O16"], 1e3 * N["water"]["H1"],
                                   1e3 * N["water"]["O16"]]})
            """),
        figs.figure(
            "Thermal macroscopic cross sections (cm⁻¹)", None, "Σ (1/cm)",
            [figs.bars(list(sig), list(sig.values()))],
            about="Your `macroscopic` with the 2200 m/s data. The fuel "
                  "absorbs about ten times more per cm than the water, but "
                  "the water scatters, and slows neutrons down, far more.",
            recipe="""
                N = number_densities(cell, data)
                plot(["Σa fuel", "νΣf fuel", "Σa water", "Σs water"],
                     {"Σ (1/cm)": [macroscopic(N["fuel"], data, "absorption"),
                                   macroscopic(N["fuel"], data, "nu_fission"),
                                   macroscopic(N["water"], data, "absorption"),
                                   macroscopic(N["water"], data, "scatter")]})
            """),
        figs.figure(
            "The four factors and their product", None, None,
            [figs.bars(["ε", "p", "f", "η", "k∞"],
                       [r["epsilon"], r["p"], r["f"], r["eta"], r["k"]])],
            ylim=[0, 2.1],
            about="Your `k_inf_four_factor`. p (resonance escape) is the "
                  "factor furthest below 1, and the one the next days "
                  "will compute instead of borrowing.",
            recipe="""
                N = number_densities(cell, data)
                V = cell_volumes(cell)
                r = k_inf_four_factor(cell, N, V, data)
                plot(["ε", "p", "f", "η", "k∞"],
                     {"factor": [r["epsilon"], r["p"], r["f"], r["eta"], r["k"]]})
            """),
    ]
