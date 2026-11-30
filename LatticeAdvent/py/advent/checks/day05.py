"""Day 5 checks: narrow-resonance flux and Bondarenko tables."""

import numpy as np

from ..data import default_cell, load_evaluation
from .. import references
from ..helpers import sigma0_wigner
from ..pointwise import fine_grid, pointwise
from ..reference import day01, day04, day05 as ref
from . import close, require, run_all

FUNCS = ["nr_flux", "bondarenko", "bondarenko_table", "shielding_factors"]

#: Groups of the advent structure that hold the low U-238 resonances.
RES_GROUPS = list(range(14, 22))


def _n_v(data):
    """Number densities and areas of the default cell (Day 1)."""
    cell = default_cell()
    return day01.number_densities(cell, data), day01.cell_volumes(cell)


def _setup(t):
    data = load_evaluation()
    e = fine_grid(data, t)
    xs = pointwise(data["nuclides"]["U238"], e, t)
    return data, e, xs, np.asarray(data["groups"], dtype=float)


def check_nr_flux(ns):
    """phi = w sigma0/(sigma_t + sigma0): limits and the half point."""
    e = np.geomspace(1, 100, 50)
    w = 1 / e
    tot = np.geomspace(1, 1e4, 50)
    close(ns["nr_flux"](e, tot, 1e12, w), w, 1e-8, "phi at sigma0 -> inf")
    close(ns["nr_flux"](e, tot, tot, w), 0.5 * w, 1e-12,
          "phi where sigma_t = sigma0")
    close(ns["nr_flux"](e, tot, 30.0, w), ref.nr_flux(e, tot, 30.0, w),
          1e-12, "phi at sigma0 = 30 b")


def check_infinite_dilution_limit(ns):
    """At sigma0 = 1e10 b the table row equals Day 4's group average."""
    data, e, xs, b = _setup(900.0)
    w = day04.weight_function(e, 580.0)
    got = ns["bondarenko"](e, xs, b, 1e10, w)
    for r in ("capture", "elastic"):
        # sigma_t/sigma0 ~ 1e-6 at the peaks: agreement to ~1e-6, not exact.
        close(got[r], day04.group_average(e, xs[r], b, w), 1e-5,
              f"U-238 {r} at sigma0 = 1e10 b")


def check_table(ns):
    """One sigma0, full tables and f-factors at 900 K match the reference."""
    data, e, xs, b = _setup(900.0)
    w = day04.weight_function(e, 580.0)
    one = ns["bondarenko"](e, xs, b, 30.0, w)
    want1 = ref.bondarenko(e, xs, b, 30.0, w)
    for r in ("capture", "elastic"):
        close(np.asarray(one[r]), want1[r], 1e-8, f"bondarenko {r} at 30 b")
    got = ns["bondarenko_table"](e, xs, b, 580.0)
    want = ref.bondarenko_table(e, xs, b, 580.0)
    for r in ("capture", "elastic", "total"):
        close(np.asarray(got[r]), want[r], 1e-8, f"table {r}")
    f = ns["shielding_factors"](got)
    close(np.asarray(f["capture"]), ref.shielding_factors(want)["capture"],
          1e-8, "f-factors of capture")


def check_physics(ns):
    """Shielding lowers capture, more at small sigma0; Doppler raises it."""
    tabs = {}
    for t in (300.0, 900.0):
        data, e, xs, b = _setup(t)
        tabs[t] = np.asarray(ns["bondarenko_table"](e, xs, b, 580.0)
                             ["capture"])
    cap = tabs[900.0][:, RES_GROUPS]
    require(np.all(np.diff(cap, axis=0) >= -1e-9),
            "capture should grow with sigma0 in the resonance groups")
    big = tabs[900.0][:, [18, 19, 21]]  # 36.7, 20.9, 6.67 eV resonances
    require(np.all(big[0] < 0.1 * big[-1]),
            "at sigma0 = 1 b the groups of the 6.67, 20.9 and 36.7 eV "
            "resonances should be shielded more than 10x")
    g = 21  # 5-9.5 eV, the 6.67 eV resonance
    require(tabs[900.0][1, g] > tabs[300.0][1, g],
            "Doppler: at sigma0 = 10 b the 6.67 eV group must absorb more "
            "at 900 K than at 300 K")
    close(tabs[900.0][-1, g], tabs[300.0][-1, g], 1e-3,
          "Doppler: no change at infinite dilution")


CHECKS = [
    ("Narrow-resonance flux", check_nr_flux),
    ("Infinite-dilution limit = Day 4", check_infinite_dilution_limit),
    ("Tables and f-factors", check_table),
    ("Shielding and Doppler trends", check_physics),
]


def run(ns):
    """Run the Day 5 checks on the reader's namespace."""
    return run_all(CHECKS, ns)


def group_ri(table, sigma0, bounds, e_low=0.625, sigma_p=None):
    """Effective resonance integral from group tables with the group-level
    NR flux: I = sum_g sigma_c,g(s0) du_g (sigma_p + s0)/(sigma_t,g(s0) +
    s0), over the groups above ``e_low``; sigma0 is interpolated in
    ln sigma0. sigma_p is U-238's potential scattering 4 pi a^2 (default):
    with it the flux is 1/E between resonances. (With flux-weighted group
    values this group flux is exact: integrate (sigma_t + s0) phi =
    (sigma_p + s0)/E over the group.)
    """
    if sigma_p is None:
        sigma_p = 4.0 * np.pi * load_evaluation()["nuclides"]["U238"]["ap"] ** 2
    s0grid = np.log(np.asarray(ref.SIGMA0_GRID))
    def at(r):
        t = np.asarray(table[r])
        return np.array([np.interp(np.log(sigma0), s0grid, t[:, g])
                         for g in range(t.shape[1])])
    cap, tot = at("capture"), at("total")
    b = np.asarray(bounds)
    du = np.log(b[:-1] / b[1:])
    m = b[1:] >= e_low
    return float(np.sum((cap * du * (sigma_p + sigma0) / (tot + sigma0))[m]))


def kmeter(ns):
    """k-inf with p from the reader's Bondarenko tables at T_fuel."""
    cell = default_cell()
    data, e, xs, b = _setup(cell["T_fuel"])
    N = day01.number_densities(cell, data)
    V = day01.cell_volumes(cell)
    s0 = sigma0_wigner(cell, N, V, data)
    table = ns["bondarenko_table"](e, xs, b, cell["T_water"])
    ri = group_ri(table, s0, b)
    r = day01.k_inf_four_factor(cell, N, V, data, ri=ri)
    return {"k": r["k"], "factors": {k: r[k] for k in ("epsilon", "p", "f",
                                                       "eta")},
            "note": f"p from your Bondarenko tables at {cell['T_fuel']:g} K, "
                    f"sigma0 = {s0:.0f} b (I_eff = {ri:.1f} b)"}


def figures(ns):
    """Flux dip, shielded group values, f-factors against sigma0."""
    from .. import figs
    data, e, xs, b = _setup(900.0)
    w = day04.weight_function(e, 580.0)
    e0 = data["nuclides"]["U238"]["resonances"][0][0]
    xl = [e0 - 0.5, e0 + 0.5]
    dip = [figs.line(e, e * np.asarray(ns["nr_flux"](e, xs["total"], s0, w)),
                     f"σ₀ = {s0:g} b", xlim=xl) for s0 in (1e4, 100.0, 10.0)]
    tab = ns["bondarenko_table"](e, xs, b, 580.0)
    grid = ref.SIGMA0_GRID
    show = [(len(grid) - 1, "∞"), (3, "100 b"), (1, "10 b")]
    steps = [figs.steps(b, np.asarray(tab["capture"])[i], f"σ₀ = {lab}")
             for i, lab in show]
    # The cell's own background (Wigner, as the k-meter uses).
    s0 = sigma0_wigner(default_cell(), *_n_v(data), data)
    cap = np.asarray(tab["capture"])
    row = [np.interp(np.log(s0), np.log(grid), cap[:, g])
           for g in range(cap.shape[1])]
    steps.append(figs.steps(b, row, f"σ₀ = {s0:.0f} b (the cell)"))
    f = ns["shielding_factors"](tab)
    fac = [figs.line(grid[:-1], np.asarray(f["capture"])[:-1, g], lab)
           for g, lab in ((21, "5–9.5 eV"), (19, "15–27.7 eV"),
                          (18, "27.7–50 eV"), (15, "90–120 eV"))]
    return [
        figs.figure("Flux per unit lethargy in the 6.67 eV resonance "
                    "(900 K)", "E (eV)", "E·φ(E)", dip,
                    about="Your `nr_flux` with U-238 at 900 K and Day 4's "
                          "weight, for three dilutions $\\sigma_0$. With "
                          "little background (10 b) the flux almost "
                          "vanishes under the peak: the resonance shields "
                          "itself.",
                    recipe="""
                        import numpy as np
                        u8 = data["nuclides"]["U238"]
                        E = np.linspace(6.674 - 0.5, 6.674 + 0.5, 2001)
                        xs = pointwise(u8, E, 900.0)               # Doppler-broadened
                        w = weight_function(E, 580.0)              # 1/E here
                        plot(E, {f"σ0 = {s0:g} b": E * nr_flux(E, xs["total"], s0, w)
                                 for s0 in (1e4, 100.0, 10.0)})
                    """),
        figs.figure("U-238 capture per group (900 K): the denser, the "
                    "lower", "E (eV)", "σc,g (b)", steps, logx=True,
                    logy=True, xlim=[0.6, 1e3],
                    about="Rows of your `bondarenko_table` for U-238 "
                          "capture: infinite dilution, 100 b and 10 b. "
                          "Each row is a group average with the NR flux as "
                          "the weight, so the denser the absorber, the "
                          "less the peaks count. The cell itself has "
                          f"$\\sigma_0 \\approx {s0:.0f}$ b (Wigner). "
                          "In the 6.67 eV group the table gives 15 b. "
                          "Above 190 eV our small evaluation has no U-238 "
                          "resonances left.",
                    recipe="""
                        import numpy as np
                        u8 = data["nuclides"]["U238"]
                        E = fine_grid(data, 900.0)
                        xs = pointwise(u8, E, 900.0)
                        bounds = data["groups"]
                        tab = bondarenko_table(E, xs, bounds, 580.0)
                        # rows follow sigma0 = 1, 10, 30, 100, 300, 1e3, 1e4, 1e10 b
                        cap = tab["capture"]
                        # the cell's background, interpolated in log sigma0
                        s0 = [1.0, 10.0, 30.0, 100.0, 300.0, 1e3, 1e4, 1e10]
                        cell_row = [np.interp(np.log(62.6), np.log(s0), cap[:, g])
                                    for g in range(len(bounds) - 1)]
                        plot(bounds, {"σ0 = ∞": cap[-1], "σ0 = 100 b": cap[3],
                                      "σ0 = 10 b": cap[1], "σ0 = 63 b (the cell)": cell_row},
                             logx=True, logy=True, xlim=[0.6, 1e3])
                    """),
        figs.figure("Self-shielding factor of U-238 capture", "σ₀ (b)",
                    "f = σg(σ₀)/σg(∞)", fac, logx=True, ylim=[0, 1.05],
                    about="Your `shielding_factors`: each table row divided "
                          "by infinite dilution, for four resonance groups. "
                          "The group with the 6.67 eV level is shielded "
                          "most; all go to 1 as $\\sigma_0$ grows.",
                    recipe="""
                        u8 = data["nuclides"]["U238"]
                        E = fine_grid(data, 900.0)
                        tab = bondarenko_table(E, pointwise(u8, E, 900.0),
                                               data["groups"], 580.0)
                        f = shielding_factors(tab)["capture"]      # [sigma0, group]
                        s0 = [1.0, 10.0, 30.0, 100.0, 300.0, 1e3, 1e4]
                        plot(s0, {"5–9.5 eV": f[:-1, 21], "15–27.7 eV": f[:-1, 19],
                                  "27.7–50 eV": f[:-1, 18], "90–120 eV": f[:-1, 15]},
                             logx=True, ylim=[0, 1.05])
                    """),
    ]
