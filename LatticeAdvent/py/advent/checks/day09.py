"""Day 9 checks: the Wigner-Wilkins equations and spectrum."""

import math

import numpy as np

from ..data import K_BOLTZMANN, default_cell, load_evaluation
from ..reference import day08, day09 as ref
from . import close, require, run_all

FUNCS = ["ww_derivatives", "wigner_wilkins"]
E_CUT = 0.625


def _trapz(y, x):
    return float(np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(x)))


def check_derivatives(ns):
    """[F', P', q'] at a few points."""
    for y, F, P, q, g in ((0.01, 0.1, 3.0, 0.0, 0.2), (1.0, 0.7, 0.4, 0.1, 0.0),
                          (12.0, 0.08, 0.09, 0.5, 0.05)):
        close(np.asarray(ns["ww_derivatives"](y, np.array([F, P, q]), g),
                         dtype=float),
              ref.ww_derivatives(y, np.array([F, P, q]), g), 1e-10,
              f"ww_derivatives at y = {y}")


def check_maxwellian_limit(ns):
    """No absorption: the spectrum is exactly the Maxwellian y exp(-y)."""
    y, phi = ns["wigner_wilkins"](0.0)
    y, phi = np.asarray(y), np.asarray(phi)
    m = y < 15
    shape = phi[m] / (y[m] * np.exp(-y[m]))
    close(shape / shape[len(shape) // 2], np.ones(m.sum()), 1e-4,
          "phi / (y exp(-y)) without absorption (should be constant)")
    close(_trapz(phi, y), 1.0, 1e-6, "int phi dy without absorption")


def check_balance_and_tail(ns):
    """With absorption: q(y_max) = 1, so every neutron that comes in from
    above is absorbed (int gamma phi / sqrt(y) dy = 1), and y phi is close
    to 1 at the top."""
    g = 0.05
    y, phi = ns["wigner_wilkins"](g, y_max=80.0, n=4000)
    y, phi = np.asarray(y), np.asarray(phi)
    absorbed = _trapz(g * phi / np.sqrt(y), y)
    close(absorbed, 1.0, 1e-3, "absorbed per neutron slowing down, "
          "int gamma phi / sqrt(y) dy")
    close(float(y[-1] * phi[-1]), 1.0, 0.02, "y phi at y_max")
    yr, pr = ref.wigner_wilkins(0.2)
    yg, pg = ns["wigner_wilkins"](0.2)
    close(np.asarray(pg)[::100], pr[::100], 1e-6, "spectrum for gamma = 0.2")


def check_hardening(ns):
    """More absorption, harder spectrum: the mean thermal energy rises."""
    means = []
    for g in (0.0, 0.05, 0.2):
        y, phi = map(np.asarray, ns["wigner_wilkins"](g))
        m = y < 10
        means.append(_trapz(y[m] * phi[m], y[m]) / _trapz(phi[m], y[m]))
    exact = (2 - 122 * math.exp(-10)) / (1 - 11 * math.exp(-10))
    close(means[0], exact, 2e-4, "mean y of the Maxwellian y exp(-y) on "
          "[0, 10]")
    require(means[0] < means[1] < means[2], "mean energy should rise with "
            f"absorption, got {', '.join(f'{v:.3f}' for v in means)}")


def run(ns):
    from . import missing
    gone = missing(ns, FUNCS)
    if gone:
        return [{"name": "Functions defined", "ok": False,
                 "detail": "missing: " + ", ".join(gone)}]
    return run_all([
        ("The three derivatives", check_derivatives),
        ("No absorption gives the Maxwellian", check_maxwellian_limit),
        ("1/E tail and neutron balance", check_balance_and_tail),
        ("Absorption hardens the spectrum", check_hardening),
    ], ns)


# ------------------------------------------------------------------ cell

def cell_gamma():
    """gamma of the smeared cell: its absorption at kT (1/v from the
    2200 m/s values) over the free scattering of its hydrogen."""
    from ..reference import day01
    data, cell = load_evaluation(), default_cell()
    N = day01.number_densities(cell, data)
    V = day01.cell_volumes(cell)
    vc = V["fuel"] + V["water"]
    kt = K_BOLTZMANN * cell["T_water"]
    sa = 0.0
    for reg in ("fuel", "water"):
        for n, d in N[reg].items():
            th = data["nuclides"][n]["thermal"]
            sa += d * V[reg] / vc * (th["capture"] + th["fission"])
    sa *= math.sqrt(data["e_thermal"] / kt)
    n_h = N["water"]["H1"] * V["water"] / vc
    return sa / (n_h * data["nuclides"]["H1"]["thermal"]["scatter"])


def spectrum_data(y, phi):
    """The evaluation with "thermal" capture and fission averaged over the
    spectrum phi(y) below E_CUT (pointwise cross sections at the cell
    temperatures)."""
    from ..pointwise import pointwise
    data, cell = load_evaluation(), default_cell()
    e = np.asarray(y) * K_BOLTZMANN * cell["T_water"]
    m = e <= E_CUT
    e, w = e[m], np.asarray(phi)[m]
    out = dict(data, nuclides={})
    for n, nuc in data["nuclides"].items():
        t = cell["T_fuel"] if n.startswith("U") else cell["T_water"]
        xs = pointwise(nuc, e, t)
        th = dict(nuc["thermal"])
        for r in ("capture", "fission"):
            th[r] = _trapz(xs[r] * w, e) / _trapz(w, e)
        out["nuclides"][n] = dict(nuc, thermal=th)
    return out


def kmeter(ns):
    """Four-factor k with thermal cross sections averaged over your
    Wigner-Wilkins spectrum of the smeared cell."""
    from ..reference import day06, day07
    from . import day06 as c6
    from .day07 import adjust_p_for_xi
    g = cell_gamma()
    y, phi = ns["wigner_wilkins"](g, y_max=40.0, n=3000)
    data = spectrum_data(y, phi)
    b = np.asarray(data["groups"], dtype=float)
    chi = day06.chi_groups(b, data["watt"]["a"], data["watt"]["b"])
    k, f, _, _ = adjust_p_for_xi(c6.k_four_factor(data, chi), day07.xi)
    u5 = data["nuclides"]["U235"]["thermal"]["fission"]
    return {"k": k, "factors": f,
            "note": f"thermal sigma over your Wigner-Wilkins spectrum, "
                    f"gamma = {g:.3f} (U-235 fission {u5:.0f} b)"}


#: Shared start of the recipes of the two comparison figures: your
#: Wigner-Wilkins spectrum and Day 8's groups, scaled at 1.3-2.1 eV.
_TWO_ROUTES = """
                        import numpy as np
                        from advent.data import K_BOLTZMANN
                        from advent.checks.day09 import cell_gamma, group_integral
                        from advent.checks.day08 import cell_matrices, medium_flux
                        from advent.reference.day08 import thermal_matrix   # Day 8's
                        kT = K_BOLTZMANN * 580.0
                        # 1) your ODE for the cell, up to 4 eV
                        y, phi = wigner_wilkins(cell_gamma(), y_max=1.03 * 4.0 / kT, n=4000)
                        E = y * kT
                        # 2) Day 8: the smeared cell in groups, free H and O below 4 eV
                        med = medium_flux(cell_matrices({"thermal_matrix": thermal_matrix}))
                        th = med["first_thermal"]
                        b = med["bounds"][th:]                     # thermal boundaries
                        du = np.log(b[:-1] / b[1:])
                        day8 = med["flux"][th:] / du               # per unit lethargy
                        # 3) your spectrum averaged over the same groups
                        ww = np.array([group_integral(E, phi, lo, hi)
                                       for hi, lo in zip(b[:-1], b[1:])]) / du
                        j = np.argmin(abs(b - 2.1))                # scale both at 1.3–2.1 eV
                        ww_line = E * phi / ww[j]
                        ww, day8 = ww / ww[j], day8 / day8[j]
"""


def figures(ns):
    """Hardening with absorption, the cell spectrum, WW vs Day 8 groups and
    their ratio (with the library weight and with a Maxwellian weight)."""
    from .. import figs
    from . import day08 as c8
    cell = default_cell()
    T = cell["T_water"]
    kt = K_BOLTZMANN * T
    g_cell = cell_gamma()
    curves = []
    for g in (0.0, 0.05, g_cell, 1.0):
        y, phi = map(np.asarray, ns["wigner_wilkins"](g))
        m = y < 12
        curves.append(figs.line(y[m], phi[m] / _trapz(phi[m], y[m]),
                                f"γ = {g:.3g}" + (" (the cell)" if g == g_cell
                                                  else "")))
    y, phi = map(np.asarray, ns["wigner_wilkins"](g_cell))
    e = y * kt
    tail = [figs.line(e, y * phi, "your Wigner–Wilkins"),
            figs.line(e, y * y * np.exp(-y) * (y * phi).max()
                      / (y * y * np.exp(-y)).max(), "Maxwellian", dash=True)]
    # Day 8 route: the smeared cell's multigroup solve with free H and O,
    # on the thermal groups (below 4 eV). Both spectra are put per unit
    # lethargy and scaled to agree in the 1.3-2.1 eV group, where both are
    # still 1/E; nothing else is fitted.
    L = c8._library()
    bounds, data = L["bounds"], L["data"]
    th = int(np.argmin(np.abs(bounds - c8.E_THERMAL)))
    tb = bounds[th:]
    du = np.log(tb[:-1] / tb[1:])
    j = int(np.argmin(np.abs(tb - 2.1)))
    yw, pw = map(np.asarray, ns["wigner_wilkins"](
        g_cell, y_max=1.03 * c8.E_THERMAL / kt, n=4000))
    ew = yw * kt
    ww = np.array([group_integral(ew, pw, lo, hi)
                   for hi, lo in zip(tb[:-1], tb[1:])]) / du
    ww_line = ew * pw / ww[j]                     # E phi(E): per lethargy
    ww = ww / ww[j]
    mg = c8.medium_flux(c8.cell_matrices(vars(day08)))["flux"][th:] / du
    mg = mg / mg[j]
    mats = {n: np.asarray(day08.thermal_matrix(
        tb, T, data["nuclides"][n]["awr"],
        data["nuclides"][n]["thermal"]["scatter"])) for n in ("H1", "O16")}
    mx = c8.medium_flux(mats)["flux"][th:] / du
    mx = mx / mx[j]
    return [
        figs.figure("Wigner–Wilkins: absorption hardens the spectrum",
                    "y = E/kT", "φ(y), normalised", curves,
                    about="Your `wigner_wilkins` for four $1/v$ absorbers "
                          "$\\gamma$ (absorption over free scattering at "
                          "$kT$), each scaled to unit area below "
                          "$y = 12$. With $\\gamma = 0$ it is the "
                          "Maxwellian $y e^{-y}$; the more absorption, the "
                          "fewer neutrons survive to the bottom and the "
                          "further the peak moves up.",
                    recipe="""
                        import numpy as np
                        from advent.checks.day09 import cell_gamma   # the cell's γ
                        curves = {}
                        for g in (0.0, 0.05, cell_gamma(), 1.0):
                            y, phi = wigner_wilkins(g)
                            m = y < 12
                            area = np.sum(0.5 * (phi[m][1:] + phi[m][:-1]) * np.diff(y[m]))
                            curves[f"γ = {g:.3g}"] = (y[m], phi[m] / area)
                        plot(None, curves)
                    """),
        figs.figure("The smeared cell (γ = %.3f): thermal peak joined to "
                    "1/E" % g_cell, "E (eV)", "E·φ(E)", tail, logx=True,
                    xlim=[1e-3, 2.0],
                    about="Your spectrum at the cell's $\\gamma$, per "
                          "unit lethargy ($E\\varphi$), against a "
                          "Maxwellian of the same height. Above a few "
                          "$kT$ the Maxwellian dies but your flux turns "
                          "into the flat $1/E$ line of the neutrons still "
                          "slowing down.",
                    recipe="""
                        import numpy as np
                        from advent.data import K_BOLTZMANN
                        from advent.checks.day09 import cell_gamma
                        y, phi = wigner_wilkins(cell_gamma())
                        E = y * K_BOLTZMANN * 580.0
                        maxw = y * y * np.exp(-y)                  # E times y e^-y
                        plot(E, {"your Wigner–Wilkins": y * phi,
                                 "Maxwellian": maxw * (y * phi).max() / maxw.max()},
                             logx=True, xlim=[1e-3, 2.0])
                    """),
        figs.figure("Two routes to the cell spectrum: your ODE vs Day 8's "
                    "groups (H + O, uranium not 1/v)", "E (eV)",
                    "φ per unit lethargy (1 at 1.3–2.1 eV)",
                    [figs.line(ew, ww_line, "Wigner–Wilkins"),
                     figs.steps(tb, ww, "Wigner–Wilkins in groups",
                                dash=True),
                     figs.steps(tb, mg, "Day 8 groups")],
                    logx=True, xlim=[1e-3, c8.E_THERMAL],
                    about="The same physics two ways: your ODE "
                          "(pointwise, then averaged over each group) and "
                          "Day 8's multigroup solve of the smeared cell "
                          "with free H and O. Both are scaled to 1 in the "
                          "1.3–2.1 eV group; nothing else is fitted. They "
                          "differ by a few percent, because the ODE has a "
                          "pure $1/v$ absorber and groups average the "
                          "spectrum.",
                    recipe=_TWO_ROUTES + """
                        plot(E, {"Wigner–Wilkins": ww_line, "WW in groups": (b, ww),
                                 "Day 8 groups": (b, day8)},
                             logx=True, xlim=[1e-3, 4.0])
                    """),
        figs.figure("Group by group: Day 8 / Wigner–Wilkins (same groups)",
                    "E (eV)", "ratio",
                    [figs.steps(tb, mg / ww, "Day 8, library weight "
                                "(Maxwellian + 1/E)"),
                     figs.steps(tb, mx / ww, "Day 8, Maxwellian weight in "
                                "every group", dash=True)],
                    logx=True, xlim=[1e-3, c8.E_THERMAL], ylim=[0.7, 1.4],
                    about="Day 8 divided by your spectrum, group by group. "
                          "With the library weight inside each group "
                          "(Maxwellian, then $1/E$) they agree to 1–5 %. "
                          "With a Maxwellian in every group, the 1–4 eV "
                          "groups are off by 20–25 %: there the true "
                          "in-group spectrum is $1/E$.",
                    recipe=_TWO_ROUTES + """
                        # Day 8 again, with weight=None: a Maxwellian inside every group
                        nuc = data["nuclides"]
                        mats = {n: thermal_matrix(b, 580.0, nuc[n]["awr"], nuc[n]["thermal"]["scatter"])
                                for n in ("H1", "O16")}
                        maxw = medium_flux(mats)["flux"][th:] / du
                        maxw = maxw / maxw[j]
                        plot(b, {"library weight": day8 / ww, "Maxwellian weight": maxw / ww},
                             logx=True, xlim=[1e-3, 4.0], ylim=[0.7, 1.4])
                    """),
    ]


def group_integral(e, f, lo, hi):
    """int_lo^hi f dE by the trapezoidal rule on the points of e inside the
    group plus both edges (f interpolated there)."""
    m = (e > lo) & (e < hi)
    ee = np.concatenate([[lo], e[m], [hi]])
    return _trapz(np.interp(ee, e, f), ee)
