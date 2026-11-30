"""Day 2 checks: SLBW cross sections at 0 K."""

import math

import numpy as np

from ..data import default_cell, load_evaluation
from ..helpers import (effective_ri, linearize, resonance_grid,
                       sigma0_wigner)
from ..reference import day01, day02 as ref
from . import close, require, run_all

FUNCS = ["wavenumber", "slbw"]


def _nuc(name):
    return load_evaluation()["nuclides"][name]


def check_wavenumber(ns):
    """k = 2.196771e-3 awr/(awr+1) sqrt(E), vectorised."""
    e = np.array([1e-3, 0.0253, 6.674, 1e3])
    for name in ("U238", "H1"):
        awr = _nuc(name)["awr"]
        close(ns["wavenumber"](e, awr), ref.wavenumber(e, awr), 1e-9,
              f"wavenumber for {name}")


def check_peak(ns):
    """Capture at E0 of the 6.67 eV resonance has the Breit-Wigner height."""
    u8 = _nuc("U238")
    e0, j, gn, gg, gf = u8["resonances"][0]
    k0 = ref.wavenumber(e0, u8["awr"])
    gam = gn + gg + gf
    # Neighbouring resonances and the 1/v tail are ~1e-4 of the peak.
    peak = 4 * math.pi / k0 ** 2 * gn * gg / gam ** 2
    got = float(np.asarray(ns["slbw"](np.array([e0]), u8)["capture"])[0])
    close(got, peak, 1e-3, "sigma_gamma at 6.674 eV")


def check_interference(ns):
    """Interference dip below E0; potential scattering 4 pi a^2 for H, O."""
    u8 = _nuc("U238")
    e0 = u8["resonances"][0][0]
    e = np.array([e0 - 0.3, e0 + 0.3])
    el = np.asarray(ns["slbw"](e, u8)["elastic"])
    pot = 4 * math.pi * u8["ap"] ** 2
    require(el[0] < 0.9 * pot,
            f"elastic just below 6.67 eV is {el[0]:.3g} b; expected a dip "
            f"below the potential {pot:.3g} b")
    require(el[1] > pot, "elastic just above 6.67 eV should exceed potential")
    for name in ("H1", "O16"):
        nuc = _nuc(name)
        el = np.asarray(ns["slbw"](np.array([1e-3, 1.0]), nuc)["elastic"])
        close(el, [4 * math.pi * nuc["ap"] ** 2] * 2, 1e-4,
              f"{name} elastic (no resonances: 4 pi a^2)")


def check_against_reference(ns):
    """All partials of U-235 and U-238 on a fine grid match the reference."""
    for name in ("U235", "U238"):
        nuc = _nuc(name)
        e = resonance_grid(nuc, 1e-3, 250.0, per_decade=40, per_resonance=41)
        got = ns["slbw"](e, nuc)
        want = ref.slbw(e, nuc)
        for key in ("capture", "fission", "elastic"):
            close(got[key], want[key], 1e-7, f"{name} {key}")
        close(got["total"],
              np.asarray(got["capture"]) + np.asarray(got["fission"])
              + np.asarray(got["elastic"]), 1e-12, f"{name} total = sum")


def check_thermal(ns):
    """At 0.0253 eV resonances + 1/v background give the 2200 m/s values."""
    for name in ("U235", "U238"):
        nuc = _nuc(name)
        x = ns["slbw"](np.array([0.0253]), nuc)
        for key in ("capture", "fission"):
            want = nuc["thermal"][key]
            if want > 0:
                close(float(np.asarray(x[key])[0]), want, 1e-6,
                      f"{name} {key} at 0.0253 eV")


CHECKS = [
    ("Wavenumber", check_wavenumber),
    ("Breit-Wigner peak height", check_peak),
    ("Interference dip and potential scattering", check_interference),
    ("U-235 and U-238 match the reference", check_against_reference),
    ("2200 m/s values recovered", check_thermal),
]


def run(ns):
    """Run the Day 2 checks on the reader's namespace."""
    return run_all(CHECKS, ns)


def k_from_capture(slbw_like, temperature=None, linearize=linearize):
    """k-inf of the default cell with p from an NR resonance integral.

    The resonance integral is computed from ``slbw_like(E, nuc)`` (or
    ``slbw_like(E, nuc, T)`` when ``temperature`` is given) for U-238 above
    1 eV, with the Wigner sigma0 of an isolated rod, on ``resonance_grid``
    refined by ``linearize`` (capture and total to 0.1 %; None: not
    refined).
    """
    data = load_evaluation()
    cell = default_cell()
    N = day01.number_densities(cell, data)
    V = day01.cell_volumes(cell)
    u8 = data["nuclides"]["U238"]
    e = resonance_grid(u8, 1.0, u8["resolved_range"][1],
                       temperature=temperature or 0.0)

    def xs(en):
        return (slbw_like(en, u8) if temperature is None
                else slbw_like(en, u8, temperature))
    if linearize is not None:
        e = np.asarray(linearize(lambda en: np.vstack(
            [xs(en)["capture"], xs(en)["total"]]), e))
    x = xs(e)
    s0 = sigma0_wigner(cell, N, V, data)
    ri = effective_ri(e, x["capture"], x["total"], s0,
                      sigma_p=4.0 * np.pi * u8["ap"] ** 2)
    r = day01.k_inf_four_factor(cell, N, V, data, ri=ri)
    r["ri"] = ri
    return r


def kmeter(ns):
    """k-inf with p from the reader's 0 K resonances."""
    r = k_from_capture(ns["slbw"])
    return {"k": r["k"], "factors": {k: r[k] for k in ("epsilon", "p", "f",
                                                       "eta")},
            "note": f"p from your U-238 resonances at 0 K on the "
                    f"linearized grid (I_eff = {r['ri']:.2f} b, Wigner, "
                    f"isolated rod)"}


def figures(ns):
    """One resonance, then all of U-238, then U-235."""
    from .. import figs
    u8, u5 = _nuc("U238"), _nuc("U235")
    # Only the first level, so the plot is one Breit-Wigner shape. Summing
    # SLBW levels can push elastic below zero in the dips (no multilevel
    # interference); plot.js drops those points on a log axis.
    one = dict(u8, resonances=u8["resonances"][:1])
    e0 = one["resonances"][0][0]
    e1 = np.linspace(e0 - 0.7, e0 + 0.7, 2001)
    x1 = ns["slbw"](e1, one)
    pot = 4 * math.pi * u8["ap"] ** 2
    e2 = resonance_grid(u8, 1.0, 200.0)
    x2 = ns["slbw"](e2, u8)
    e3 = resonance_grid(u5, 0.01, 25.0)
    x3 = ns["slbw"](e3, u5)
    # midpoint test of the start grid and of the linearized grid
    def miss(grid):
        mid = 0.5 * (grid[1:] + grid[:-1])
        y = ref.slbw(grid, u8)["capture"]
        ym = ref.slbw(mid, u8)["capture"]
        return mid, np.abs(ym - 0.5 * (y[1:] + y[:-1])) / np.abs(ym)
    cap = lambda x: ns["slbw"](x, u8)["capture"]
    m0, r0 = miss(e2)
    m1, r1 = miss(np.asarray(linearize(cap, e2)))
    lin_fig = figs.figure(
        "Is the grid fine enough? Linear interpolation at the midpoints",
        "E (eV)", "|σ_lin − σ| / σ at the midpoint",
        [figs.dots(m0, r0, f"start grid ({len(e2)} points)"),
         figs.dots(m1, r1, f"linearized ({len(m1) + 1} points)"),
         figs.line([1.0, 200.0], [1e-3, 1e-3], "0.1 %", dash=True)],
        logx=True, logy=True,
        about="U-238 capture at 0 K. On `resonance_grid` alone a straight "
              "line between neighbours misses the formula by up to 100 % "
              "in the far wings, where the log grid is coarse and the "
              "Lorentzian still bends. After `linearize` every midpoint is "
              "within 0.1 %.",
        recipe="""
            u8 = data["nuclides"]["U238"]
            cap = lambda x: slbw(x, u8)["capture"]
            curves = {}
            for name, E in (("start", resonance_grid(u8, 1.0, 200.0)),
                            ("linearized", linearize(cap, resonance_grid(u8, 1.0, 200.0)))):
                mid = 0.5 * (E[1:] + E[:-1])
                y = cap(E)
                curves[name] = (mid, abs(cap(mid) - 0.5 * (y[1:] + y[:-1])) / cap(mid))
            plot(None, curves, logx=True, logy=True)
        """)
    return [
        figs.figure(
            "One resonance: U-238 at 6.67 eV, 0 K", "E (eV)", "σ (b)",
            [figs.line(e1, x1["capture"], "capture"),
             figs.line(e1, x1["elastic"], "elastic"),
             figs.line(e1[[0, -1]], [pot, pot], "potential 4πa²",
                       dash=True)],
            logy=True,
            about="Your `slbw` on a copy of U-238 that keeps only its first "
                  "resonance, so you see one Breit–Wigner shape. Below "
                  "$E_0$ the elastic curve dips under the potential "
                  "scattering $4\\pi a^2$: the two amplitudes interfere.",
            recipe="""
                import math
                import numpy as np
                u8 = data["nuclides"]["U238"]
                one = dict(u8, resonances=u8["resonances"][:1])   # the 6.67 eV level only
                E = np.linspace(6.674 - 0.7, 6.674 + 0.7, 2001)
                xs = slbw(E, one)
                pot = 4 * math.pi * u8["ap"] ** 2
                plot(E, {"capture": xs["capture"], "elastic": xs["elastic"],
                         "potential": pot + 0 * E}, logy=True)
            """),
        figs.figure(
            "All resolved resonances of U-238", "E (eV)", "σ (b)",
            [figs.line(e2, x2["total"], "total"),
             figs.line(e2, x2["capture"], "capture")],
            logx=True, logy=True,
            about="Every row of U-238's `resonances`, 1–200 eV, at 0 K. "
                  "`resonance_grid` places enough points on each peak.",
            recipe="""
                u8 = data["nuclides"]["U238"]
                E = resonance_grid(u8, 1.0, 200.0)
                xs = slbw(E, u8)
                plot(E, {"total": xs["total"], "capture": xs["capture"]},
                     logx=True, logy=True)
            """),
        figs.figure(
            "U-235: fission and capture", "E (eV)", "σ (b)",
            [figs.line(e3, x3["fission"], "fission"),
             figs.line(e3, x3["capture"], "capture")],
            logx=True, logy=True,
            about="The same for U-235, 0.01–25 eV: the $1/v$ background "
                  "dominates at thermal energies, with resonances above "
                  "0.3 eV.",
            recipe="""
                u5 = data["nuclides"]["U235"]
                E = resonance_grid(u5, 0.01, 25.0)
                xs = slbw(E, u5)
                plot(E, {"fission": xs["fission"], "capture": xs["capture"]},
                     logx=True, logy=True)
            """),
        lin_fig,
    ]
