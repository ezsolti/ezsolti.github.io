"""Day 4 checks: weight function, group averages, resonance integral."""

import math

import numpy as np

from ..data import K_BOLTZMANN, load_evaluation
from ..pointwise import fine_grid, pointwise
from ..reference import day04 as ref
from . import close, require, run_all

FUNCS = ["weight_function", "group_average", "resonance_integral",
         "infinite_dilution"]

_BOUNDS = np.array([1e4, 1e3, 100.0, 10.0, 1.0])


def _grid():
    return np.unique(np.concatenate([np.geomspace(1.0, 1e4, 4001), _BOUNDS]))


def check_weight(ns):
    """Maxwellian below 5 kT, 1/E above, continuous at the joint."""
    for t in (300.0, 580.0):
        kt = K_BOLTZMANN * t
        e = np.array([0.2 * kt, kt, 4.999 * kt, 5.001 * kt, 100 * kt, 1e3])
        got = np.asarray(ns["weight_function"](e, t))
        close(got, ref.weight_function(e, t), 1e-9, f"weight at {t:g} K")
        require(abs(got[2] / got[3] - 1) < 2e-3,
                f"weight jumps at 5 kT ({got[2]:.4g} vs {got[3]:.4g})")
        close(got[4:], 1 / e[4:], 1e-12, "weight above 5 kT is 1/E")


def check_flat_and_one_over_v(ns):
    """A constant averages to itself; 1/v with 1/E weight has a closed form."""
    e = _grid()
    flat = np.asarray(ns["group_average"](e, np.full_like(e, 7.0), _BOUNDS,
                                          1 / e))
    close(flat, np.full(4, 7.0), 1e-12, "group average of a constant 7 b")
    got = np.asarray(ns["group_average"](e, 1 / np.sqrt(e), _BOUNDS, 1 / e))
    hi, lo = _BOUNDS[:-1], _BOUNDS[1:]
    want = 2 * (lo ** -0.5 - hi ** -0.5) / np.log(hi / lo)
    close(got, want, 1e-5, "1/sqrt(E) averaged with weight 1/E")
    require(np.asarray(got).shape == (4,), "one value per group")


def check_weight_matters(ns):
    """The average uses the weight it is given (not always 1/E)."""
    e = _grid()
    s = np.log(e)
    for w in (np.ones_like(e), e ** -2.0):
        close(ns["group_average"](e, s, _BOUNDS, w),
              ref.group_average(e, s, _BOUNDS, w), 1e-10,
              "group average with a different weight")


def check_resonance_integral(ns):
    """U-238 capture resonance integral above 0.5 eV against the reference."""
    data = load_evaluation()
    u8 = data["nuclides"]["U238"]
    e = fine_grid(data, 0.0)
    cap = pointwise(u8, e)["capture"]
    got = ns["resonance_integral"](e, cap)
    close(got, ref.resonance_integral(e, cap), 1e-9, "RI of U-238 (0 K)")
    # 1/v alone: int_{0.5} s0 sqrt(0.0253/E) dE/E = 2 s0 sqrt(0.0253/0.5).
    one_v = 2.0 * np.sqrt(0.0253 / e)
    close(ns["resonance_integral"](e, one_v), 4 * math.sqrt(0.0253 / 0.5)
          * (1 - math.sqrt(0.5 / e[-1])), 1e-4, "RI of a 1/v cross section")


def check_library(ns):
    """Infinite-dilution library of all nuclides matches the reference."""
    data = load_evaluation()
    got = ns["infinite_dilution"](data, 900.0, 580.0)
    want = ref.infinite_dilution(data, 900.0, 580.0)
    for name in data["nuclides"]:
        for r in ("capture", "fission", "elastic", "total"):
            close(got[name][r], want[name][r], 1e-8, f"{name} {r}")


CHECKS = [
    ("Weight: Maxwellian joined to 1/E", check_weight),
    ("Constant and 1/v cross sections", check_flat_and_one_over_v),
    ("The weight is used", check_weight_matters),
    ("Resonance integral", check_resonance_integral),
    ("Infinite-dilution library, all nuclides", check_library),
]


def run(ns):
    """Run the Day 4 checks on the reader's namespace."""
    return run_all(CHECKS, ns)


def kmeter(ns):
    """No new ingredient for k today (p needs shielding: Day 5)."""
    return None


def figures(ns):
    """Pointwise vs group values; the weight; all nuclides in groups."""
    from .. import figs
    data = load_evaluation()
    b = np.asarray(data["groups"], dtype=float)
    lib = ns["infinite_dilution"](data, 900.0, 580.0)
    e = lib["energy"]
    u8 = pointwise(data["nuclides"]["U238"], e, 900.0)
    w = np.asarray(ns["weight_function"](e, 580.0))
    xl = [0.3, 300.0]
    return [
        figs.figure("U-238 capture at 900 K: pointwise and its group "
                    "averages", "E (eV)", "σc (b)",
                    [figs.line(e, u8["capture"], "pointwise", xlim=xl),
                     figs.steps(b, lib["U238"]["capture"], "group average")],
                    logx=True, logy=True, xlim=xl,
                    about="Your `infinite_dilution` at 900 K fuel and 580 K "
                          "water. Each step is your `group_average` of the "
                          "pointwise capture over one group, weighted with "
                          "`weight_function`. In the resonance groups the "
                          "step sits far below the peaks: the weight is flat "
                          "there, so the average is mostly the valleys.",
                    recipe="""
                        lib = infinite_dilution(data, 900.0, 580.0)
                        E = lib["energy"]                          # the fine grid
                        u8 = pointwise(data["nuclides"]["U238"], E, 900.0)
                        bounds = data["groups"]                    # 39 boundaries
                        plot(E, {"pointwise": u8["capture"],
                                 "group average": (bounds, lib["U238"]["capture"])},
                             logx=True, logy=True, xlim=[0.3, 300.0])
                    """),
        figs.figure("Total cross section of every nuclide, 38 groups",
                    "E (eV)", "σt (b)",
                    [figs.steps(b, lib[n]["total"], n)
                     for n in ("U235", "U238", "H1", "O16")],
                    logx=True, logy=True,
                    about="The group total cross sections from your "
                          "`infinite_dilution`, one step per group. Hydrogen "
                          "is flat at 20 b until the thermal groups; U-238's "
                          "resonances become a few high steps.",
                    recipe="""
                        lib = infinite_dilution(data, 900.0, 580.0)
                        bounds = data["groups"]
                        plot(bounds, {n: lib[n]["total"]
                                      for n in ("U235", "U238", "H1", "O16")},
                             logx=True, logy=True)
                    """),
        figs.figure("The weight per unit lethargy, E·w(E): Maxwellian, "
                    "then flat (1/E)", "E (eV)", "E·w(E)",
                    [figs.line(e, e * w, "weight", xlim=[1e-4, 1e4])],
                    logx=True, xlim=[1e-4, 1e4],
                    about="Your `weight_function` at 580 K times $E$, i.e. "
                          "per unit lethargy. A Maxwellian bump around "
                          "$kT = 0.05$ eV joins a flat line: the $1/E$ "
                          "slowing-down spectrum.",
                    recipe="""
                        import numpy as np
                        E = np.geomspace(1e-4, 1e4, 2000)
                        w = weight_function(E, 580.0)
                        plot(E, {"E·w(E)": E * w}, logx=True)
                    """),
    ]
