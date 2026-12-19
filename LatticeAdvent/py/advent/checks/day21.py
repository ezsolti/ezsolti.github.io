"""Day 21 checks: factors, disadvantage factor, homogenised and two-group
constants of the cell."""

import numpy as np

from .. import library as L
from .. import references
from ..data import load_evaluation
from ..reference import day20 as r20, day21 as ref
from . import close, require, run_all
from .day19 import N_FUEL, N_WATER, regions

FUNCS = ["rate_factors", "disadvantage_factor", "homogenize"]
GIVEN = ["thermal", "collapse", "two_group_k"]
FUEL = [True] * N_FUEL + [False] * N_WATER
_CACHE = {}


def cell(dataset):
    """(regions, volumes, phi, chi, k) of the converged cell (reference
    Days 19-20)."""
    if dataset not in _CACHE:
        from .day20 import solve
        k, _, phi, _ = solve(vars(r20), dataset)
        micro = L.micro_ours() if dataset == "ours" else L.micro_endf()
        chi = L.chi_ours() if dataset == "ours" else micro["chi"]
        from .day20 import _tracks
        _CACHE[dataset] = (regions(micro), _tracks()["volumes"], phi, chi, k)
    return _CACHE[dataset]


def _bounds():
    return np.asarray(load_evaluation()["groups"], dtype=float)


def _toy():
    """Two regions, four groups (two above 0.625 eV)."""
    b = np.array([2e7, 1e5, 0.625 * 4, 0.625, 1e-5])
    F = {"total": np.array([0.3, 0.5, 0.9, 1.2]),
         "absorption": np.array([0.01, 0.04, 0.2, 0.5]),
         "nu_fission": np.array([0.02, 0.03, 0.3, 0.8]),
         "dtr": np.array([0.05, 0.01, 0.0, 0.0]),
         "scatter": np.array([[0.2, 0.09, 0.0, 0.0], [0.0, 0.4, 0.06, 0.0],
                              [0.0, 0.0, 0.6, 0.1], [0.0, 0.0, 0.05, 0.65]])}
    W = {"total": np.array([0.6, 1.0, 1.8, 2.6]),
         "absorption": np.array([0.0, 0.001, 0.01, 0.02]),
         "nu_fission": np.zeros(4),
         "dtr": np.array([0.3, 0.6, 1.0, 1.2]),
         "scatter": np.array([[0.3, 0.3, 0.0, 0.0], [0.0, 0.7, 0.299, 0.0],
                              [0.0, 0.0, 1.2, 0.59], [0.0, 0.0, 0.3, 2.28]])}
    phi = np.array([[1.0, 2.0, 0.8, 0.5], [1.1, 2.4, 1.0, 0.9]])
    return b, [F, W], np.array([0.3, 0.7]), phi


# ---------------------------------------------------------------- checks

def check_factors(ns):
    b, regs, V, phi = _toy()
    f = ns["rate_factors"](regs, V, phi, b, [True, False])
    fr = ref.rate_factors(regs, V, phi, b, [True, False])
    for key in ("epsilon", "p", "f", "eta"):
        close(float(f[key]), fr[key], 1e-10, f"toy cell: {key}")
    regs, V, phi, chi, k = cell("ours")
    f = ns["rate_factors"](regs, V, phi, _bounds(), FUEL)
    close(float(f["epsilon"] * f["p"] * f["f"] * f["eta"]), k, 1e-6,
          "the cell: eps p f eta = k-inf exactly (nothing leaks)")
    d = ns["disadvantage_factor"](phi, V, FUEL, _bounds())
    close(float(d), ref.disadvantage_factor(phi, V, FUEL, _bounds()), 1e-10,
          "disadvantage factor of the cell")
    require(1.0 < float(d) < 1.3, f"disadvantage factor {float(d):.3f}: "
            "the water's thermal flux should exceed the fuel's")


def check_homogenize(ns):
    b, regs, V, phi = _toy()
    h = ns["homogenize"](regs, V, phi)
    hr = ref.homogenize(regs, V, phi)
    for key in ("total", "absorption", "nu_fission", "scatter", "phi"):
        close(np.asarray(h[key], float), hr[key] + 0.0, 1e-10,
              f"homogenised {key}")
    regs, V, phi, chi, k = cell("ours")
    h = ns["homogenize"](regs, V, phi)
    A = np.diag(np.asarray(h["total"])) - np.asarray(h["scatter"]).T
    x = np.linalg.solve(A, np.asarray(chi))
    close(float(np.asarray(h["nu_fission"]) @ x), k, 1e-8,
          "the homogenised cell keeps k-inf (flux-volume weights keep "
          "every rate)")


def check_collapse(ns):
    regs, V, phi, chi, k = cell("ours")
    h = ref.homogenize(regs, V, phi)
    c = ns["collapse"](h, _bounds(), chi)
    cr = ref.collapse(h, _bounds(), chi)
    for key in ("total", "absorption", "nu_fission", "chi", "D", "phi",
                "scatter"):
        close(np.asarray(c[key], float) + 1.0, cr[key] + 1.0, 1e-10,
              f"two-group {key}")
    close(float(ns["two_group_k"](cr)), k, 1e-8,
          "two groups give back the 38-group k-inf")
    a = np.asarray(cr["total"]) - np.asarray(cr["scatter"]).sum(axis=1)
    close(a, cr["absorption"], 1e-8,
          "Sigma_t - sum of scatter = Sigma_a in both groups")


def run(ns):
    from . import missing
    gone = missing(ns, FUNCS + GIVEN)
    if gone:
        return [{"name": "Functions defined", "ok": False,
                 "detail": "missing: " + ", ".join(gone)}]
    return run_all([
        ("Four factors and disadvantage factor", check_factors),
        ("Homogenisation", check_homogenize),
        ("Two-group constants", check_collapse),
    ], ns)


# ---------------------------------------------------------------- k-meter

def two_group(ns, track):
    regs, V, phi, chi, k = cell(track)
    h = ns["homogenize"](regs, V, phi)
    return ns["collapse"](h, _bounds(), chi)


def kmeter(ns):
    out = {}
    for track in ("ours", "endf"):
        regs, V, phi, chi, k = cell(track)
        f = ns["rate_factors"](regs, V, phi, _bounds(), FUEL)
        c = two_group(ns, track)
        out[track] = (float(ns["two_group_k"](c)), f, c,
                      float(ns["disadvantage_factor"](phi, V, FUEL,
                                                      _bounds())))
    k, f, c, d = out["ours"]
    ke, fe, ce, de = out["endf"]
    D = np.asarray(c["D"])
    return {"k": k, "factors": f, "convention": "rates",
            "note": f"your factors and two-group constants: disadvantage "
                    f"factor {d:.3f}, D = {D[0]:.2f} / {D[1]:.2f} cm",
            "endf": {"k": ke, "factors": fe,
                     "note": f"same method on ENDF/B-VIII.0 group data, "
                             f"disadvantage factor {de:.3f}"}}


# ---------------------------------------------------------------- figures

def figures(ns):
    from .. import figs
    from . import day01 as c1
    from ..reference import day01 as r1
    b = _bounds()
    du = np.log(b[:-1] / b[1:])
    lines = []
    for track, dash in (("ours", False), ("endf", True)):
        regs, V, phi, chi, k = cell(track)
        v = np.asarray(V)
        fu = (v[:N_FUEL, None] * phi[:N_FUEL]).sum(0) / v[:N_FUEL].sum()
        wa = (v[N_FUEL:, None] * phi[N_FUEL:]).sum(0) / v[N_FUEL:].sum()
        s = wa[b[1:] >= 1.0][-1] / du[b[1:] >= 1.0][-1]
        name = "" if track == "ours" else ", ENDF"
        lines.append(figs.steps(b, fu / du / s, "fuel" + name, dash=dash))
        lines.append(figs.steps(b, wa / du / s, "water" + name, dash=dash))
    names = ["ε", "p", "f", "η"]
    keys = ["epsilon", "p", "f", "eta"]
    series = []
    f1 = c1.kmeter(vars(r1))["factors"]
    km = kmeter(ns)
    fo, fe = km["factors"], km["endf"]["factors"]
    for label, f in (("Day 1", f1), ("your data", fo)):
        series.append(figs.dots([1, 2, 3, 4],
                                [f[k_] / fe[k_] for k_ in keys], label))
    c = two_group(ns, "ours")
    ce = two_group(ns, "endf")
    about2 = ("Each factor over the same cell calculation on "
              "ENDF/B-VIII.0 (0.625 eV cut, reaction rates). "
              "Day 1's ε and p are the textbook split, fast fission of "
              "U-238 and its resonance escape, and they cannot be compared "
              "one by one; their product can. Our data miss most in ε "
              "and p, through U-235. "
              f"Two-group D: yours {c['D'][0]:.2f} / {c['D'][1]:.2f} "
              f"cm, ENDF {ce['D'][0]:.2f} / {ce['D'][1]:.2f} cm.")
    return [
        figs.figure(
            "Spectrum in the fuel and in the water",
            "E (eV)", "φ / Δu (water at 1 eV = 1)", lines,
            logx=True, logy=True,
            about="Per unit lethargy, area-averaged over the fuel and the "
                  "water rings. Above 1 eV the two are nearly the same: "
                  "fast neutrons cross the cell many times before they "
                  "slow down. Below, the fuel's flux sags (the disadvantage "
                  "factor) and the water's Maxwellian peaks near 2kT, about "
                  "0.1 eV, a little hotter than the water's 580 K because "
                  "absorption removes the slowest neutrons. In the resonance groups the "
                  "fuel's flux dips where U-238 absorbs.",
            recipe="""
                import numpy as np
                from advent.checks.day21 import cell
                regs, V, phi, chi, k = cell("ours")
                b = np.array(data["groups"])
                du = np.log(b[:-1] / b[1:])
                v = np.asarray(V)
                fu = (v[:3, None] * phi[:3]).sum(0) / v[:3].sum()
                wa = (v[3:, None] * phi[3:]).sum(0) / v[3:].sum()
                s = wa[b[1:] >= 1.0][-1] / du[b[1:] >= 1.0][-1]
                plot(b, {"fuel": fu / du / s, "water": wa / du / s},
                     logx=True, logy=True)
            """),
        figs.figure(
            "Four factors against the ENDF/B-VIII.0 track", "ε, p, f, η",
            "factor / ENDF track",
            series, about=about2,
            recipe="""
                from advent.checks.day21 import cell
                fuel = [True] * 3 + [False] * 3
                regs, V, phi, chi, k = cell("ours")
                f = rate_factors(regs, V, phi, data["groups"], fuel)
                regs, V, phi, chi, k = cell("endf")
                fe = rate_factors(regs, V, phi, data["groups"], fuel)
                keys = ["epsilon", "p", "f", "eta"]
                plot([1, 2, 3, 4], {"your data": [f[q] / fe[q] for q in keys]})
            """),
    ]
