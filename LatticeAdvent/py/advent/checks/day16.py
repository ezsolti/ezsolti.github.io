"""Day 16 checks: the Dancoff correction."""

import math

import numpy as np

from ..data import default_cell, load_evaluation
from ..helpers import cylinder_escape, lattice_dancoff
from ..pointwise import pointwise
from ..reference import day01, day14 as r14, day16 as ref
from . import close, require, run_all
from .day14 import T_FUEL, _u8, base_ri, fuel, resolved, window_captures

FUNCS = ["sauer_dancoff"]
GIVEN = ["moderator_sigma", "lattice_escape"]
_CACHE = {}


def water_sigma(ns=None):
    """Sigma_m of the cell's water (1/cm), with the reader's function if
    given."""
    data, cell = load_evaluation(), default_cell()
    N = day01.number_densities(cell, data)["water"]
    f = ns["moderator_sigma"] if ns else ref.moderator_sigma
    return float(f(N, data))


def carlvik_dancoff():
    """Carlvik's direct lattice Dancoff of our cell (cached)."""
    if "C" not in _CACHE:
        cell = default_cell()
        _CACHE["C"] = lattice_dancoff(cell["r_fuel"], cell["pitch"],
                                      water_sigma())
    return _CACHE["C"]


def cell_dancoff(ns):
    """The reader's Sauer Dancoff of our cell."""
    cell = default_cell()
    return float(ns["sauer_dancoff"](cell["r_fuel"], cell["pitch"],
                                     water_sigma(ns), cell["lattice"]))


# ---------------------------------------------------------------- checks

def check_sigma_m(ns):
    data = load_evaluation()
    close(water_sigma(ns), water_sigma(), 1e-12,
          "Sigma_m of the water, from 4 pi a^2 of H and O")
    N = {"O16": 0.03, "U238": 0.01}
    close(float(ns["moderator_sigma"](N, data)),
          ref.moderator_sigma(N, data), 1e-12, "a made-up mixture")


def check_sauer(ns):
    """Against the reference, and its limits."""
    for (r, d, s, lat) in ((0.3, 1.0, 0.8, "square"), (0.4, 1.0, 0.5, "square"),
                           (0.4096, 1.26, 1.06, "square"),
                           (0.1, 1.0, 3.0, "square"), (0.3, 1.0, 1.5, "hex"),
                           (0.45, 1.3, 0.3, "hex")):
        close(float(ns["sauer_dancoff"](r, d, s, lat)),
              ref.sauer_dancoff(r, d, s, lat), 1e-10,
              f"{lat} lattice, r = {r}, pitch = {d}, Sigma_m = {s}")
    c0 = float(ns["sauer_dancoff"](0.3, 1.0, 1e-9, "square"))
    close(c0, 1.0, 1e-6, "transparent moderator: every neutron that leaves "
          "a rod enters another one, C = 1")
    c_inf = float(ns["sauer_dancoff"](0.3, 1.0, 1e3, "square"))
    require(c_inf < 1e-6, f"black moderator: C = {c_inf:.2g}, expected 0")
    c = cell_dancoff(ns)
    cc = carlvik_dancoff()
    require(abs(c - cc) < 0.01, f"our cell: Sauer {c:.4f} against Carlvik's "
            f"direct method {cc:.4f}, expected within 0.01")


def check_lattice_escape(ns):
    x = np.array([0.0, 0.3, 1.0, 3.0, 30.0])
    p = cylinder_escape(x, 0.5)
    for C in (0.0, 0.3, 0.8):
        close(np.asarray(ns["lattice_escape"](p, x, C), dtype=float),
              ref.lattice_escape(p, x, C), 1e-12, f"exact P, C = {C}")
    close(np.asarray(ns["lattice_escape"](p, x, 0.0), dtype=float), p, 1e-12,
          "C = 0: the isolated rod")
    pw = 1.0 / (1.0 + x)
    C = 0.3
    close(np.asarray(ns["lattice_escape"](pw, x, C), dtype=float),
          (1 - C) / (x + 1 - C), 1e-12,
          "Wigner's P: still rational, (1 - C)/(x + 1 - C)")
    require(float(ns["lattice_escape"](0.5, 1.0, 1.0)) == 0.0,
            "C = 1: no neutron reaches the moderator")


def run(ns):
    from . import missing
    gone = missing(ns, FUNCS + GIVEN)
    if gone:
        return [{"name": "Functions defined", "ok": False,
                 "detail": "missing: " + ", ".join(gone)}]
    return run_all([
        ("Moderator cross section", check_sigma_m),
        ("Sauer's Dancoff correction", check_sauer),
        ("Escape into the lattice's moderator", check_lattice_escape),
    ], ns)


# ---------------------------------------------------------------- k-meter

def window(ns):
    """Window captures per group in the lattice (the reader's Sauer C and
    lattice_escape on the exact P) and for the isolated rod (Day 14)."""
    if "w" not in _CACHE:
        N, sb, r, sp = fuel()
        nu, lbar = N["U238"], 2 * r
        C = cell_dancoff(ns)
        lat = window_captures(lambda e, xs, lam: r14.rod_flux(
            e, xs, nu, sb, lam, sp, lambda S: np.asarray(ns["lattice_escape"](
                cylinder_escape(S, r), S * lbar, C), dtype=float)))
        iso = window_captures(lambda e, xs, lam: r14.rod_flux(
            e, xs, nu, sb, lam, sp, lambda S: cylinder_escape(S, r)),
            key="exact")
        _CACHE["w"] = (lat, iso, C)
    return _CACHE["w"]


def kmeter(ns):
    """Day 13's k with the lattice's escape (exact P, Sauer's C) in the
    resolved window."""
    from .day12 import k_with_ri
    ri13, wig = base_ri()
    lat, iso, C = window(ns)
    ri = ri13 + resolved(lat) - wig
    k, f = k_with_ri(ri)
    return {"k": k, "factors": f,
            "note": f"p with the rod in its lattice (Sauer's C = {C:.3f}) "
                    f"between 3 and 200 eV: captures there "
                    f"{resolved(lat):.2f} b (isolated rod "
                    f"{resolved(iso):.2f} b), I_eff = {ri:.1f} b"}


# ---------------------------------------------------------------- figures

def figures(ns):
    """C against the pitch; P in the lattice; the window's captures."""
    from .. import figs
    cell = default_cell()
    r, sm = cell["r_fuel"], water_sigma(ns)
    pitches = np.array([0.9, 1.0, 1.1, 1.26, 1.4, 1.6, 1.8, 2.1, 2.5])
    if "scan" not in _CACHE:
        _CACHE["scan"] = [lattice_dancoff(r, d, sm, n_y=64, n_a=64)
                          for d in pitches]
    carl = _CACHE["scan"]
    sauer = [float(ns["sauer_dancoff"](r, d, sm, "square")) for d in pitches]
    x = np.geomspace(0.01, 100.0, 161)
    p = cylinder_escape(x, 0.5)
    C = cell_dancoff(ns)
    pl = np.asarray(ns["lattice_escape"](p, x, C), dtype=float)
    lat, iso, _ = window(ns)
    from .day12 import window as w12
    w = w12()
    du = np.log(w[:-1] / w[1:])
    return [
        figs.figure(
            "Dancoff correction of our rod against the lattice pitch",
            "pitch (cm)", "C",
            [figs.line(pitches, carl, "Carlvik's direct method (provided)"),
             figs.line(pitches, sauer, "Sauer (yours)", dash=True)],
            about=f"Square lattice of our rod ($r$ = {r} cm) in our water "
                  f"($\\Sigma_m$ = {sm:.3f} /cm). At our pitch, 1.26 cm, "
                  f"Sauer gives {C:.3f} and Carlvik's direct method "
                  f"{carlvik_dancoff():.3f}: almost a third of the "
                  f"neutrons that leave a rod enter the next one without "
                  f"touching the water. Rods in contact (pitch 0.82 cm) "
                  f"would shade each other most; at 2.5 cm the rods are "
                  f"nearly isolated.",
            recipe="""
                import numpy as np
                from advent.helpers import lattice_dancoff
                from advent.reference.day01 import number_densities
                sm = moderator_sigma(number_densities(cell, data)["water"], data)
                r = cell["r_fuel"]
                pitches = [0.9, 1.0, 1.1, 1.26, 1.4, 1.6, 1.8, 2.1, 2.5]
                plot(pitches, {
                    "Carlvik's direct method": [lattice_dancoff(r, d, sm, n_y=64, n_a=64) for d in pitches],
                    "Sauer": [sauer_dancoff(r, d, sm) for d in pitches]})
            """),
        figs.figure(
            "Escape to the moderator: isolated rod and the rod in its lattice",
            "Σt·ℓ̄ of the rod", "P",
            [figs.line(x, p, "isolated rod (exact)"),
             figs.line(x, pl, f"in the lattice, C = {C:.3f}", dash=True)],
            logx=True, logy=True,
            about="Your `lattice_escape` with the exact $P$ of the cylinder. "
                  "A thin rod lets a neutron cross into the next rod and "
                  "out again, so in the lattice the escape still tends to "
                  "1 there. For a black rod, $1 - C$ of the escaping "
                  "neutrons reach the water: the curve drops by 30 %.",
            recipe="""
                import numpy as np
                from advent.helpers import cylinder_escape
                from advent.reference.day01 import number_densities
                sm = moderator_sigma(number_densities(cell, data)["water"], data)
                C = sauer_dancoff(cell["r_fuel"], cell["pitch"], sm)
                x = np.geomspace(0.01, 100.0, 161)          # Sigma_t lbar
                p = cylinder_escape(x, 0.5)                 # lbar = 1, r = 0.5
                plot(x, {"isolated rod": p, "in the lattice": lattice_escape(p, x, C)},
                     logx=True, logy=True)
            """),
        figs.figure(
            "U-238 capture in the rod per unit lethargy: isolated and in the lattice",
            "E (eV)", "∫σcφ dE / Δu (b)",
            [figs.steps(w, iso / du, "isolated rod (Day 14)"),
             figs.steps(w, lat / du, "in the lattice", dash=True)],
            logx=True, logy=True,
            about=f"Captures per group between 1000 and 3 eV with λ = 0.2. "
                  f"The shadowing takes {1 - lat.sum() / iso.sum():.0%} of "
                  f"the window's captures away: from {iso.sum():.2f} b to "
                  f"{lat.sum():.2f} b.",
            recipe="""
                import math
                import numpy as np
                from advent.helpers import cylinder_escape, slowing_down_exact
                from advent.reference.day01 import number_densities
                from advent.reference.day12 import background_sigma0
                from advent.reference.day14 import rod_flux, resonance_integral
                N = number_densities(cell, data)
                nu, r = N["fuel"]["U238"], cell["r_fuel"]
                sb = background_sigma0(N["fuel"], "U238", {}, data)
                C = sauer_dancoff(r, cell["pitch"], moderator_sigma(N["water"], data))
                u8 = data["nuclides"]["U238"]
                sp = 4 * np.pi * u8["ap"] ** 2
                bounds = data["groups"][12:25]
                E, _, xs = slowing_down_exact(u8, 900.0, 62.46, bounds=bounds)
                iso = lambda S: cylinder_escape(S, r)
                lat = lambda S: lattice_escape(cylinder_escape(S, r), S * 2 * r, C)
                out = {"isolated rod": [], "in the lattice": []}
                for g in range(len(bounds) - 1):
                    hi, lo = bounds[g], bounds[g + 1]
                    for name, esc in (("isolated rod", iso), ("in the lattice", lat)):
                        phi = rod_flux(E, xs, nu, sb, 0.2, sp, esc)
                        out[name].append(resonance_integral(E, xs["capture"], phi, lo, hi)
                                         / math.log(hi / lo))
                plot(bounds, out, logx=True, logy=True)
            """),
    ]
