"""Day 19 checks: first-flight collision probabilities in an annular cell."""

import math

import numpy as np

from .. import library as L
from ..data import load_evaluation
from ..helpers import annular_tracks, cylinder_escape
from ..reference import day18 as r18, day19 as ref
from . import close, require, run_all

FUNCS = ["collision_probabilities"]
GIVEN = ["pair_kernel", "self_kernel", "escape_kernel"]
_CACHE = {}
#: Rings of the k-meter's Wigner-Seitz cell: 3 in the fuel, 3 in the water.
N_FUEL, N_WATER = 3, 3


# ---------------------------------------------------------------- checks

def check_kernels(ns):
    t = np.array([0.0, 0.01, 0.3, 1.0, 4.0, 20.0])
    close(np.asarray(ns["self_kernel"](t), float) + 1.0,
          ref.self_kernel(t) + 1.0, 1e-10, "self_kernel")
    for g in (0.0, 0.5, 3.0):
        close(np.asarray(ns["escape_kernel"](t, g), float) + 1.0,
              ref.escape_kernel(t, g) + 1.0, 1e-10,
              f"escape_kernel, gap {g}")
        close(np.asarray(ns["pair_kernel"](t, 0.7, g), float) + 1.0,
              ref.pair_kernel(t, 0.7, g) + 1.0, 1e-10,
              f"pair_kernel, gap {g}")
    s = 1e-3
    require(abs(float(ns["self_kernel"](s))) < 1e-4,
            "a thin segment: almost no neutron born in it collides in it")
    big = 50.0
    close(float(ns["self_kernel"](big)), big - math.pi / 4, 1e-6,
          "a black segment: everything collides but what leaves its two "
          "ends, Ki3(0) = pi/4 per end and direction")


def check_cylinder(ns):
    """One annulus: the escape is Day 14's exact cylinder."""
    t = annular_tracks([0.5])
    for s in (0.05, 0.8, 2.44, 10.0):
        P, E = ns["collision_probabilities"](t, [s])
        close(float(np.asarray(E)[0]), float(cylinder_escape(s, 0.5)), 1e-5,
              f"Sigma = {s}: escape from a cylinder of radius 0.5 cm")
        close(float(np.asarray(P)[0, 0] + np.asarray(E)[0]), 1.0, 1e-6,
              "collide or escape")


def check_rings(ns):
    radii = L.wigner_seitz_radii()
    t = annular_tracks(radii)
    V = t["volumes"]
    for sig in ([0.6, 0.6, 0.6, 1.2, 1.2, 1.2], [5.0, 3.0, 0.4, 0.05, 2.0, 2.0],
                [30.0, 30.0, 30.0, 30.0, 30.0, 30.0]):
        s = np.asarray(sig)
        P, E = ns["collision_probabilities"](t, s)
        P, E = np.asarray(P, float), np.asarray(E, float)
        Pr, Er = ref.collision_probabilities(t, s)
        close(P + 1.0, Pr + 1.0, 1e-10, f"P_ij, Sigma = {sig}")
        close(E + 1.0, Er + 1.0, 1e-10, "P_esc")
        close(P.sum(axis=1) + E, np.ones(len(s)), 1e-6,
              "every neutron collides somewhere or escapes")
        M = (V * s)[:, None] * P
        require(np.max(np.abs(M - M.T)) <= 1e-10 * np.max(np.abs(M)),
                "reciprocity V_i Sigma_i P_ij = V_j Sigma_j P_ji")
    P, E = ns["collision_probabilities"](t, np.full(6, 500.0))
    require(np.all(np.diag(np.asarray(P)) > 0.95),
            "black rings: a neutron collides where it is born")


def run(ns):
    from . import missing
    gone = missing(ns, FUNCS + GIVEN)
    if gone:
        return [{"name": "Functions defined", "ok": False,
                 "detail": "missing: " + ", ".join(gone)}]
    return run_all([
        ("Chord kernels", check_kernels),
        ("A single cylinder", check_cylinder),
        ("Fuel and water rings", check_rings),
    ], ns)


# ---------------------------------------------------------------- k-meter

def regions(micro):
    """Day 18's region data (reference), one per ring."""
    key = id(micro)
    if key not in _CACHE:
        N, _ = L.cell_geometry()
        F = r18.transport_corrected(r18.region_library(N["fuel"],
                                                       micro["fuel"]))
        W = r18.transport_corrected(r18.region_library(N["water"],
                                                       micro["water"]))
        _CACHE[key] = [F] * N_FUEL + [W] * N_WATER
    return _CACHE[key]


def solve(ns, track):
    """(k, factors, phi[ring, group], tracks) of the Wigner-Seitz cell by
    collision probabilities (white boundary), one data track."""
    if track == "ours":
        micro, chi = L.micro_ours(), L.chi_ours()
    else:
        micro = L.micro_endf()
        chi = micro["chi"]
    regs = regions(micro)
    t = annular_tracks(L.wigner_seitz_radii(N_FUEL, N_WATER))
    k, phi = L.cp_eigenvalue(regs, t, chi, ns["collision_probabilities"])
    b = np.asarray(load_evaluation()["groups"], dtype=float)
    f = L.rate_factors(regs, t["volumes"], phi, b,
                       [True] * N_FUEL + [False] * N_WATER)
    return k, f, phi, t


def kmeter(ns):
    """k of the real cell geometry: your P_ij, both data tracks."""
    k, f, _, _ = solve(ns, "ours")
    ke, fe, _, _ = solve(ns, "endf")
    return {"k": k, "factors": f, "convention": "rates",
            "note": "collision probabilities in the Wigner-Seitz cell (3 "
                    "fuel and 3 water rings, white boundary: Day 20 "
                    "builds that part), your P_ij, Day 18's library",
            "endf": {"k": ke, "factors": fe,
                     "note": "same method on ENDF/B-VIII.0 group data"}}


# ---------------------------------------------------------------- figures

def figures(ns):
    """Radial flux in three energy ranges; k by method and data."""
    from .. import figs, references
    b = np.asarray(load_evaluation()["groups"], dtype=float)
    k, f, phi, t = solve(ns, "ours")
    ke, fe, phie, _ = solve(ns, "endf")
    r = np.asarray(t["radii"])
    mid = np.sqrt(0.5 * (r ** 2 + np.concatenate([[0.0], r[:-1]]) ** 2))
    bands = (("thermal, < 0.625 eV", b[:-1] <= 0.625 * 1.0001),
             ("epithermal", (b[:-1] > 0.625 * 1.0001) & (b[1:] < 1e5 * 0.9999)),
             ("fast, > 0.1 MeV", b[1:] >= 1e5 * 0.9999))
    lines = []
    for name, m in bands:
        y = phi[:, m].sum(axis=1)
        lines.append(figs.line(mid, y / y[-1], name))
        ye = phie[:, m].sum(axis=1)
        lines.append(figs.line(mid, ye / ye[-1], name + ", ENDF", dash=True))
    from . import day18 as c18
    from ..reference import day18 as r18_
    k13 = c18.kmeter(vars(r18_))
    names = ["Day 18 smeared", "Day 19 CP"]
    ours = [k13["k"], k]
    endf = [k13["endf"]["k"], ke]
    V = np.asarray(t["volumes"])
    pth = phi[:, bands[0][1]].sum(axis=1)
    th = ((pth[:N_FUEL] * V[:N_FUEL]).sum() / V[:N_FUEL].sum()) / \
        ((pth[N_FUEL:] * V[N_FUEL:]).sum() / V[N_FUEL:].sum())
    return [
        figs.figure(
            "Flux across the cell, three energy bands (outer ring = 1)",
            "radius (cm)", "φ / φ(outer water ring)", lines,
            about="Ring fluxes from your `collision_probabilities`, with "
                  "the cell closed by a white boundary and iterated (Days "
                  "19–20 build that part). The thermal flux sags in the "
                  "fuel, where U-235 absorbs it: the average fuel flux is "
                  f"{th:.3f} of the water's. A smeared cell sets it to 1, "
                  "which is why its f was too high. The fast flux peaks in "
                  "the fuel, where it is born.",
            recipe="""
                import numpy as np
                from advent.helpers import annular_tracks
                from advent.library import (micro_ours, chi_ours, cell_geometry,
                                            wigner_seitz_radii, cp_eigenvalue)
                from advent.reference.day18 import region_library, transport_corrected
                N, _ = cell_geometry()
                micro = micro_ours()
                F = transport_corrected(region_library(N["fuel"], micro["fuel"]))
                W = transport_corrected(region_library(N["water"], micro["water"]))
                t = annular_tracks(wigner_seitz_radii(3, 3))
                k, phi = cp_eigenvalue([F] * 3 + [W] * 3, t, chi_ours(), collision_probabilities)
                b = np.array(data["groups"])
                r = t["radii"]
                mid = np.sqrt(0.5 * (r**2 + np.concatenate([[0.0], r[:-1]])**2))
                th = phi[:, b[:-1] <= 0.625].sum(axis=1)
                fast = phi[:, b[1:] >= 1e5].sum(axis=1)
                plot(mid, {"thermal": th / th[-1], "fast": fast / fast[-1]})
            """),
        figs.figure(
            "k∞: smeared cell and collision probabilities, two data sets",
            "", "k∞",
            [figs.bars(names + ["ENDF, smeared", "ENDF, CP"],
                       ours + endf, "k∞")],
            about="The same two calculations on our data and on "
                  "ENDF/B-VIII.0. With real data, the collision "
                  f"probabilities give {ke:.4f} and f is {fe['f']:.4f}. "
                  "The gap between the two data sets is our data.",
            recipe="""
                from advent.helpers import annular_tracks
                from advent.library import (micro_ours, micro_endf, chi_ours, cell_geometry,
                                            wigner_seitz_radii, cp_eigenvalue)
                from advent.reference.day18 import region_library, transport_corrected
                N, _ = cell_geometry()
                t = annular_tracks(wigner_seitz_radii(3, 3))

                def k(micro, chi):
                    F = transport_corrected(region_library(N["fuel"], micro["fuel"]))
                    W = transport_corrected(region_library(N["water"], micro["water"]))
                    return cp_eigenvalue([F] * 3 + [W] * 3, t, chi, collision_probabilities)[0]

                plot(["your data", "ENDF/B-VIII.0"],
                     {"k∞": [k(micro_ours(), chi_ours()),
                             k(micro_endf(), micro_endf()["chi"])]})
            """),
    ]
