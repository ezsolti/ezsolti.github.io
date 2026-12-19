"""Day 22 checks: interface currents between pin cells (DP0)."""

import math

import numpy as np

from .. import library as L
from ..data import load_evaluation
from ..helpers import annular_tracks
from ..reference import day19 as r19, day22 as ref
from . import close, require, run_all
from .day19 import N_FUEL, N_WATER, regions

FUNCS = ["incoming", "group_solve"]
GIVEN = ["cell_response"]
NX = NY = 3
HOLE = 4                     # the centre cell of the 3 x 3 cluster
_CACHE = {}


def _bounds():
    return np.asarray(load_evaluation()["groups"], dtype=float)


def cells(track):
    """(fuel cell, water cell, chi): Days 18-19 regions and rings. The
    water cell has the pin cell's area, in three equal-area rings."""
    if track not in _CACHE:
        if track == "ours":
            micro, chi = L.micro_ours(), L.chi_ours()
        else:
            micro = L.micro_endf()
            chi = micro["chi"]
        regs = regions(micro)
        t = annular_tracks(L.wigner_seitz_radii(N_FUEL, N_WATER))
        R = t["radii"][-1]
        tw = annular_tracks([R * math.sqrt((i + 1) / 3) for i in range(3)])
        _CACHE[track] = ({"regions": regs, "tracks": t},
                         {"regions": [regs[-1]] * 3, "tracks": tw}, chi)
    return _CACHE[track]


def layout(track, hole):
    fuel, water, chi = cells(track)
    lay = [fuel] * (NX * NY)
    if hole:
        lay[HOLE] = water
    return lay, chi


def cluster(ns, track, hole):
    """(k, pin powers (ny, nx), mean 1 over the fuel pins, outers)."""
    key = (track, hole, id(ns.get("group_solve")))
    if key not in _CACHE:
        lay, chi = layout(track, hole)
        k, phi, it = L.cluster_eigenvalue(
            lay, chi, r19.collision_probabilities, ns["group_solve"], NX, NY,
            _bounds())
        pw = np.array([float(c["tracks"]["volumes"]
                             @ (np.array([r["nu_fission"] for r in
                                          c["regions"]]) * p).sum(axis=1))
                       for c, p in zip(lay, phi)])
        m = pw > 0
        pw = pw / pw[m].mean()
        _CACHE[key] = (float(k), pw.reshape(NY, NX), it, phi)
    return _CACHE[key][:3]


def _toy_cell(sig, s, radii):
    t = annular_tracks(radii)
    P, E = r19.collision_probabilities(t, np.asarray(sig, float))
    return t, P, E


# ---------------------------------------------------------------- checks

def check_response(ns):
    for sig in ([0.5, 0.5, 1.2], [8.0, 0.3, 2.0]):
        t, P, E = _toy_cell(sig, None, [0.3, 0.45, 0.7])
        r = ns["cell_response"](P, E, t["volumes"], sig, 0.7)
        rr = ref.cell_response(P, E, t["volumes"], sig, 0.7)
        close(np.asarray(r["P_s"], float), rr["P_s"], 1e-10,
              "P_s: where an entering neutron collides")
        close(float(r["P_ss"]) + 1.0, rr["P_ss"] + 1.0, 1e-10,
              "P_ss: entering neutrons that cross without a collision")
        close(float(np.sum(r["P_s"]) + r["P_ss"]), 1.0, 1e-10,
              "an entering neutron collides or leaves")


def check_incoming(ns):
    o = np.arange(1.0, 10.0).reshape(3, 3)
    close(np.asarray(ns["incoming"](o), float), ref.incoming(o), 1e-12,
          "incoming neutrons of a 3 x 3 cluster")
    u = np.full((3, 3), 2.0)
    close(np.asarray(ns["incoming"](u), float), u, 1e-12,
          "equal cells: what goes out comes back in")
    c = np.zeros((3, 3))
    c[1, 1] = 4.0
    got = np.asarray(ns["incoming"](c), float)
    close(got[1] + 1.0, np.array([1.0, 0.0, 1.0]) + 1.0, 1e-12,
          "the centre's four faces feed its four neighbours a quarter each")
    close(float(got.sum()), 4.0, 1e-12, "nothing is lost between cells")
    close(np.asarray(ns["incoming"](np.array([[3.0]])), float),
          np.array([[3.0]]), 1e-12, "a single cell with reflective faces")


def check_group(ns):
    cells_, q = [], []
    for k, (sig, s, qq) in enumerate((([0.5, 0.5, 1.2], [0.3, 0.3, 1.0],
                                       [1.0, 1.0, 0.0]),
                                      ([1.2, 1.2, 1.2], [1.0, 1.0, 1.0],
                                       [0.0, 0.0, 0.0]),
                                      ([8.0, 0.3, 2.0], [0.1, 0.2, 1.9],
                                       [2.0, 0.5, 0.0]),
                                      ([0.6, 0.6, 1.2], [0.4, 0.4, 1.1],
                                       [0.0, 1.0, 0.0]))):
        t, P, E = _toy_cell(sig, s, [0.3, 0.45, 0.7])
        cells_.append({"V": t["volumes"], "sigma": np.asarray(sig, float),
                       "self": np.asarray(s, float),
                       "resp": ref.cell_response(P, E, t["volumes"], sig,
                                                 0.7)})
        q.append(np.asarray(qq, float))
    phi, out = ns["group_solve"](cells_, q, 2, 2)
    phr, outr = ref.group_solve(cells_, q, 2, 2)
    for c in range(4):
        close(np.asarray(phi[c], float), phr[c], 1e-9, f"flux in cell {c}")
    close(np.asarray(out, float), outr, 1e-9, "outgoing neutrons")
    removal = sum(float(c["V"] @ ((c["sigma"] - c["self"]) * np.asarray(p)))
                  for c, p in zip(cells_, phi))
    source = sum(float(c["V"] @ qq) for c, qq in zip(cells_, q))
    close(removal, source, 1e-9, "a reflected cluster: everything born is "
          "absorbed or scattered out of the group, nothing leaks")


def check_equal_pins(ns):
    from .day20 import solve
    from ..reference import day20 as r20
    k20 = solve(vars(r20), "ours")[0]
    k, pw, _ = cluster(ns, "ours", False)
    close(k, k20, 1e-6, "nine equal pins with reflective faces are Day 20's "
          "white cell")
    close(pw, np.ones((3, 3)), 1e-5, "and every pin has the same power")


def run(ns):
    from . import missing
    gone = missing(ns, FUNCS + GIVEN)
    if gone:
        return [{"name": "Functions defined", "ok": False,
                 "detail": "missing: " + ", ".join(gone)}]
    return run_all([
        ("Cell response", check_response),
        ("Currents between cells", check_incoming),
        ("One group in a cluster", check_group),
        ("Nine equal pins", check_equal_pins),
    ], ns)


# ---------------------------------------------------------------- k-meter

def kmeter(ns):
    k, _, it = cluster(ns, "ours", False)
    ke, _, _ = cluster(ns, "endf", False)
    kh, pw, _ = cluster(ns, "ours", True)
    from .day21 import FUEL, cell, _bounds as bb
    from ..reference import day21 as r21
    f = r21.rate_factors(*cell("ours")[:3], bb(), FUEL)
    fe = r21.rate_factors(*cell("endf")[:3], bb(), FUEL)
    return {"k": k, "factors": f, "convention": "rates",
            "note": f"nine equal pins coupled by your interface currents "
                    f"({it} outer iterations). With a water hole in the "
                    f"centre: k = {kh:.4f}, pins next to it at "
                    f"{pw[0, 1]:.3f}, corners at {pw[0, 0]:.3f}",
            "endf": {"k": ke, "factors": fe,
                     "note": "same method on ENDF/B-VIII.0 group data"}}


# ---------------------------------------------------------------- figures

def figures(ns):
    from .. import figs
    k, _, _ = cluster(ns, "ours", False)
    kh, pw, _ = cluster(ns, "ours", True)
    ke, _, _ = cluster(ns, "endf", False)
    khe, pwe, _ = cluster(ns, "endf", True)
    x = [1, 2, 3]
    return [
        figs.figure(
            "Pin powers around a water hole (mean of the 8 pins = 1)",
            "column", "relative pin power",
            [figs.dots(x, pw[0], "row 1 (corner, edge, corner)"),
             figs.dots(x, np.where(pw[1] > 0, pw[1], np.nan),
                       "row 2 (edge, hole, edge)"),
             figs.dots(x, pwe[0], "row 1, ENDF")],
            about="A 3 × 3 cluster with water in the centre, repeated by "
                  "reflection. The water hole moderates its four face "
                  "neighbours: they see more thermal neutrons and run "
                  f"{(pw[0, 1] - 1) * 100:+.1f} % above the mean, the "
                  f"corners {(pw[0, 0] - 1) * 100:+.1f} %. With DP0 the "
                  "corners only learn about the hole through their "
                  "neighbours. The lattice is undermoderated, so the extra "
                  f"water also raises k, from {k:.4f} to {kh:.4f}.",
            recipe="""
                import numpy as np
                from advent.library import cluster_eigenvalue
                from advent.reference.day19 import collision_probabilities
                from advent.checks.day22 import layout
                lay, chi = layout("ours", hole=True)
                k, phi, it = cluster_eigenvalue(lay, chi, collision_probabilities,
                                                group_solve, 3, 3, data["groups"])
                pw = np.array([c["tracks"]["volumes"] @ (np.array(
                    [r["nu_fission"] for r in c["regions"]]) * p).sum(axis=1)
                    for c, p in zip(lay, phi)])
                pw = pw / pw[pw > 0].mean()
                plot([1, 2, 3], {"row 1": pw[:3]})
            """),
        figs.figure(
            "k∞: pin cell and water-hole cluster", "", "k∞",
            [figs.bars(["pin cell", "water hole", "pin cell, ENDF",
                        "water hole, ENDF"], [k, kh, ke, khe], "k∞")],
            about="The pin cell is the cluster with nine equal pins: your "
                  "interface currents give Day 20's k. Replacing the centre "
                  f"pin by water raises k by {(1 / k - 1 / kh) * 1e5:.0f} pcm "
                  f"with our data and {(1 / ke - 1 / khe) * 1e5:.0f} pcm with "
                  "ENDF/B-VIII.0. The cell data near the hole are still "
                  "those of the infinite lattice: a real code would "
                  "re-shield them with the pins' own Dancoff factors.",
            recipe="""
                from advent.library import cluster_eigenvalue
                from advent.reference.day19 import collision_probabilities
                from advent.checks.day22 import layout
                ks = []
                for hole in (False, True):
                    lay, chi = layout("ours", hole)
                    ks.append(cluster_eigenvalue(lay, chi, collision_probabilities,
                                                 group_solve, 3, 3, data["groups"])[0])
                plot(["pin cell", "water hole"], {"k∞": ks})
            """),
    ]
