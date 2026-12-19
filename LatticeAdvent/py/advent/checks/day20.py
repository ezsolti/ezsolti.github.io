"""Day 20 checks: the white boundary and the power iteration."""

import numpy as np

from .. import library as L
from ..data import load_evaluation
from ..helpers import annular_tracks
from ..reference import day18 as r18, day19 as r19, day20 as ref
from . import close, require, run_all
from .day19 import N_FUEL, N_WATER, regions

FUNCS = ["white_boundary", "cell_operators", "power_iteration"]
GIVEN = ["surface_collisions"]
_CACHE = {}


def _tracks():
    if "t" not in _CACHE:
        _CACHE["t"] = annular_tracks(L.wigner_seitz_radii(N_FUEL, N_WATER))
    return _CACHE["t"]


def _toy_regions():
    """Three groups, a fissile and a scattering region (made-up data)."""
    F = {"total": np.array([0.3, 0.6, 1.0]),
         "absorption": np.array([0.01, 0.05, 0.4]),
         "nu_fission": np.array([0.02, 0.04, 0.6]),
         "scatter": np.array([[0.2, 0.09, 0.0], [0.0, 0.5, 0.05],
                              [0.0, 0.02, 0.58]])}
    W = {"total": np.array([0.6, 1.2, 2.5]),
         "absorption": np.array([0.0, 0.002, 0.02]),
         "nu_fission": np.zeros(3),
         "scatter": np.array([[0.3, 0.3, 0.0], [0.0, 0.9, 0.298],
                              [0.0, 0.08, 2.4]])}
    return F, W


# ---------------------------------------------------------------- checks

def check_white(ns):
    t = _tracks()
    V = t["volumes"]
    R = t["radii"][-1]
    for sig in (np.array([0.5, 0.5, 0.5, 1.2, 1.2, 1.2]),
                np.array([30.0, 8.0, 0.4, 0.05, 2.0, 2.0])):
        P, E = r19.collision_probabilities(t, sig)
        W = np.asarray(ns["white_boundary"](P, E, V, sig, R), float)
        close(W + 1.0, ref.white_boundary(P, E, V, sig, R) + 1.0, 1e-10,
              f"P^w, Sigma = {sig.tolist()}")
        close(W.sum(axis=1), np.ones(6), 1e-8,
              "white boundary: every neutron collides somewhere in the cell")
        M = (V * sig)[:, None] * W
        require(np.max(np.abs(M - M.T)) <= 1e-8 * np.max(M),
                "reciprocity survives the closure: V_i Sigma_i P^w_ij "
                "symmetric")


def check_operators(ns):
    t = _tracks()
    F, W = _toy_regions()
    regs = [F] * 3 + [W] * 3
    chi = np.array([0.9, 0.1, 0.0])
    M, Fm = (np.asarray(a, float) for a in ns["cell_operators"](
        regs, t, chi, r19.collision_probabilities))
    Mr, Fr = ref.cell_operators(regs, t, chi, r19.collision_probabilities)
    require(M.shape == Mr.shape, f"M has shape {M.shape}, expected "
            f"{Mr.shape}: (regions x groups) squared, index i * G + g")
    close(M + 1.0, Mr + 1.0, 1e-10, "scattering operator M")
    close(Fm + 1.0, Fr + 1.0, 1e-10, "fission operator F")
    # one homogeneous medium: the cell is an infinite medium
    regs = [F] * 6
    M, Fm = ns["cell_operators"](regs, t, chi, r19.collision_probabilities)
    w = (t["volumes"][:, None] * F["nu_fission"][None, :]).reshape(-1)
    k, x, _ = ns["power_iteration"](M, Fm, w)
    kh, _ = r18.k_homogeneous([F], [1.0], chi)
    close(float(k), float(kh), 1e-8, "a homogeneous cell is Day 18's "
          "infinite medium")
    x = np.asarray(x, float).reshape(6, 3)
    close(x / x[0], np.ones((6, 3)), 1e-6, "and its flux is flat")


def check_iteration(ns):
    t = _tracks()
    F, W = _toy_regions()
    regs = [F] * 3 + [W] * 3
    chi = np.array([0.9, 0.1, 0.0])
    M, Fm = ref.cell_operators(regs, t, chi, r19.collision_probabilities)
    w = np.array([t["volumes"][i] * np.asarray(r["nu_fission"])
                  for i, r in enumerate(regs)]).reshape(-1)
    k, x, hist = ns["power_iteration"](M, Fm, w)
    kr, xr, _ = ref.power_iteration(M, Fm, w)
    close(float(k), kr, 1e-8, "k of the toy cell")
    x = np.asarray(x, float)
    close(x / (w @ x), xr / (w @ xr), 1e-6, "its flux (normalised)")
    hist = np.asarray(hist, float)
    require(len(hist) > 2, "history: one k per iteration")
    phi = x.reshape(6, 3)
    absn = sum(t["volumes"][i] * np.asarray(r["absorption"]) @ phi[i]
               for i, r in enumerate(regs))
    close(float(w @ x / absn), float(k), 1e-6,
          "with a white boundary nothing leaks: k = production / absorption")


def run(ns):
    from . import missing
    gone = missing(ns, FUNCS + GIVEN)
    if gone:
        return [{"name": "Functions defined", "ok": False,
                 "detail": "missing: " + ", ".join(gone)}]
    return run_all([
        ("White boundary", check_white),
        ("Scattering and fission operators", check_operators),
        ("Power iteration", check_iteration),
    ], ns)


# ---------------------------------------------------------------- k-meter

def solve(ns, track):
    """(k, factors, phi[ring, group], history) of the cell with the
    reader's closure and iteration (reference P_ij)."""
    key = ("solve", track, id(ns.get("power_iteration")))
    if key not in _CACHE:
        if track == "ours":
            micro, chi = L.micro_ours(), L.chi_ours()
        else:
            micro = L.micro_endf()
            chi = micro["chi"]
        regs = regions(micro)
        t = _tracks()
        M, F = ns["cell_operators"](regs, t, chi, r19.collision_probabilities)
        w = np.array([t["volumes"][i] * np.asarray(r["nu_fission"])
                      for i, r in enumerate(regs)]).reshape(-1)
        k, x, hist = ns["power_iteration"](M, F, w)
        phi = np.asarray(x, float).reshape(len(regs), -1)
        b = np.asarray(load_evaluation()["groups"], dtype=float)
        f = L.rate_factors(regs, t["volumes"], phi, b,
                           [True] * N_FUEL + [False] * N_WATER)
        _CACHE[key] = (float(k), f, phi, list(hist))
    return _CACHE[key]


def kmeter(ns):
    k, f, _, hist = solve(ns, "ours")
    ke, fe, _, _ = solve(ns, "endf")
    return {"k": k, "factors": f, "convention": "rates",
            "note": f"your white boundary and power iteration "
                    f"({len(hist)} outer iterations) on Day 19's P_ij: the "
                    f"same k as yesterday, now built by you",
            "endf": {"k": ke, "factors": fe,
                     "note": "same method on ENDF/B-VIII.0 group data"}}


# ---------------------------------------------------------------- figures

def figures(ns):
    from .. import figs
    k, _, _, hist = solve(ns, "ours")
    h = np.asarray(hist, dtype=float)
    err = np.abs(h - k)
    n = np.arange(1, len(h) + 1)
    keep = err > 0
    ratio = err[1:][keep[1:] & keep[:-1]] / err[:-1][keep[1:] & keep[:-1]]
    dr = float(np.median(ratio[:8])) if len(ratio) else float("nan")
    t = _tracks()
    V, R = t["volumes"], t["radii"][-1]
    regs = regions(L.micro_ours())
    b = np.asarray(load_evaluation()["groups"], dtype=float)
    g = int(np.argmin(np.abs(b[:-1] - 0.1)))
    sig = np.array([r["total"][g] for r in regs])
    P, E = r19.collision_probabilities(t, sig)
    W = np.asarray(ns["white_boundary"](P, E, V, sig, R), float)
    ring = np.arange(1, 7)
    return [
        figs.figure(
            "Power iteration: |k_n − k| per outer iteration",
            "iteration n", "|k_n − k|",
            [figs.line(n[keep], err[keep], "your power_iteration")],
            logy=True,
            about="Each outer iteration multiplies the error by the "
                  "dominance ratio, the second eigenvalue over the first. "
                  f"Here it is about {dr:.0e}. The scattering is solved "
                  "exactly inside each iteration, so only the fission "
                  "source's shape over three fuel rings is left to settle, "
                  "and it hardly differs from flat: three iterations reach "
                  "1e-10. A whole core has dominance ratios of 0.99 and "
                  "more, and needs thousands of iterations or acceleration.",
            recipe="""
                import numpy as np
                from advent.library import micro_ours, chi_ours, wigner_seitz_radii
                from advent.helpers import annular_tracks
                from advent.reference.day19 import collision_probabilities
                from advent.checks.day19 import regions
                regs = regions(micro_ours())
                t = annular_tracks(wigner_seitz_radii(3, 3))
                M, F = cell_operators(regs, t, chi_ours(), collision_probabilities)
                w = np.array([t["volumes"][i] * np.asarray(r["nu_fission"])
                              for i, r in enumerate(regs)]).reshape(-1)
                k, x, hist = power_iteration(M, F, w)
                err = np.abs(np.array(hist) - k)
                n = np.arange(1, len(hist) + 1)
                plot(n[err > 0], {"your power_iteration": err[err > 0]}, logy=True)
            """),
        figs.figure(
            "Where a thermal neutron born in the inner fuel ring collides",
            "ring (1–3 fuel, 4–6 water)", "probability",
            [figs.dots(ring, P[0], "first flight, P_1j"),
             figs.dots(ring, W[0], "white boundary, P^w_1j")],
            about="The 0.1 eV group. On first flight "
                  f"{E[0]:.0%} of the neutrons born in the centre leave "
                  "the cylinder. The white boundary sends them back in, "
                  "mostly into the outer water rings where they arrive, and "
                  "the row now sums to 1.",
            recipe="""
                import numpy as np
                from advent.library import micro_ours, wigner_seitz_radii
                from advent.helpers import annular_tracks
                from advent.reference.day19 import collision_probabilities
                from advent.checks.day19 import regions
                regs = regions(micro_ours())
                t = annular_tracks(wigner_seitz_radii(3, 3))
                b = np.array(data["groups"])
                g = int(np.argmin(np.abs(b[:-1] - 0.1)))
                sig = np.array([r["total"][g] for r in regs])
                P, E = collision_probabilities(t, sig)
                W = white_boundary(P, E, t["volumes"], sig, t["radii"][-1])
                plot(np.arange(1, 7), {"first flight": P[0], "white boundary": W[0]})
            """),
    ]
