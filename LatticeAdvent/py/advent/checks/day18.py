"""Day 18 checks: the cell library, two data sets."""

import math

import numpy as np

from .. import library as L
from ..data import load_evaluation
from ..reference import day18 as ref
from . import close, require, run_all

FUNCS = ["evaporation_matrix", "transport_corrected", "k_homogeneous"]
#: Given in the starter (checked for presence; their checks still run).
GIVEN = ["mean_cosine", "thermal_mean_cosine", "region_library"]
_CACHE = {}


def _near(a, b, tol, what):
    """Max |a - b| within tol of max |b| (matrices with many zeros)."""
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    require(a.shape == b.shape, f"{what}: shape {a.shape}, expected {b.shape}")
    err = float(np.max(np.abs(a - b)) / max(np.max(np.abs(b)), 1e-300))
    require(err <= tol, f"{what}: largest difference {err:.1e} of the "
            f"largest entry, expected below {tol:.0e}")


def _fast_grid():
    b = np.array([2e7, 1e7, 5e6, 2.5e6, 1.4e6, 1e6, 5e5, 1e5, 1.0])
    e = np.unique(np.concatenate([b, np.geomspace(1.0, 2e7, 2001)]))
    return e, b


def _toy():
    """Two nuclides, three groups, made-up numbers."""
    micro = {
        "A": {"capture": np.array([0.1, 0.5, 2.0]),
              "fission": np.array([0.3, 1.0, 50.0]),
              "nu_fission": np.array([0.9, 2.5, 122.0]),
              "scatter": np.array([[4.0, 1.0, 0.0], [0.0, 6.0, 0.5],
                                   [0.0, 0.1, 8.0]]),
              "mu": np.array([0.3, 0.05, 0.003])},
        "B": {"capture": np.array([0.0, 0.01, 0.3]),
              "fission": np.zeros(3), "nu_fission": np.zeros(3),
              "scatter": np.array([[2.0, 3.0, 0.5], [0.0, 10.0, 9.0],
                                   [0.0, 2.0, 30.0]]),
              "mu": np.array([0.6, 0.6, 0.6])}}
    return micro, {"A": 0.02, "B": 0.05}


# ---------------------------------------------------------------- checks

def check_evaporation(ns):
    e, b = _fast_grid()
    s = np.where(e > 7e5, 2.5, 0.0)
    w = 1.0 / e
    for A in (238.05, 15.86):
        M = np.asarray(ns["evaporation_matrix"](e, s, w, b, A), dtype=float)
        _near(M, ref.evaporation_matrix(e, s, w, b, A), 1e-8,
              f"A = {A}: the matrix")
        require(np.all(np.abs(np.tril(M, -1)) < 1e-12),
                "no upscatter: a neutron cannot gain energy")
    from ..reference.day04 import group_average
    avg = group_average(e, s, b, w)
    M = np.asarray(ns["evaporation_matrix"](e, s, w, b, 238.05), dtype=float)
    close(M.sum(axis=1)[:4], avg[:4], 1e-6,
          "row sums: every inelastic collision sends the neutron somewhere")
    require(M[1, 1] < 0.4 * M[1].sum(),
            "from 5-10 MeV most inelastic neutrons leave the group (an "
            "elastic collision with U-238 would keep 99 %)")


def check_region(ns):
    micro, N = _toy()
    got = ns["region_library"](N, micro)
    want = ref.region_library(N, micro)
    for k in ("absorption", "nu_fission", "total", "dtr"):
        close(np.asarray(got[k], float), want[k], 1e-12, k)
    _near(got["scatter"], want["scatter"], 1e-12, "scatter")
    close(np.asarray(got["total"], float),
          want["absorption"] + want["scatter"].sum(axis=1), 1e-12,
          "total = absorption + all scattering out of the group")


def _lab_mean(A, mu_c, n=2000):
    """Lab mean cosine by Gauss-Legendre quadrature over the CM cosine w,
    for the CM density (1 + 3 mu_c w)/2:
    cos(lab) = (1 + A w)/sqrt(A^2 + 2 A w + 1)."""
    w, q = np.polynomial.legendre.leggauss(n)
    f = 0.5 * (1.0 + 3.0 * mu_c * w) * (1.0 + A * w) / np.sqrt(
        A * A + 2.0 * A * w + 1.0)
    return float(np.sum(q * f))


def check_mean_cosine(ns):
    mc = ns["mean_cosine"]
    for A in (1.0, 15.858, 236.0):
        close(float(mc(A, 0.0)), 2.0 / (3.0 * A), 1e-12,
              f"isotropic in the CM: 2/(3A) for A = {A:g}")
        for mu_c in (0.1, 0.3):
            close(float(mc(A, mu_c)), _lab_mean(A, mu_c), 1e-6,
                  f"A = {A:g}, mu_c = {mu_c}: the lab average of cos θ_L")
    close(float(mc(1.0, 0.25)), 2.0 / 3.0 + 0.1, 1e-12,
          "hydrogen: 2/3 + 0.4 mu_c")
    got = np.asarray(mc(236.0, np.array([0.0, 0.2, 0.4])), dtype=float)
    require(got.shape == (3,), "mean_cosine must work on an array of mu_c")


def check_thermal_mean_cosine(ns):
    from ..reference import day10 as r10
    from . import day08 as c8, day10 as c10
    b = np.array([4.0, 1.0, 0.3, 0.1, 0.03, 0.01, 1e-3])
    k = c10.bound_kernel(r10.nelkin_lines, 580.0)
    w = c8.library_weight(580.0)
    got = np.asarray(ns["thermal_mean_cosine"](k, k.p1, b, w), dtype=float)
    want = ref.thermal_mean_cosine(k, k.p1, b, w)
    close(got, want, 1e-6, "bound hydrogen's group mean cosines")
    require(got[0] > 0.6 and got[-1] < 0.3, "bound hydrogen: near 2/3 at "
            "a few eV, far below it at thermal energies")


def check_transport(ns):
    micro, N = _toy()
    lib = ref.region_library(N, micro)
    got = ns["transport_corrected"](lib)
    close(np.asarray(got["absorption"], float), lib["absorption"], 1e-12,
          "absorption unchanged")
    close(np.asarray(got["total"], float), lib["total"] - lib["dtr"], 1e-12,
          "total minus the transport correction")
    rem_got = np.asarray(got["total"]) - np.diag(np.asarray(got["scatter"]))
    rem = lib["total"] - np.diag(lib["scatter"])
    close(rem_got, rem, 1e-12, "removal from the group unchanged (the "
          "correction comes off the self-scatter too)")
    _near(np.asarray(got["scatter"]) - np.diag(np.diag(got["scatter"])),
          lib["scatter"] - np.diag(np.diag(lib["scatter"])), 1e-12,
          "transfers to other groups unchanged")


def check_k(ns):
    one = {"total": np.array([1.0]), "scatter": np.array([[0.7]]),
           "nu_fission": np.array([0.45])}
    k, _ = ns["k_homogeneous"]([one], [1.0], [1.0])
    close(float(k), 0.45 / 0.3, 1e-12, "one group: k = nu Sigma_f / Sigma_a")
    micro, N = _toy()
    lib = ref.region_library(N, micro)
    water = ref.region_library({"B": 0.07}, micro)
    chi = np.array([0.9, 0.1, 0.0])
    for regs, v in (([lib], [1.0]), ([lib, water], [0.4, 0.6])):
        k, phi = ns["k_homogeneous"](regs, v, chi)
        kr, pr = ref.k_homogeneous(regs, v, chi)
        close(float(k), kr, 1e-10, f"{len(regs)} region(s), three groups")
        close(np.asarray(phi, float), pr, 1e-10, "and the flux")
    kt, _ = ns["k_homogeneous"]([ref.transport_corrected(lib)], [1.0], chi)
    kr, _ = ref.k_homogeneous([lib], [1.0], chi)
    close(float(kt), kr, 1e-10, "the transport correction does not change "
          "k of an infinite homogeneous medium")


def run(ns):
    from . import missing
    gone = missing(ns, FUNCS + GIVEN)
    if gone:
        return [{"name": "Functions defined", "ok": False,
                 "detail": "missing: " + ", ".join(gone)}]
    return run_all([
        ("Inelastic scattering by evaporation", check_evaporation),
        ("Mean cosine from the centre of mass (eq. 42.14)",
         check_mean_cosine),
        ("Mean cosine of bound hydrogen", check_thermal_mean_cosine),
        ("Macroscopic data of a region", check_region),
        ("Transport correction", check_transport),
        ("Infinite-medium multigroup k", check_k),
    ], ns)


# ---------------------------------------------------------------- k-meter

def regions(ns, micro):
    """[fuel, water] macroscopic data with the reader's functions."""
    N, _ = L.cell_geometry()
    return [ns["transport_corrected"](ns["region_library"](N[r], micro[r]))
            for r in ("fuel", "water")]


def solve(ns, track):
    """(k, factors, phi) of the smeared cell for one data track."""
    _, V = L.cell_geometry()
    b = np.asarray(load_evaluation()["groups"], dtype=float)
    if track == "ours":
        micro = L.micro_ours(ns["evaporation_matrix"], ns["mean_cosine"],
                             ns["thermal_mean_cosine"])
        chi = L.chi_ours()
        _CACHE["micro"] = micro
    else:
        micro = L.micro_endf()
        chi = micro["chi"]
    regs = regions(ns, micro)
    vol = [V["fuel"], V["water"]]
    k, phi = ns["k_homogeneous"](regs, vol, chi)
    phi = np.asarray(phi, dtype=float)
    f = L.rate_factors(regs, vol, [phi, phi], b, [True, False])
    return float(k), f, phi


def kmeter(ns):
    """The smeared cell's multigroup k, our data and ENDF/B-VIII.0."""
    k, f, _ = solve(ns, "ours")
    ke, fe, _ = solve(ns, "endf")
    return {"k": k, "factors": f, "convention": "rates",
            "note": "multigroup infinite medium, fuel and water smeared, "
                    "your evaporation for inelastic scattering; factors "
                    "from reaction rates with the 0.625 eV cut",
            "endf": {"k": ke, "factors": fe,
                     "note": "same method on ENDF/B-VIII.0 group data"}}


# ---------------------------------------------------------------- figures

def _gaps(y):
    """Zeros become gaps (None) on a log axis."""
    y = np.asarray(y, dtype=float)
    return np.where(y > 0, y, np.nan)


def figures(ns):
    """Where an inelastic collision sends a neutron; the fast flux with and
    without it; k by data and method."""
    from .. import figs
    from ..pointwise import fine_grid, pointwise
    from ..reference import day07
    data = load_evaluation()
    b = np.asarray(data["groups"], dtype=float)
    du = np.log(b[:-1] / b[1:])
    u8 = data["nuclides"]["U238"]
    e = fine_grid(data, 900.0, e_min=1e4)
    bb = b[b >= 1e4]
    xs = pointwise(u8, e, 900.0)
    w = L.library_weight(e, 580.0)
    Min = np.asarray(ns["evaporation_matrix"](e, xs["inelastic"], w, bb,
                                              u8["awr"]), dtype=float)
    Mel = np.asarray(day07.elastic_matrix(e, xs["elastic"], w, bb,
                                          u8["awr"]), dtype=float)
    g = 2                                            # 5 - 2.5 MeV
    dub = du[:len(bb) - 1]
    k, f, phi = solve(ns, "ours")
    ke, fe, phie = solve(ns, "endf")
    # the old lumping: inelastic kinematics of an elastic collision
    if "lumped" not in _CACHE:
        _CACHE["lumped"] = solve(dict(ns, evaporation_matrix=lambda *a:
                                      day07.elastic_matrix(*a)), "ours")
    kl, fl, phil = _CACHE["lumped"]
    solve(ns, "ours")                                # the reader's micro
    mic = _CACHE["micro"]
    h1A, o16A = data["nuclides"]["H1"]["awr"], data["nuclides"]["O16"]["awr"]
    norm = lambda p: p / du / (p / du)[b[1:] >= 1e5].max()
    k17 = None
    try:
        from . import day17 as c17
        from ..reference import day17 as r17
        k17 = c17.kmeter(vars(r17))["k"]
    except Exception:
        pass
    names, vals = [], []
    if k17:
        names.append("Day 17: four factors")
        vals.append(k17)
    names += ["inelastic as elastic", "your data", "ENDF/B-VIII.0"]
    vals += [kl, k, ke]
    return [
        figs.figure(
            "Where a collision with U-238 sends a neutron of 2.5–5 MeV",
            "E (eV)", "σ(g→h) / Δu (b)",
            [figs.steps(bb, _gaps(Min[g] / dub), "inelastic (your evaporation)"),
             figs.steps(bb, _gaps(Mel[g] / dub), "elastic", dash=True)],
            logx=True, logy=True,
            about="One row of your `evaporation_matrix` for U-238 and the "
                  "elastic row of Day 7, per unit lethargy. An elastic "
                  "collision keeps the neutron in its group (U-238 takes "
                  "at most 1.7 %). An inelastic one boils it off the "
                  "excited nucleus with a spectrum of temperature "
                  "$\\theta = \\sqrt{E/a}$, about 0.4 MeV here: most land "
                  "below 1 MeV, under U-238's fission threshold.",
            recipe="""
                import numpy as np
                from advent.library import library_weight
                from advent.pointwise import fine_grid, pointwise
                from advent.reference.day07 import elastic_matrix
                u8 = data["nuclides"]["U238"]
                E = fine_grid(data, 900.0, e_min=1e4)
                xs = pointwise(u8, E, 900.0)
                w = library_weight(E, 580.0)
                bounds = [b for b in data["groups"] if b >= 1e4]
                du = np.log(np.array(bounds[:-1]) / np.array(bounds[1:]))
                Min = evaporation_matrix(E, xs["inelastic"], w, bounds, u8["awr"])
                Mel = elastic_matrix(E, xs["elastic"], w, bounds, u8["awr"])
                gap = lambda y: np.where(y > 0, y, np.nan)   # no zeros on a log axis
                plot(bounds, {"inelastic": gap(Min[2] / du), "elastic": gap(Mel[2] / du)},
                     logx=True, logy=True)
            """),
        figs.figure(
            "Mean cosine of scattering in the lab, by group",
            "E (eV)", "μ̄", [
                figs.steps(b, mic["water"]["H1"]["mu"], "H-1 in water"),
                figs.steps(b, mic["fuel"]["O16"]["mu"], "O-16"),
                figs.steps(b, mic["fuel"]["U238"]["mu"], "U-238"),
                figs.line([b[-1], b[0]], [2 / (3 * h1A)] * 2, "2/(3A), H",
                          dash=True),
                figs.line([b[-1], b[0]], [2 / (3 * o16A)] * 2,
                          "2/(3A), O", dash=True)],
            logx=True,
            about="Your `mean_cosine` on the evaluation's centre-of-mass "
                  "table, and your `thermal_mean_cosine` for hydrogen in "
                  "water below 4 eV. $2/(3A)$ (dashed) holds only in the "
                  "slowing-down range. Above about 100 keV the heavy "
                  "nuclei scatter forward in the centre of mass and "
                  "U-238's μ̄ climbs from 0.003 to 0.5. Below a few eV "
                  "bound hydrogen's μ̄ falls from 2/3 towards 0.1, because "
                  "the molecule, not the proton, takes the recoil.",
            recipe="""
                from advent.library import micro_ours
                m = micro_ours(evaporation_matrix, mean_cosine, thermal_mean_cosine)
                plot(data["groups"], {"H-1": m["water"]["H1"]["mu"],
                                      "O-16": m["fuel"]["O16"]["mu"],
                                      "U-238": m["fuel"]["U238"]["mu"]}, logx=True)
            """),
        figs.figure(
            "Fast flux of the smeared cell per unit lethargy",
            "E (eV)", "φ / Δu (max above 0.1 MeV = 1)",
            [figs.steps(b, norm(phi), "your data, evaporation"),
             figs.steps(b, norm(phil), "inelastic as elastic", dash=True),
             figs.steps(b, norm(phie), "ENDF/B-VIII.0", dash=True)],
            logx=True, xlim=[1e4, 2e7],
            about="Your `k_homogeneous` flux. With inelastic scattering "
                  "treated as elastic, neutrons linger above 1 MeV and "
                  "keep fissioning U-238; with evaporation they drop out "
                  f"of the fast range, and k falls from {kl:.4f} to "
                  f"{k:.4f}. ENDF's spectrum (dashed) is close to yours.",
            recipe="""
                import numpy as np
                from advent.library import micro_ours, micro_endf, chi_ours, cell_geometry
                N, V = cell_geometry()
                du = np.log(np.array(data["groups"][:-1]) / np.array(data["groups"][1:]))

                def flux(micro, chi):
                    regs = [transport_corrected(region_library(N[r], micro[r]))
                            for r in ("fuel", "water")]
                    k, phi = k_homogeneous(regs, [V["fuel"], V["water"]], chi)
                    return phi / du / max((phi / du)[:9])

                plot(data["groups"], {"your data": flux(micro_ours(evaporation_matrix, mean_cosine, thermal_mean_cosine), chi_ours()),
                                      "ENDF/B-VIII.0": flux(micro_endf(), micro_endf()["chi"])},
                     logx=True, xlim=[1e4, 2e7])
            """),
        figs.figure(
            "k∞ of the cell: method and data",
            "", "k∞", [figs.bars(names, vals, "k∞")],
            about="Day 17's four-factor k; today's multigroup k of the "
                  "smeared cell with your data, first with inelastic "
                  "scattering treated as elastic, then with evaporation; "
                  "and the same with ENDF/B-VIII.0 data. The method (multigroup, smeared) puts "
                  f"ENDF/B-VIII.0 at {ke:.4f}; our makeshift data adds "
                  f"{(1 / ke - 1 / k) * 1e5:.0f} pcm, mostly U-235 "
                  "(η, and fissions above 0.625 eV in ε).",
            recipe="""
                from advent.library import micro_ours, micro_endf, chi_ours, cell_geometry
                N, V = cell_geometry()

                def k(micro, chi):
                    regs = [transport_corrected(region_library(N[r], micro[r]))
                            for r in ("fuel", "water")]
                    return k_homogeneous(regs, [V["fuel"], V["water"]], chi)[0]

                plot(["your data", "ENDF/B-VIII.0"],
                     {"k∞": [k(micro_ours(evaporation_matrix, mean_cosine, thermal_mean_cosine), chi_ours()),
                             k(micro_endf(), micro_endf()["chi"])]})
            """),
    ]
