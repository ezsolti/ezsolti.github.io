"""Day 17 checks: equivalence with the Dancoff correction, all groups."""

import math

import numpy as np

from .. import references
from ..data import default_cell
from ..helpers import cylinder_escape
from ..pointwise import pointwise
from ..reference import day12 as r12, day15 as r15, day16 as r16
from ..reference import day17 as ref
from . import close, require, run_all
from .day14 import T_FUEL, _u8, fuel

FUNCS = ["dancoff_coefficients", "ir_table", "equivalence",
         "collocation_coefficients"]
#: Hebert-Marleau collocation points (x = Sigma lbar): either side of
#: x ~ 1, where U-238's resonance wings meet the rod's background.
X_COLLOCATION = (0.5, 4.0)
#: sigma0 grid of the k-meter's tables (b): dense where the rod's two
#: backgrounds (60 and 240 b) and the homogeneous fuel (8 b) fall.
SIGMA0_GRID = [1.0, 3.0, 10.0, 20.0, 30.0, 50.0, 70.0, 100.0, 150.0, 200.0,
               300.0, 500.0, 1e3, 3e3, 1e4, 1e5, 1e10]
LAMBDA = 0.2
_CACHE = {}


def _slice():
    """The 6.67 eV resonance and its neighbours on a small grid: three
    groups, enough to check the table and the equivalence quickly."""
    if "slice" not in _CACHE:
        e = np.linspace(3.0, 15.0, 6001)
        _CACHE["slice"] = (e, pointwise(_u8(), e, T_FUEL),
                           np.array([15.0, 9.5, 5.0, 3.0]))
    return _CACHE["slice"]


def _rational(x, alphas, betas):
    return sum(b * a / (x + a) for a, b in zip(alphas, betas))


# ---------------------------------------------------------------- checks

def check_coefficients(ns):
    """C = 0 is Carlvik; the rational form is Day 16's lattice escape."""
    a, b = ns["dancoff_coefficients"](0.0)
    close(np.sort(np.asarray(a, float)), [2.0, 3.0], 1e-10,
          "C = 0: Carlvik's alphas (2, 3)")
    close(np.asarray(b, float)[np.argsort(np.asarray(a, float))],
          [2.0, -1.0], 1e-10, "C = 0: Carlvik's betas (2, -1)")
    x = np.geomspace(0.01, 100.0, 61)
    for C in (0.1, 0.3, 0.6, 0.9):
        a, b = ns["dancoff_coefficients"](C)
        a, b = np.asarray(a, float), np.asarray(b, float)
        ra, rb = ref.dancoff_coefficients(C)
        o = np.argsort(a)
        close(a[o], ra, 1e-10, f"C = {C}: alphas")
        close(b[o], rb, 1e-10, f"C = {C}: betas")
        close(float(np.sum(b)), 1.0, 1e-10,
              f"C = {C}: sum of the betas is 1 (a transparent rod escapes)")
        p = r15.rational_escape(x, 1.0, *r15.CARLVIK)
        close(_rational(x, a, b), r16.lattice_escape(p, x, C), 1e-10,
              f"C = {C}: sum beta alpha/(x + alpha) is Day 16's lattice "
              f"escape with Carlvik's P")


def exact_lattice_escape(x, C):
    """Day 16's escape into the moderator with the exact P of the
    cylinder (no rational approximation): the generalized method's
    "real geometry" for our rod."""
    r = default_cell()["r_fuel"]
    x = np.asarray(x, dtype=float)
    return r16.lattice_escape(cylinder_escape(x / (2 * r), r), x, C)


def check_collocation(ns):
    """Collocation on Step 1's own rational gives Step 1's terms back; on
    the exact lattice escape it matches the reference."""
    from ..reference import day15 as r15m
    x = np.geomspace(0.01, 100.0, 61)
    for C in (0.0, 0.3, 0.6):
        def p(t):
            return r16.lattice_escape(r15m.rational_escape(
                np.asarray(t, float), 1.0, *r15m.CARLVIK), t, C)
        a, b = ns["collocation_coefficients"](X_COLLOCATION,
                                              [float(p(t)) for t in
                                               X_COLLOCATION], C)
        a, b = np.real(np.asarray(a)), np.real(np.asarray(b))
        o = np.argsort(a)
        ra, rb = ref.dancoff_coefficients(C)
        close(a[o], ra, 1e-8, f"C = {C}: collocation on Carlvik's lattice "
              "escape returns Step 1's alphas")
        close(b[o], rb, 1e-8, f"C = {C}: and its betas")
    C = 0.3
    pts = [float(exact_lattice_escape(t, C)) for t in X_COLLOCATION]
    a, b = ns["collocation_coefficients"](X_COLLOCATION, pts, C)
    ra, rb = ref.collocation_coefficients(X_COLLOCATION, pts, C)
    o, ro = np.argsort(np.real(a)), np.argsort(np.real(ra))
    close(np.real(np.asarray(a))[o], np.real(np.asarray(ra))[ro], 1e-8,
          "exact cylinder escape: alphas")
    close(np.real(np.asarray(b))[o], np.real(np.asarray(rb))[ro], 1e-8,
          "exact cylinder escape: betas")
    close(_rational(np.array(X_COLLOCATION), a, b), pts, 1e-10,
          "the two terms pass through the collocation points")


def check_table(ns):
    """Against the reference, for two lambdas; lambda = 1 is NR."""
    e, xs, b = _slice()
    sp = r12.sigma_p(_u8())
    grid = [5.0, 50.0, 500.0]
    for lam in (0.2, 1.0):
        t = ns["ir_table"](e, xs, b, grid, lam, sp)
        want = ref.ir_table(e, xs, b, grid, lam, sp)
        for r in ("capture", "fission", "total"):
            got = np.asarray(t[r], dtype=float)
            require(got.shape == want[r].shape, f"{r}: shape {got.shape}, "
                    f"expected (sigma0 values, groups) = {want[r].shape}")
            close(got, want[r], 1e-10, f"lambda = {lam}, {r}")
    t = ns["ir_table"](e, xs, b, grid, 0.2, sp)
    require(np.all(np.diff(np.asarray(t["capture"])[:, 1]) > 0),
            "5-9.5 eV capture grows with sigma0: the denser, the lower")


def check_equivalence(ns):
    """A grid point and one term gives the table row and the IR group
    flux; two equal backgrounds give one; against the reference."""
    e, xs, b = _slice()
    sp = r12.sigma_p(_u8())
    grid = [5.0, 20.0, 50.0, 200.0, 500.0]
    tab = ref.ir_table(e, xs, b, grid, LAMBDA, sp)
    x, phi = ns["equivalence"](tab, grid, [50.0], [1.0], LAMBDA, sp)
    for r in ("capture", "total"):
        close(np.asarray(x[r], float), tab[r][2], 1e-10,
              f"one term at sigma0 = 50 b: the table's row of {r}")
    sa = tab["capture"][2] + tab["fission"][2]
    want = (LAMBDA * sp + 50.0) / (sa + LAMBDA * (tab["total"][2] - sa) + 50.0)
    close(np.asarray(phi, float), want, 1e-10, "and the group's IR flux")
    x1, p1 = ns["equivalence"](tab, grid, [80.0], [1.0], LAMBDA, sp)
    x2, p2 = ns["equivalence"](tab, grid, [80.0, 80.0], [1.4, -0.4],
                               LAMBDA, sp)
    close(np.asarray(x2["capture"], float), np.asarray(x1["capture"], float),
          1e-10, "two terms with the same sigma0 are one term")
    a, bet = ref.dancoff_coefficients(0.3)
    s0 = [8.0 + al / (0.0224 * 0.8192) for al in a]
    xr, pr = ref.equivalence(tab, grid, s0, bet, LAMBDA, sp)
    x, phi = ns["equivalence"](tab, grid, s0, bet, LAMBDA, sp)
    for r in ("capture", "fission", "total"):
        close(np.asarray(x[r], float), xr[r], 1e-10,
              f"C = 0.3, our rod's two backgrounds: {r}")
    close(np.asarray(phi, float), pr, 1e-10, "and the flux")


def run(ns):
    from . import missing
    gone = missing(ns, FUNCS)
    if gone:
        return [{"name": "Functions defined", "ok": False,
                 "detail": "missing: " + ", ".join(gone)}]
    return run_all([
        ("Two terms with the Dancoff correction", check_coefficients),
        ("IR self-shielding table", check_table),
        ("Equivalence: two lookups per group", check_equivalence),
        ("Generalized Stamm'ler: two terms by collocation",
         check_collocation),
    ], ns)


# ---------------------------------------------------------------- k-meter

def cell_dancoff():
    """Sauer's C of our cell (reference functions, Day 16)."""
    from .day16 import water_sigma
    cell = default_cell()
    return r16.sauer_dancoff(cell["r_fuel"], cell["pitch"], water_sigma(),
                             cell["lattice"])


def _tables(ns, lam):
    """The reader's IR tables on Day 5's fine grid (900 K), all groups."""
    from .day05 import _setup
    key = ("table", lam)
    if key not in _CACHE:
        data, e, xs, b = _setup(T_FUEL)
        _CACHE[key] = ns["ir_table"](e, xs, b, SIGMA0_GRID, lam,
                                     r12.sigma_p(_u8()))
    return _CACHE[key]


def shielded(ns, C, alphas=None, betas=None, lam=LAMBDA, urr=True):
    """Group capture and flux of U-238 in the rod by equivalence.

    alphas, betas default to the reader's dancoff_coefficients(C). With
    ``urr`` the statistical groups (200 eV-100 keV) take Day 13's
    probability tables (reference), shielded with the same terms.
    Returns (xs_eff, phi, sigma0s, ri): ri sums capture x flux x du over
    the groups above 0.625 eV, the effective resonance integral (b)."""
    from .day05 import _setup
    N, sb, r, sp = fuel()
    if alphas is None:
        alphas, betas = ns["dancoff_coefficients"](C)
    s0s = [sb + a / (N["U238"] * 2 * r) for a in alphas]
    x, phi = ns["equivalence"](_tables(ns, lam), SIGMA0_GRID, s0s, betas,
                               lam, sp)
    x = {k: np.asarray(v, dtype=float) for k, v in x.items()}
    phi = np.asarray(phi, dtype=float)
    if urr:
        from .day13 import with_unresolved
        x["capture"], phi, _ = with_unresolved(x["capture"], phi, s0s,
                                               list(betas))
    b = _setup(T_FUEL)[3]
    du = np.log(b[:-1] / b[1:])
    keep = b[1:] >= 0.625
    ri = float(np.sum((x["capture"] * phi * du)[keep]))
    return x, phi, s0s, ri


def models(ns):
    """I_eff (b) and k of the rod by equivalence, step by step (cached)."""
    if "models" not in _CACHE:
        from .day12 import k_with_ri
        C = cell_dancoff()
        rows = []
        for name, c, ab, lam in (
                ("isolated, Wigner", 0.0, ((1.0,), (1.0,)), LAMBDA),
                ("isolated, Carlvik", 0.0, None, LAMBDA),
                ("lattice, NR (λ = 1)", C, None, 1.0),
                ("lattice, λ = 0.2", C, None, LAMBDA)):
            a, b = ab if ab else (None, None)
            ri = shielded(ns, c, a, b, lam)[3]
            rows.append((name, ri, k_with_ri(ri)[0]))
        kg, rig, _, _ = generalized(ns)
        rows.append(("lattice, generalized Stamm'ler", rig, kg))
        _CACHE["models"] = rows
    return _CACHE["models"]


def generalized(ns):
    """(k, I_eff, alphas, betas) with the two terms from collocation on
    the exact lattice escape (the reader's functions), cached."""
    if "gen" not in _CACHE:
        from .day12 import k_with_ri
        C = cell_dancoff()
        pts = [float(exact_lattice_escape(t, C)) for t in X_COLLOCATION]
        a, b = ns["collocation_coefficients"](X_COLLOCATION, pts, C)
        a = [float(np.real(v)) for v in a]
        b = [float(np.real(v)) for v in b]
        ri = shielded(ns, C, a, b)[3]
        _CACHE["gen"] = (k_with_ri(ri)[0], ri, a, b)
    return _CACHE["gen"]


def kmeter(ns):
    """Day 11's k with p from equivalence in every group: Sauer's C,
    Carlvik's two terms (Stamm'ler's method), WIMS lambda; Day 13's tables
    above 200 eV. The note adds the generalized Stamm'ler k."""
    from .day12 import k_with_ri
    C = cell_dancoff()
    (a, b) = ns["dancoff_coefficients"](C)
    _, _, s0s, ri = shielded(ns, C)
    k, f = k_with_ri(ri)
    kg, rig, _, _ = generalized(ns)
    return {"k": k, "factors": f,
            "note": f"p from your two-term equivalence (Stamm'ler) in every "
                    f"group: C = {C:.3f}, sigma0 = {s0s[0]:.0f} b (beta "
                    f"{b[0]:.3f}) and {s0s[1]:.0f} b (beta {b[1]:.3f}), "
                    f"lambda = {LAMBDA:g}: I_eff = {ri:.1f} b. Generalized "
                    f"Stamm'ler (collocation on the exact P): I_eff = "
                    f"{rig:.2f} b, k = {kg:.4f}"}


# ---------------------------------------------------------------- figures

_SETUP = """
    import numpy as np
    from advent.pointwise import fine_grid, pointwise
    from advent.reference.day01 import number_densities
    from advent.reference.day12 import background_sigma0
    from advent.reference.day16 import moderator_sigma, sauer_dancoff
    N = number_densities(cell, data)
    nu, r = N["fuel"]["U238"], cell["r_fuel"]
    sb = background_sigma0(N["fuel"], "U238", {}, data)
    C = sauer_dancoff(r, cell["pitch"], moderator_sigma(N["water"], data))
    u8 = data["nuclides"]["U238"]
    sp = 4 * np.pi * u8["ap"] ** 2
    E = fine_grid(data, 900.0)
    bounds = data["groups"]
    grid = [1, 3, 10, 20, 30, 50, 70, 100, 150, 200, 300, 500, 1e3, 3e3, 1e4, 1e5, 1e10]
    tab = ir_table(E, pointwise(u8, E, 900.0), bounds, grid, 0.2, sp)
"""


def figures(ns):
    """Two-term P with C against the exact; group capture in the rod; I_eff step by step."""
    from .. import figs
    from .day05 import _setup
    b = _setup(T_FUEL)[3]
    C = cell_dancoff()
    a, bet = ns["dancoff_coefficients"](C)
    x = np.geomspace(0.01, 100.0, 161)
    exact = r16.lattice_escape(cylinder_escape(x, 0.5), x, C)
    two = _rational(x, a, bet)
    _, rig, ag, bg = generalized(ns)
    gen = _rational(x, ag, bg)
    xs, _, s0s, ri = shielded(ns, C)
    steps = [figs.steps(b, xs["capture"], "yours: two terms, C, λ = 0.2")]
    rows = models(ns)
    return [
        figs.figure(
            "Two terms with the Dancoff correction against the exact "
            "lattice escape",
            "Σt·l̄", "P_FM / exact − 1",
            [figs.line(x, two / exact - 1, f"Stamm'ler, C = {C:.3f}"),
             figs.line(x, gen / exact - 1,
                       "generalized: collocation at 0.5 and 4", dash=True)],
            logx=True,
            about=f"Your `dancoff_coefficients` for our $C$ = {C:.3f}: "
                  f"$\\alpha$ = {a[0]:.3f} and {a[1]:.3f}, $\\beta$ = "
                  f"{bet[0]:.3f} and {bet[1]:.3f}. The sum "
                  f"$\\sum\\beta_n\\alpha_n/(x+\\alpha_n)$ is Day 16's "
                  f"escape into the lattice with Carlvik's $P$ of the "
                  f"rod, so against the exact lattice escape it errs "
                  f"like Carlvik, a little less: from "
                  f"{100 * (two / exact - 1).min():.1f} % to "
                  f"{100 * (two / exact - 1).max():+.1f} % (the isolated rod: "
                  f"-2.2 % to +3.4 %). Your `collocation_coefficients` "
                  f"fits the same form to the exact curve at $x$ = 0.5 and "
                  f"4 instead (dashed): $\\alpha$ = {ag[0]:.3f} and "
                  f"{ag[1]:.3f}, $\\beta$ = {bg[0]:.3f} and {bg[1]:.3f}, "
                  f"exact at those two points and within "
                  f"{100 * abs(gen / exact - 1).max():.1f} % everywhere.",
            recipe=_SETUP.split("    E = ")[0] + """
    from advent.helpers import cylinder_escape
    from advent.reference.day16 import lattice_escape
    a, b = dancoff_coefficients(C)
    x = np.geomspace(0.01, 100.0, 161)
    exact = lattice_escape(cylinder_escape(x, 0.5), x, C)
    two = sum(bn * an / (x + an) for an, bn in zip(a, b))
    pts = lattice_escape(cylinder_escape(np.array([0.5, 4.0]), 0.5), np.array([0.5, 4.0]), C)
    ag, bg = collocation_coefficients([0.5, 4.0], pts, C)
    gen = sum(bn * an / (x + an) for an, bn in zip(ag, bg))
    plot(x, {"Stamm'ler": two / exact - 1, "generalized": gen / exact - 1}, logx=True)
"""),
        figs.figure(
            "U-238 capture per group in the rod",
            "E (eV)", "σc,g (b)", steps, logx=True, logy=True,
            xlim=[1.0, 1e4],
            about=f"Your `equivalence` with the rod's two backgrounds "
                  f"({s0s[0]:.0f} b and {s0s[1]:.0f} b) in every group. "
                  f"In the 5–9.5 eV group, Day 5's table gave 15 b; now "
                  f"{xs['capture'][21]:.1f} b. Above 200 eV, Day "
                  f"13's probability tables are shielded with the same two "
                  f"terms.",
            recipe=_SETUP + """
    a, b = dancoff_coefficients(C)
    s0 = [sb + an / (nu * 2 * r) for an in a]
    xs, phi = equivalence(tab, grid, s0, b, 0.2, sp)
    from advent.checks.day13 import with_unresolved     # Day 13's tables
    cap, phi, _ = with_unresolved(xs["capture"], phi, s0, b)
    plot(bounds, {"yours": cap},
         logx=True, logy=True, xlim=[1.0, 1e4])
"""),
        figs.figure(
            "Effective resonance integral of U-238, step by step",
            "", "I_eff (b)",
            [figs.bars([r[0] for r in rows], [r[1] for r in rows], "I_eff")],
            about="All by equivalence on your tables: one term with "
                  "$\\alpha = 1$ (Wigner, the isolated rod of Days 12–13), "
                  "Carlvik's two terms (Day 15), the lattice's two terms "
                  "with the NR flux, and with $\\lambda = 0.2$ (today's "
                  f"k-meter), each with Day 13's tables above 200 eV shielded "
                  f"by the same terms. The Dancoff correction takes "
                  f"{rows[1][1] - rows[3][1]:.1f} b away; λ = 0.2 "
                  f"instead of NR adds {rows[3][1] - rows[2][1]:.1f} b "
                  f"back (Day 12). The last bar takes the two terms from "
                  f"collocation on the exact escape (Step 4): "
                  f"{rows[4][1] - rows[3][1]:+.2f} b.",
            recipe=_SETUP + """
    from advent.checks.day13 import with_unresolved     # Day 13's tables
    tab1 = ir_table(E, pointwise(u8, E, 900.0), bounds, grid, 1.0, sp)

    def ri(alphas, betas, lam, t):
        s0 = [sb + an / (nu * 2 * r) for an in alphas]
        xs, phi = equivalence(t, grid, s0, betas, lam, sp)
        return with_unresolved(xs["capture"], phi, s0, betas)[2]

    from advent.helpers import cylinder_escape
    from advent.reference.day16 import lattice_escape
    xc = np.array([0.5, 4.0])                            # collocation points
    gen = collocation_coefficients(xc, lattice_escape(cylinder_escape(xc, 0.5), xc, C), C)
    names = ["isolated, Wigner", "isolated, Carlvik", "lattice, NR (λ = 1)", "lattice, λ = 0.2",
             "lattice, generalized Stamm'ler"]
    plot(names, {"I_eff": [ri([1.0], [1.0], 0.2, tab),
                           ri(*dancoff_coefficients(0.0), 0.2, tab),
                           ri(*dancoff_coefficients(C), 1.0, tab1),
                           ri(*dancoff_coefficients(C), 0.2, tab),
                           ri(*gen, 0.2, tab)]})
"""),
    ]
