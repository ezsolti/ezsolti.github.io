"""Day 15 checks: Carlvik's two-term rational escape probability."""

import math

import numpy as np

from ..helpers import cylinder_escape
from ..pointwise import pointwise
from ..reference import day12 as r12, day14 as r14, day15 as ref
from . import close, require, run_all
from .day14 import T_FUEL, _u8, base_ri, fuel, resolved, window_captures

FUNCS = ["rational_escape", "bell_factor", "equivalent_flux"]
_CACHE = {}


def check_rational(ns):
    """Wigner and Carlvik, limits, arrays."""
    lbar = 0.8192
    s = np.array([0.0, 0.05, 0.6, 2.44, 12.0, 300.0])
    for name, (a, b) in (("Wigner", ref.WIGNER), ("Carlvik", ref.CARLVIK)):
        p = np.asarray(ns["rational_escape"](s, lbar, a, b), dtype=float)
        close(p, ref.rational_escape(s, lbar, a, b), 1e-12,
              f"{name}: P on an array of Sigma_t")
        close(float(ns["rational_escape"](0.0, lbar, a, b)), 1.0, 1e-12,
              f"{name}: a transparent rod")
        big = 1e5
        close(float(ns["rational_escape"](big, lbar, a, b)) * big * lbar,
              1.0, 1e-3, f"{name}: the black limit 1/(Sigma lbar)")
    a, b = (1.5, 4.0, 9.0), (0.5, 0.7, -0.2)
    close(np.asarray(ns["rational_escape"](s, lbar, a, b), dtype=float),
          ref.rational_escape(s, lbar, a, b), 1e-12,
          "three terms with made-up coefficients")
    x = np.geomspace(0.01, 100.0, 300)
    err = np.max(np.abs(np.asarray(ns["rational_escape"](
        x / lbar, lbar, *ref.CARLVIK), dtype=float)
        / cylinder_escape(x / lbar, lbar / 2) - 1.0))
    require(err < 0.04, f"Carlvik vs the exact cylinder: largest error "
            f"{err:.1%}, expected below 4 %")


def check_bell(ns):
    """a = x P / (1 - P): Wigner's own P gives 1, the cylinder more."""
    x = np.array([0.1, 1.0, 2.0, 10.0])
    pw = 1.0 / (1.0 + x)
    close(np.asarray(ns["bell_factor"](x, pw), dtype=float), np.ones(4),
          1e-12, "Wigner's P needs no Bell factor")
    pe = cylinder_escape(x, 0.5)
    close(np.asarray(ns["bell_factor"](x, pe), dtype=float),
          ref.bell_factor(x, pe), 1e-12, "Bell factor of the cylinder")


def check_equivalent(ns):
    """The sum of homogeneous IR fluxes equals Day 14's rod flux with the
    same rational P, for Wigner, Carlvik and any lambda."""
    N, sb, r, sp = fuel()
    nu, lbar = N["U238"], 2 * r
    e = np.linspace(6.0, 7.5, 801)
    xs = pointwise(_u8(), e, T_FUEL)
    for name, (a, b) in (("Wigner", ref.WIGNER), ("Carlvik", ref.CARLVIK)):
        for lam in (0.0, 0.2, 1.0):
            phi = np.asarray(ns["equivalent_flux"](e, xs, nu, sb, lam, sp,
                                                   lbar, a, b), dtype=float)
            want = r14.rod_flux(e, xs, nu, sb, lam, sp,
                                lambda S: ref.rational_escape(S, lbar, a, b))
            close(phi, want, 1e-10, f"{name}, lambda = {lam}: Day 14's rod "
                  f"flux with the same escape probability")


def run(ns):
    from . import missing
    gone = missing(ns, FUNCS)
    if gone:
        return [{"name": "Functions defined", "ok": False,
                 "detail": "missing: " + ", ".join(gone)}]
    return run_all([
        ("Rational escape probabilities", check_rational),
        ("Bell factor", check_bell),
        ("Equivalence: a sum of homogeneous fluxes", check_equivalent),
    ], ns)


# ---------------------------------------------------------------- k-meter

def window(ns):
    """Window captures per group with Carlvik (the reader's
    equivalent_flux) and with the exact escape (Day 14)."""
    if "w" not in _CACHE:
        N, sb, r, sp = fuel()
        nu, lbar = N["U238"], 2 * r
        carl = window_captures(lambda e, xs, lam: np.asarray(
            ns["equivalent_flux"](e, xs, nu, sb, lam, sp, lbar,
                                  *ref.CARLVIK), dtype=float))
        exa = window_captures(lambda e, xs, lam: r14.rod_flux(
            e, xs, nu, sb, lam, sp, lambda S: cylinder_escape(S, r)),
            key="exact")
        _CACHE["w"] = (carl, exa)
    return _CACHE["w"]


def kmeter(ns):
    """Day 13's k with Carlvik's escape in the resolved window."""
    from .day12 import k_with_ri
    ri13, wig = base_ri()
    carl, exa = window(ns)
    ri = ri13 + resolved(carl) - wig
    k, f = k_with_ri(ri)
    return {"k": k, "factors": f,
            "note": f"p with Carlvik's two-term escape between 3 and 200 eV: "
                    f"captures there {resolved(carl):.2f} b (exact escape "
                    f"{resolved(exa):.2f} b, Wigner {wig:.2f} b), I_eff = "
                    f"{ri:.1f} b (isolated rod)"}


# ---------------------------------------------------------------- figures

_SETUP = """
    import numpy as np
    from advent.helpers import cylinder_escape
    lbar = 1.0                                     # x = Sigma_t lbar
    x = np.geomspace(0.01, 100.0, 161)
    exact = cylinder_escape(x / lbar, lbar / 2)    # r = lbar / 2
    wigner = rational_escape(x / lbar, lbar, [1.0], [1.0])
    carlvik = rational_escape(x / lbar, lbar, [2.0, 3.0], [2.0, -1.0])
"""


def figures(ns):
    """Errors of Wigner and Carlvik; the Bell factor; the window."""
    from .. import figs
    lbar = 1.0
    x = np.geomspace(0.01, 100.0, 161)
    pe = cylinder_escape(x / lbar, lbar / 2)
    pw = np.asarray(ns["rational_escape"](x / lbar, lbar, *ref.WIGNER), float)
    pc = np.asarray(ns["rational_escape"](x / lbar, lbar, *ref.CARLVIK),
                    float)
    bell = np.asarray(ns["bell_factor"](x, pe), float)
    carl, exa = window(ns)
    from .day12 import window as w12
    w = w12()
    du = np.log(w[:-1] / w[1:])
    return [
        figs.figure(
            "Rational escape probabilities against the exact cylinder",
            "Σt·l̄", "P / P_exact − 1",
            [figs.line(x, pw / pe - 1, "Wigner, one term"),
             figs.line(x, pc / pe - 1, "Carlvik, two terms")],
            logx=True,
            about="Your `rational_escape` with Wigner's and Carlvik's "
                  "coefficients, divided by the provided exact escape "
                  "probability of a cylinder. Wigner is up to 18 % low; "
                  "Carlvik's two terms stay within 2.2 % up to "
                  "$\\Sigma_t\\bar l = 2$ and within 3.4 % everywhere.",
            recipe=_SETUP + """
                plot(x, {"Wigner, one term": wigner / exact - 1,
                         "Carlvik, two terms": carlvik / exact - 1}, logx=True)
            """.replace("\n                ", "\n    ")),
        figs.figure(
            "The Bell factor the cylinder would need",
            "Σt·l̄", "a",
            [figs.line(x, bell, "cylinder"),
             figs.line(x, np.full_like(x, 1.16), "Bell's 1.16", dash=True)],
            logx=True,
            about="Your `bell_factor` with the exact cylinder: the $a$ that "
                  "makes $a/(\\Sigma_t\\bar l + a)$ exact. It is 1.5 for a "
                  "thin rod, 1.37 at $\\Sigma_t\\bar l = 2$ and falls to 1 "
                  "for a black one. No single number fits all of it, so "
                  "one term cannot be right everywhere; two terms can "
                  "bend.",
            recipe=_SETUP + """
                plot(x, {"cylinder": bell_factor(x, exact),
                         "Bell's 1.16": np.full_like(x, 1.16)}, logx=True)
            """.replace("\n                ", "\n    ")),
        figs.figure(
            "U-238 capture in the rod per unit lethargy: Carlvik vs exact",
            "E (eV)", "relative difference",
            [figs.steps(w, carl / exa - 1, "Carlvik / exact − 1")],
            logx=True,
            about="The captures per group between 1000 and 3 eV with your "
                  "`equivalent_flux` (Carlvik's two terms) against Day 14's "
                  "flux with the exact escape, both with λ = 0.2. The "
                  "difference stays within about 1 %: two "
                  "homogeneous lookups now do what the exact escape "
                  "probability did.",
            recipe="""
                import math
                import numpy as np
                from advent.helpers import cylinder_escape, slowing_down_exact
                from advent.reference.day01 import number_densities
                from advent.reference.day12 import background_sigma0
                from advent.reference.day14 import rod_flux, resonance_integral
                N = number_densities(cell, data)["fuel"]
                nu, r = N["U238"], cell["r_fuel"]
                sb = background_sigma0(N, "U238", {}, data)
                u8 = data["nuclides"]["U238"]
                sp = 4 * np.pi * u8["ap"] ** 2
                bounds = data["groups"][12:25]
                E, _, xs = slowing_down_exact(u8, 900.0, 62.46, bounds=bounds)
                diff = []
                for g in range(len(bounds) - 1):
                    hi, lo = bounds[g], bounds[g + 1]
                    m = (E >= lo) & (E <= hi)
                    part = {k: v[m] for k, v in xs.items()}
                    c = equivalent_flux(E[m], part, nu, sb, 0.2, sp, 2 * r, [2.0, 3.0], [2.0, -1.0])
                    x = rod_flux(E[m], part, nu, sb, 0.2, sp, lambda S: cylinder_escape(S, r))
                    diff.append(resonance_integral(E[m], part["capture"], c, lo, hi)
                                / resonance_integral(E[m], part["capture"], x, lo, hi) - 1)
                plot(bounds, {"Carlvik / exact − 1": diff}, logx=True)
            """),
    ]
