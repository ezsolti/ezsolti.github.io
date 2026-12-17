"""Day 14 checks: the escape probability of the fuel rod."""

import math

import numpy as np

from ..data import default_cell, load_evaluation
from ..helpers import cylinder_escape
from ..pointwise import pointwise
from ..reference import day01, day12 as r12, day14 as ref
from . import close, require, run_all

FUNCS = ["rod_flux"]
GIVEN = ["mean_chord", "wigner_escape", "resonance_integral"]
T_FUEL = 900.0
_CACHE = {}


def _data():
    return load_evaluation()


def _u8():
    return _data()["nuclides"]["U238"]


def fuel():
    """(N of the fuel, sigma_b of U-238 in it, radius, sigma_p of U-238):
    everything the rod flux needs besides lambda and the escape."""
    if "fuel" not in _CACHE:
        data, cell = _data(), default_cell()
        N = day01.number_densities(cell, data)["fuel"]
        sb = r12.background_sigma0(N, "U238", {}, data)
        _CACHE["fuel"] = (N, sb, cell["r_fuel"], r12.sigma_p(_u8()))
    return _CACHE["fuel"]


def _resonance(e_lo=6.0, e_hi=7.5, n=801):
    e = np.linspace(e_lo, e_hi, n)
    return e, pointwise(_u8(), e, T_FUEL)


# ---------------------------------------------------------------- checks

def check_chord(ns):
    """4V/S for a cylinder, a sphere and a slab."""
    r = 0.4096
    close(float(ns["mean_chord"](math.pi * r * r, 2 * math.pi * r)), 2 * r,
          1e-12, "cylinder per unit height, V = pi r^2, S = 2 pi r")
    close(float(ns["mean_chord"](4 / 3 * math.pi, 4 * math.pi)), 4 / 3,
          1e-12, "sphere of radius 1")
    close(float(ns["mean_chord"](0.3 * 5.0, 2 * 5.0)), 0.6, 1e-12,
          "slab of thickness 0.3 and face area 5 (both faces count)")


def check_wigner(ns):
    """Limits, values, arrays."""
    lbar = 0.8192
    s = np.array([0.0, 0.1, 1.0, 2.44, 30.0])
    p = np.asarray(ns["wigner_escape"](s, lbar), dtype=float)
    close(p, ref.wigner_escape(s, lbar), 1e-12,
          "P on an array of Sigma_t (lbar = 0.82 cm)")
    close(float(ns["wigner_escape"](0.0, lbar)), 1.0, 1e-12,
          "a transparent rod: every neutron escapes")
    big = 1e4
    close(float(ns["wigner_escape"](big, lbar)) * big * lbar, 1.0, 1e-3,
          "a black rod: P Sigma lbar -> 1 (only neutrons born near the "
          "surface escape)")


def check_rod_flux(ns):
    """Wigner gives Day 12's IR flux with the escape term in sigma0;
    no escape gives the homogeneous fuel; certain escape gives 1/E."""
    N, sb, r, sp = fuel()
    nu = N["U238"]
    lbar = 2 * r
    e, xs = _resonance()
    s0 = sb + 1.0 / (nu * lbar)
    for lam in (0.0, 0.3, 1.0):
        phi = np.asarray(ns["rod_flux"](e, xs, nu, sb, lam, sp,
                                        lambda S: ref.wigner_escape(S, lbar)),
                         dtype=float)
        close(phi, r12.ir_flux(e, xs, s0, lam, sp), 1e-10,
              f"Wigner escape, lambda = {lam}: Day 12's IR flux with "
              f"sigma0 = sigma_b + 1/(N lbar) = {s0:.1f} b")
    phi = np.asarray(ns["rod_flux"](e, xs, nu, sb, 0.2, sp,
                                    lambda S: 0.0 * S), dtype=float)
    close(phi, r12.ir_flux(e, xs, sb, 0.2, sp), 1e-10,
          "P = 0 (a huge rod): the homogeneous fuel, sigma0 = sigma_b")
    phi = np.asarray(ns["rod_flux"](e, xs, nu, sb, 0.2, sp,
                                    lambda S: 1.0 + 0.0 * S), dtype=float)
    close(phi, 1.0 / e, 1e-10, "P = 1 (a thin rod): the moderator's 1/E")
    lam = np.linspace(0.0, 1.0, len(e))
    phi = np.asarray(ns["rod_flux"](e, xs, nu, sb, lam, sp,
                                    lambda S: cylinder_escape(S, r)),
                     dtype=float)
    close(phi, ref.rod_flux(e, xs, nu, sb, lam, sp,
                            lambda S: cylinder_escape(S, r)), 1e-10,
          "exact cylinder escape, lambda varying along the grid")


def check_ri(ns):
    """The integral of 1/E, and a shielded resonance against the
    reference."""
    e = np.unique(np.concatenate([np.geomspace(3.0, 1000.0, 20001),
                                  [10.0, 100.0]]))
    one = np.ones_like(e)
    got = float(ns["resonance_integral"](e, one, 1.0 / e, 10.0, 100.0))
    close(got, math.log(10.0), 1e-6,
          "sigma = 1, phi = 1/E from 10 to 100 eV: ln 10 (only the points "
          "inside the limits count)")
    N, sb, r, sp = fuel()
    e, xs = _resonance(5.0, 9.5, 4001)
    phi = ref.rod_flux(e, xs, N["U238"], sb, 0.25, sp,
                       lambda S: cylinder_escape(S, r))
    close(float(ns["resonance_integral"](e, xs["capture"], phi, 5.0, 9.5)),
          ref.resonance_integral(e, xs["capture"], phi, 5.0, 9.5), 1e-10,
          "the 6.67 eV resonance in the rod")


def run(ns):
    from . import missing
    gone = missing(ns, FUNCS + GIVEN)
    if gone:
        return [{"name": "Functions defined", "ok": False,
                 "detail": "missing: " + ", ".join(gone)}]
    return run_all([
        ("Mean chord 4V/S", check_chord),
        ("Wigner's escape probability", check_wigner),
        ("Flux in the rod", check_rod_flux),
        ("Resonance integral", check_ri),
    ], ns)


# ---------------------------------------------------------------- k-meter

def window_ri(ns):
    """U-238 captures in the rod between 1000 and 3 eV, group by group,
    with WIMS's lambda (Day 12's k-meter), for Wigner's and the exact
    escape.

    Returns:
        (wigner, exact, bounds): per-group integrals of sigma_c phi dE (b)
        and the window's boundaries.
    """
    from . import day12 as c12
    if "window" in _CACHE:
        return _CACHE["window"]
    N, sb, r, sp = fuel()
    nu = N["U238"]
    s0 = c12.cell_sigma0(vars(r12))
    lams = np.full(len(c12.window()) - 1, c12.WIMS_LAMBDA)
    e, _, xs = c12.exact(s0)
    w = c12.window()
    lbar = float(ns["mean_chord"](math.pi * r * r, 2 * math.pi * r))
    out = {"wigner": [], "exact": []}
    for g, lam in enumerate(lams):
        m = (e >= w[g + 1]) & (e <= w[g])
        part = {k: v[m] for k, v in xs.items()}
        for key, esc in (("wigner", lambda S: ns["wigner_escape"](S, lbar)),
                         ("exact", lambda S: cylinder_escape(S, r))):
            phi = ns["rod_flux"](e[m], part, nu, sb, lam, sp, esc)
            out[key].append(float(ns["resonance_integral"](
                e[m], part["capture"], phi, w[g + 1], w[g])))
    res = (np.array(out["wigner"]), np.array(out["exact"]), w)
    _CACHE["window"] = res
    return res


def window_captures(flux, key=None):
    """U-238 captures per group between 1000 and 3 eV (b) in the rod for
    any flux model, with WIMS's lambda, on the exact solver's grid at the
    pin's sigma0 (Days 15-16 reuse it).

    Args:
        flux: function (energy, xs, lam) -> phi(E) on that part of the grid.
        key: cache key (None: no caching).
    """
    from . import day12 as c12
    if key is not None and key in _CACHE:
        return _CACHE[key]
    s0 = c12.cell_sigma0(vars(r12))
    e, _, xs = c12.exact(s0)
    w = c12.window()
    out = []
    for g in range(len(w) - 1):
        m = (e >= w[g + 1]) & (e <= w[g])
        part = {k: v[m] for k, v in xs.items()}
        phi = flux(e[m], part, c12.WIMS_LAMBDA)
        out.append(ref.resonance_integral(e[m], part["capture"], phi,
                                          w[g + 1], w[g]))
    out = np.array(out)
    if key is not None:
        _CACHE[key] = out
    return out


def resolved(captures):
    """Sum of window captures over the groups below 200 eV. Above, Day 13's
    probability tables replace the smooth data the window solver sees, so
    the escape models of Days 14-16 change only the resolved groups; the
    statistical ones keep Day 13's sigma0 until Day 17 shields them with
    the rod's own terms."""
    from . import day12 as c12
    w = c12.window()
    return float(np.sum(np.asarray(captures)[w[:-1] <= 200.0 * 1.001]))


def base_ri():
    """Day 13's resonance integral (Day 12 with the statistical groups
    completed) and the resolved window's captures with Day 12's flux
    (WIMS lambda, Wigner's isolated rod): later days add their window's
    change to it."""
    from . import day13 as c13
    if "base" not in _CACHE:
        N, sb, r, sp = fuel()
        lbar = 2 * r
        ri13 = c13.completed_ri()[0]
        wig = window_captures(lambda e, xs, lam: ref.rod_flux(
            e, xs, N["U238"], sb, lam, sp,
            lambda S: ref.wigner_escape(S, lbar)))
        _CACHE["base"] = (ri13, resolved(wig))
    return _CACHE["base"]


def kmeter(ns):
    """Day 13's k with the exact escape in the 3-200 eV window."""
    from . import day12 as c12
    ri13, _ = base_ri()
    wig, exa, _ = window_ri(ns)
    ri = ri13 + resolved(exa) - resolved(wig)
    k, f = c12.k_with_ri(ri)
    return {"k": k, "factors": f,
            "note": f"p with the exact escape from the rod for U-238's "
                    f"resolved resonances: the captures between 3 and "
                    f"200 eV grow from {resolved(wig):.2f} b (Wigner) to "
                    f"{resolved(exa):.2f} b, I_eff = {ri:.1f} b (isolated "
                    f"rod, no Dancoff yet)"}


# ---------------------------------------------------------------- figures

_SETUP = """
    import math
    import numpy as np
    from advent.helpers import cylinder_escape, slowing_down_exact
    from advent.reference.day01 import number_densities
    from advent.reference.day12 import background_sigma0
    N = number_densities(cell, data)["fuel"]
    nu = N["U238"]                                 # U-238 atoms per b cm
    sb = background_sigma0(N, "U238", {}, data)    # the fuel's own sigma_b
    r = cell["r_fuel"]
    lbar = mean_chord(math.pi * r**2, 2 * math.pi * r)
    u8 = data["nuclides"]["U238"]
    sp = 4 * np.pi * u8["ap"] ** 2
    wigner = lambda S: wigner_escape(S, lbar)
    exact = lambda S: cylinder_escape(S, r)
"""


def figures(ns):
    """P_esc exact vs Wigner; the rod flux in the 6.67 eV resonance; the
    window's captures per group."""
    from .. import figs
    N, sb, r, sp = fuel()
    nu = N["U238"]
    lbar = float(ns["mean_chord"](math.pi * r * r, 2 * math.pi * r))
    x = np.geomspace(0.01, 100.0, 161)               # Sigma lbar
    p_ex = cylinder_escape(x / lbar, r)
    p_w = np.asarray(ns["wigner_escape"](x / lbar, lbar), dtype=float)

    e, xs = _resonance(6.2, 7.2, 1001)
    lam = 0.2                                        # WIMS, Day 12's k-meter
    flux = []
    for label, esc, dash in (
            ("exact escape", lambda S: cylinder_escape(S, r), False),
            ("Wigner", lambda S: ns["wigner_escape"](S, lbar), True)):
        flux.append(figs.line(e, e * np.asarray(
            ns["rod_flux"](e, xs, nu, sb, lam, sp, esc)), label, dash=dash))
    flux.append(figs.line(e, e * r12.ir_flux(e, xs, sb, lam, sp),
                          "no escape (UO₂ alone)", dash=True))

    wig, exa, w = window_ri(ns)
    du = np.log(w[:-1] / w[1:])
    return [
        figs.figure(
            "Escape probability from the fuel rod: exact and Wigner",
            "Σt·ℓ̄", "P_esc",
            [figs.line(x, p_ex, "exact (cylinder, Ki₃)"),
             figs.line(x, p_w, "Wigner 1/(1 + Σℓ̄)", dash=True),
             figs.line(x, 1 / x, "black limit 1/(Σℓ̄)", dash=True)],
            logx=True, logy=True, ylim=[0.01, 1.2],
            about="The provided `cylinder_escape` against your "
                  "`wigner_escape`, as a function of the rod's optical "
                  "size $\\Sigma_t\\bar\\ell$. Both start at 1 and end on "
                  "$1/(\\Sigma_t\\bar\\ell)$. In between Wigner is too low, "
                  "by up to 18 % near $\\Sigma_t\\bar\\ell = 2$: the real rod "
                  "lets more neutrons out. Our rod spans 0.36 (between "
                  "resonances) to 85 (the 6.67 eV peak).",
            recipe=_SETUP + """
                x = np.geomspace(0.01, 100.0, 161)          # Sigma_t lbar
                plot(x, {"exact (cylinder, Ki3)": exact(x / lbar),
                         "Wigner": wigner(x / lbar),
                         "black limit": 1 / x},
                     logx=True, logy=True)
            """.replace("\n                ", "\n    ")),
        figs.figure(
            "Wigner's error: P_Wigner / P_exact − 1",
            "Σt·ℓ̄", "relative error",
            [figs.line(x, p_w / p_ex - 1.0, "Wigner")], logx=True,
            about="The same comparison as a ratio. The error vanishes in "
                  "both limits and is largest for a rod about two mean "
                  "free paths across, which is exactly where U-238's "
                  "resonance wings put our pin. Day 15's two-term formula "
                  "removes most of it.",
            recipe=_SETUP + """
                x = np.geomspace(0.01, 100.0, 161)
                plot(x, {"Wigner": wigner(x / lbar) / exact(x / lbar) - 1},
                     logx=True)
            """.replace("\n                ", "\n    ")),
        figs.figure(
            "Flux in the 6.67 eV resonance of the rod (λ = 0.2, 900 K)",
            "E (eV)", "E·φ(E)", flux, ylim=[0, 1.0],
            about="Your `rod_flux` with the exact and with Wigner's escape, "
                  "and without any escape (the UO₂ of Day 12). The "
                  "moderator feeds the rod through its surface, so the "
                  "dip is much shallower than in UO₂ alone. The exact "
                  "escape lets more of that feed reach the resonance, so "
                  "the flux in the wings is higher than with Wigner.",
            recipe=_SETUP + """
                from advent.reference.day12 import ir_flux
                from advent.pointwise import pointwise
                E = np.linspace(6.2, 7.2, 1001)
                xs = pointwise(u8, E, 900.0)
                lam = 0.2                                   # WIMS, as Day 12's k-meter
                plot(E, {"exact escape": E * rod_flux(E, xs, nu, sb, lam, sp, exact),
                         "Wigner": E * rod_flux(E, xs, nu, sb, lam, sp, wigner),
                         "no escape (UO2 alone)": E * ir_flux(E, xs, sb, lam, sp)})
            """.replace("\n                ", "\n    ")),
        figs.figure(
            "U-238 capture in the rod per unit lethargy, group by group",
            "E (eV)", "∫σcφ dE / Δu (b)",
            [figs.steps(w, exa / du, "exact escape"),
             figs.steps(w, wig / du, "Wigner", dash=True)],
            logx=True, logy=True,
            about="Your `resonance_integral` in each group from 1000 to "
                  "3 eV, with WIMS's λ = 0.2 (Day 12), divided by the group's "
                  "lethargy width. The exact escape raises the groups "
                  "with resonances by 6 to 13 %; together the window "
                  "captures 6 % more, which lowers p.",
            recipe=_SETUP + """
                bounds = data["groups"][12:25]
                E, _, xs = slowing_down_exact(u8, 900.0, 62.46, bounds=bounds)
                lam = 0.2                                   # WIMS, as Day 12's k-meter
                ri = {"exact escape": [], "Wigner": []}
                for g in range(len(bounds) - 1):
                    hi, lo = bounds[g], bounds[g + 1]
                    for name, esc in (("exact escape", exact), ("Wigner", wigner)):
                        phi = rod_flux(E, xs, nu, sb, lam, sp, esc)
                        ri[name].append(resonance_integral(E, xs["capture"], phi, lo, hi)
                                        / math.log(hi / lo))
                plot(bounds, ri, logx=True, logy=True)
            """.replace("\n                ", "\n    ")),
    ]
