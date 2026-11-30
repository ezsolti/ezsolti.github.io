"""Day 3 checks: Doppler broadening with psi and chi."""

import math

import numpy as np

from ..data import default_cell, load_evaluation
from ..helpers import resonance_grid
from ..reference import day02, day03 as ref
from . import close, require, run_all
from .day02 import k_from_capture

FUNCS = ["psi_chi", "slbw_doppler"]


def _nuc(name):
    return load_evaluation()["nuclides"][name]


def check_cold_limit(ns):
    """zeta -> infinity gives the Lorentzian shapes 1/(1+x^2), x/(1+x^2)."""
    x = np.linspace(-30, 30, 121)
    psi, chi = ns["psi_chi"](x, 1e5)
    close(psi, 1 / (1 + x ** 2), 1e-6, "psi at zeta = 1e5")
    close(chi[x != 0], (x / (1 + x ** 2))[x != 0], 1e-6, "chi at zeta = 1e5")


def check_area_and_symmetry(ns):
    """int psi dx = pi at every zeta; psi even, chi odd."""
    x = np.linspace(-4000, 4000, 400001)
    for zeta in (0.05, 0.5, 5.0):
        psi, chi = ns["psi_chi"](x, zeta)
        psi, chi = np.asarray(psi), np.asarray(chi)
        area = np.trapezoid(psi, x) if hasattr(np, "trapezoid") else \
            np.trapz(psi, x)
        # The Lorentzian tail beyond |x| = 4000 holds 2/4000 of the area.
        close(area, math.pi - 2 / 4000, 2e-4, f"area of psi at zeta = {zeta}")
        close(psi[::-1], psi, 1e-10, f"psi symmetric at zeta = {zeta}")
        close(-chi[::-1][:1000], chi[:1000], 1e-10, f"chi odd at zeta = {zeta}")


def check_against_reference(ns):
    """U-235 and U-238 at 300 K and 1200 K match the reference."""
    for name in ("U235", "U238"):
        nuc = _nuc(name)
        for t in (300.0, 1200.0):
            e = resonance_grid(nuc, 1e-3, 250.0, temperature=t,
                               per_decade=40, per_resonance=41)
            got = ns["slbw_doppler"](e, nuc, t)
            want = ref.slbw_doppler(e, nuc, t)
            for key in ("capture", "fission", "elastic"):
                close(got[key], want[key], 1e-7, f"{name} {key} at {t:g} K")


def check_physics(ns):
    """Area kept, peak lowered ~1/sqrt(T), cold limit = Day 2."""
    u8 = _nuc("U238")
    e0 = u8["resonances"][0][0]
    e = np.linspace(e0 - 2.0, e0 + 2.0, 40001)
    cold = day02.slbw(e, u8)["capture"]
    hot = np.asarray(ns["slbw_doppler"](e, u8, 900.0)["capture"])
    area = np.trapezoid if hasattr(np, "trapezoid") else np.trapz
    close(area(hot, e), area(cold, e), 2e-3, "area of the 6.67 eV capture "
          "resonance, 900 K vs 0 K")
    p300 = float(np.asarray(ns["slbw_doppler"](np.array([e0]), u8, 300.0)
                            ["capture"])[0])
    p1200 = float(np.asarray(ns["slbw_doppler"](np.array([e0]), u8, 1200.0)
                             ["capture"])[0])
    require(1.6 < p300 / p1200 < 2.0,
            f"peak ratio 300 K / 1200 K is {p300 / p1200:.3f}; for a "
            f"Doppler-dominated line it approaches sqrt(4) = 2")
    tiny = np.asarray(ns["slbw_doppler"](e[::400], u8, 1e-4)["capture"])
    close(tiny, cold[::400], 1e-3, "capture at 1e-4 K vs Day 2 (0 K)")


CHECKS = [
    ("Cold limit of psi and chi", check_cold_limit),
    ("psi keeps its area; psi even, chi odd", check_area_and_symmetry),
    ("Broadened U-235 and U-238 match the reference",
     check_against_reference),
    ("Area conserved, peak drops, T -> 0 gives Day 2", check_physics),
]


def run(ns):
    """Run the Day 3 checks on the reader's namespace."""
    return run_all(CHECKS, ns)


def kmeter(ns):
    """k-inf at the fuel temperature and the Doppler coefficient."""
    cell = default_cell()
    t_hot = cell["T_fuel"]
    hot = k_from_capture(ns["slbw_doppler"], t_hot)
    cold = k_from_capture(ns["slbw_doppler"], 300.0)
    alpha = (1 / cold["k"] - 1 / hot["k"]) / (t_hot - 300.0) * 1e5
    return {"k": hot["k"], "factors": {k: hot[k] for k in ("epsilon", "p",
                                                           "f", "eta")},
            "note": f"p from your resonances at {t_hot:g} K; Doppler "
                    f"coefficient {alpha:.2f} pcm/K (300-{t_hot:g} K)"}


def figures(ns):
    """The 6.67 eV resonance at increasing temperature; the psi shapes."""
    from .. import figs
    u8 = _nuc("U238")
    e0 = u8["resonances"][0][0]
    e = np.linspace(e0 - 0.6, e0 + 0.6, 2401)
    series = [figs.line(e, day02.slbw(e, u8)["capture"], "0 K")]
    for t in (300.0, 900.0, 2000.0):
        series.append(figs.line(e, ns["slbw_doppler"](e, u8, t)["capture"],
                                f"{t:g} K"))
    x = np.linspace(-12, 12, 1201)
    psis = [figs.line(x, ns["psi_chi"](x, zeta)[0], f"ζ = {zeta:g}")
            for zeta in (0.3, 1.0, 3.0, 100.0)]
    chis = [figs.line(x, ns["psi_chi"](x, zeta)[1], f"ζ = {zeta:g}")
            for zeta in (0.3, 1.0, 3.0, 100.0)]
    return [
        figs.figure(
            "U-238 capture at 6.67 eV: lower and wider, same area",
            "E (eV)", "σc (b)", series, logy=True,
            about="Day 2's `slbw` at 0 K against your `slbw_doppler` at "
                  "300, 900 and 2000 K. The peak drops, the wings rise; "
                  "the area under each curve is the same.",
            recipe="""
                import numpy as np
                from advent.reference.day02 import slbw
                u8 = data["nuclides"]["U238"]
                E = np.linspace(6.674 - 0.6, 6.674 + 0.6, 2401)
                curves = {"0 K": slbw(E, u8)["capture"]}
                for T in (300.0, 900.0, 2000.0):
                    curves[f"{T:g} K"] = slbw_doppler(E, u8, T)["capture"]
                plot(E, curves, logy=True)
            """),
        figs.figure(
            "ψ(x, ζ): ζ = Γ/Γ_D, small ζ = hot", "x = 2(E−E₀)/Γ", "ψ", psis,
            about="Your `psi_chi` for four values of ζ. At ζ = 100 (cold) "
                  "ψ is the Lorentzian $1/(1+x^2)$; small ζ (hot) spreads "
                  "it into a Gaussian of width $1/\\zeta$.",
            recipe="""
                import numpy as np
                x = np.linspace(-12, 12, 1201)
                plot(x, {f"zeta = {zeta:g}": psi_chi(x, zeta)[0] for zeta in (0.3, 1.0, 3.0, 100.0)})
            """),
        figs.figure(
            "χ(x, ζ): the interference shape", "x = 2(E−E₀)/Γ", "χ", chis,
            about="The second output of `psi_chi`: the antisymmetric "
                  "shape that makes elastic scattering dip below the "
                  "resonance and rise above it.",
            recipe="""
                import numpy as np
                x = np.linspace(-12, 12, 1201)
                plot(x, {f"zeta = {zeta:g}": psi_chi(x, zeta)[1] for zeta in (0.3, 1.0, 3.0, 100.0)})
            """),
    ]
