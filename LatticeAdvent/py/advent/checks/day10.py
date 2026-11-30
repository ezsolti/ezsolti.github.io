"""Day 10 checks: Nelkin's scattering law for hydrogen bound in water."""

import math

import numpy as np

from ..data import K_BOLTZMANN, load_evaluation
from ..helpers import group_transfer, law_kernel
from ..reference import day10 as ref
from . import close, require, run_all

FUNCS = ["oscillator", "nelkin_lines", "nelkin_law"]
T = 580.0


def _law():
    return load_evaluation()["thermal_laws"]["H_in_H2O"]


def _trapz(y, x):
    return float(np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(x)))


def _near(a, b, tol, what):
    """max |a - b| <= tol max |b|: for curves that span many decades and
    reach zero, where a pointwise relative error means nothing."""
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    require(a.shape == b.shape, f"{what}: shape {a.shape}, expected {b.shape}")
    err = float(np.max(np.abs(a - b)) / np.max(np.abs(b)))
    require(err <= tol, f"{what}: largest deviation {err:.1e} of the peak "
            f"value (allowed {tol:.0e})")


def _hist(c, a, lo=-200.0, hi=60.0, width=0.01):
    """Line spectrum binned on a fine grid (order-free comparison)."""
    edges = np.arange(lo, hi + width, width)
    return np.histogram(np.asarray(c, float), edges,
                        weights=np.asarray(a, float))[0]


def check_translation(ns):
    """The Gaussian: values, normalisation, recoil and width."""
    b = np.linspace(-40.0, 20.0, 60001)
    for a, w in ((0.5, 1 / 18), (3.0, 1.0), (20.0, 1 / 18)):
        s = np.asarray(ns["translation"](a, b, w), dtype=float)
        _near(s, ref.translation(a, b, w), 1e-10,
              f"S_t(alpha = {a}, w = {w:.4g})")
        close(_trapz(s, b), 1.0, 1e-6, f"int S_t dbeta (alpha = {a})")
        close(_trapz(b * s, b), -w * a, 1e-6, f"mean beta = -w alpha "
              f"(alpha = {a}, w = {w:.4g}): the recoil")


def check_oscillator(ns):
    """Lines of one oscillator: reference values and the two sum rules."""
    for a, bi, w in ((2.0, 1.2, 8 / 18), (50.0, 1.2, 8 / 18),
                     (30.0, 9.6, 1 / 3), (0.05, 4.1, 1 / 6)):
        c, amp = (np.asarray(v, dtype=float) for v in
                  ns["oscillator"](a, bi, w))
        cr, ar = ref.oscillator(a, bi, w)
        close(float(amp.sum()), 1.0, 1e-9, f"sum of amplitudes (alpha = {a},"
              f" beta_i = {bi})")
        close(float((c * amp).sum()), -w * a, 1e-8, f"sum of shift x "
              f"amplitude = -w alpha (alpha = {a}, beta_i = {bi})")
        _near(_hist(c, amp), _hist(cr, ar), 1e-9, f"lines at alpha = {a}, "
              f"beta_i = {bi}")
        down = float(amp[c < 0].sum())
        up = float(amp[c > 0].sum())
        require(down > up, f"alpha = {a}, beta_i = {bi}: losing a quantum "
                "must be likelier than gaining one (exp(-m beta_i / 2))")


def check_lines(ns):
    """All modes combined: unit area, first moment -(1 - w_t) alpha."""
    law = _law()
    wt = law["translation"]
    for a in (0.3, 4.0, 40.0):
        c, amp = (np.asarray(v, dtype=float) for v in
                  ns["nelkin_lines"](a, T, law))
        close(float(amp.sum()), 1.0, 1e-8, f"sum of amplitudes, alpha = {a}")
        close(float((c * amp).sum()), -(1 - wt) * a, 1e-7, "first moment "
              f"-(1 - w_t) alpha, alpha = {a}")
        cr, ar = ref.nelkin_lines(a, T, law)
        _near(_hist(c, amp), _hist(cr, ar), 1e-8, f"combined lines, "
              f"alpha = {a}")


def check_law(ns):
    """S(alpha, beta): reference, sum rules, detailed balance."""
    law = _law()
    b = np.linspace(-60.0, 25.0, 3401)
    for a in (0.5, 6.0):
        s = np.asarray(ns["nelkin_law"](a, b, T, law), dtype=float)
        _near(s, ref.nelkin_law(a, b, T, law), 1e-8, f"S(alpha = {a}, beta)")
        close(_trapz(s, b), 1.0, 2e-4, f"int S dbeta, alpha = {a}")
        close(_trapz(b * s, b), -a, 2e-4, f"int beta S dbeta = -alpha "
              f"(alpha = {a}): every mode together recoils like a free proton")
    bb = np.array([0.5, 2.0, 5.0])
    s_up = np.asarray(ns["nelkin_law"](2.0, bb, T, law), dtype=float)
    s_dn = np.asarray(ns["nelkin_law"](2.0, -bb, T, law), dtype=float)
    close(s_dn, np.exp(bb) * s_up, 1e-8, "detailed balance S(a, -b) = "
          "e^b S(a, b)")


def bound_kernel(lines, temperature=T):
    """sigma(E -> E') of H in water at ``temperature`` from line spectra."""
    data = load_evaluation()
    law = data["thermal_laws"]["H_in_H2O"]
    h = data["nuclides"]["H1"]
    A = h["awr"]
    sb = h["thermal"]["scatter"] * ((A + 1) / A) ** 2
    return law_kernel(lambda a: lines(a, temperature, law), law["translation"],
                      temperature, A, sb)


def check_cross_section(ns):
    """sigma_s(E) of bound H from your lines: about 2.7 x free at 0.025 eV,
    the free-atom value at 4 eV."""
    k = bound_kernel(ns["nelkin_lines"])
    kr = bound_kernel(ref.nelkin_lines)
    ep = np.geomspace(1e-5, 4.5, 20001)
    for e in (0.0253, 0.3, 4.0):
        got = _trapz(k(e, ep), ep)
        close(got, _trapz(kr(e, ep), ep), 1e-6, f"sigma_s({e} eV), bound H")
    hi = _trapz(k(4.0, ep), ep)
    close(hi, 20.4, 0.03, "bound H at 4 eV -> free-atom 20.4 b")


def run(ns):
    from . import missing
    gone = missing(ns, FUNCS)
    if gone:
        return [{"name": "Functions defined", "ok": False,
                 "detail": "missing: " + ", ".join(gone)}]
    return run_all([
        ("One oscillator: lines and sum rules", check_oscillator),
        ("All modes combined", check_lines),
        ("S(α, β): sum rules and detailed balance", check_law),
        ("σs(E) of bound hydrogen", check_cross_section),
    ], ns)


# ------------------------------------------------------------------ cell

def nelkin_matrices(lines):
    """Thermal matrices for the smeared cell: H-1 bound in water (Nelkin,
    from ``lines``), O-16 a free gas (Day 8), both weighted like a library."""
    from . import day08 as c8
    from ..reference import day08 as r8
    L = c8._library()
    bounds = L["bounds"]
    th = int(np.argmin(np.abs(bounds - c8.E_THERMAL)))
    temp = L["cell"]["T_water"]
    mats = c8.cell_matrices(vars(r8))
    mats["H1"] = group_transfer(bound_kernel(lines, temp), bounds[th:],
                                c8.library_weight(temp))
    return mats


def kmeter(ns):
    """Four-factor k with thermal cross sections averaged over the smeared
    cell's spectrum with bound hydrogen."""
    from . import day06 as c6, day08 as c8
    from .day07 import adjust_p_for_xi
    from ..reference import day06, day07
    L = c8._library()
    data, bounds = L["data"], L["bounds"]
    med = c8.medium_flux(nelkin_matrices(ns["nelkin_lines"]))
    td = c8.thermal_data(med["flux"])
    chi = day06.chi_groups(bounds, data["watt"]["a"], data["watt"]["b"])
    k, f, _, _ = adjust_p_for_xi(c6.k_four_factor(td, chi), day07.xi)
    u5 = td["nuclides"]["U235"]["thermal"]["fission"]
    return {"k": k, "factors": f,
            "note": f"thermal sigma over the cell spectrum with your bound "
                    f"hydrogen (U-235 fission {u5:.0f} b; free gas gave "
                    f"312 b)"}


#: Start of the kernel recipes: YOUR nelkin_lines turned into
#: sigma(E -> E') of H in water at 580 K.
_KERNEL = """
                        import numpy as np
                        from advent.helpers import law_kernel
                        law = data["thermal_laws"]["H_in_H2O"]
                        h = data["nuclides"]["H1"]
                        A = h["awr"]
                        sigma_b = h["thermal"]["scatter"] * ((A + 1) / A) ** 2   # bound atom, 81.7 b
                        # YOUR lines at every alpha, laid over the translation, turned into sigma(E -> E')
                        k = law_kernel(lambda a: nelkin_lines(a, 580.0, law),
                                       law["translation"], 580.0, A, sigma_b)
"""


def figures(ns):
    """S(alpha, beta) of bound vs free H, the kernel at 0.1 eV, sigma_s(E),
    and the smeared cell's spectrum with free and bound hydrogen."""
    from .. import figs
    from . import day08 as c8
    from ..reference import day08 as r8
    law = _law()
    kt = K_BOLTZMANN * T
    b = np.linspace(-30.0, 8.0, 1521)
    laws = [figs.line(b, np.asarray(ns["nelkin_law"](a, b, T, law)),
                      f"bound H, α = {a:g}") for a in (0.5, 5.0)]
    laws += [figs.line(b, ref.translation(a, b, 1.0), f"free H, α = {a:g}",
                       dash=True) for a in (0.5, 5.0)]
    k = bound_kernel(ns["nelkin_lines"])
    e_in = 0.1
    ep = np.linspace(1e-4, 0.45, 1500)
    data = load_evaluation()
    kern = [figs.line(ep, k(e_in, ep), "bound H (Nelkin)"),
            figs.line(ep, r8.free_gas_kernel(e_in, ep, T, 1.0, 20.4),
                      "free gas H (Day 8)", dash=True)]
    e = np.geomspace(1e-4, 4.0, 160)
    epf = np.geomspace(1e-5, 4.5, 8001)
    sig = np.array([_trapz(k(x, epf), epf) for x in e])
    sig_fig = [figs.line(e, sig, "bound H (Nelkin)"),
               figs.line(e, r8.free_gas_xs(e, T, 1.0, 20.4),
                         "free gas H", dash=True)]
    L = c8._library()
    bounds = L["bounds"]
    du = np.log(bounds[:-1] / bounds[1:])
    med_free = c8.medium_flux(c8.cell_matrices(vars(r8)))
    med_bound = c8.medium_flux(nelkin_matrices(ns["nelkin_lines"]))
    free = med_free["flux"] / du
    bound = med_bound["flux"] / du
    th = int(np.argmin(np.abs(bounds - c8.E_THERMAL)))
    j = int(np.argmin(np.abs(bounds - 2.1)))
    return [
        figs.figure(f"The scattering law at {T:g} K: lines of the rotation "
                    "and vibrations on top of the molecule's recoil",
                    "β = (E′ − E)/kT", "S(α, β)", laws, logy=True,
                    ylim=[1e-6, 100.0],
                    about="Your `nelkin_law` at two momentum transfers, and "
                          "the given `translation` with $w = 1$, which is Day 8's "
                          "free proton. The bound law is a narrow molecular "
                          "Gaussian ($w_t = 1/18$) repeated at every "
                          "combination of rotation and vibration quanta. "
                          "Gains ($\\beta > 0$) are smaller than losses by "
                          "$e^{-\\beta}$.",
                    recipe="""
                        import numpy as np
                        law = data["thermal_laws"]["H_in_H2O"]
                        beta = np.linspace(-30.0, 8.0, 1521)
                        curves = {}
                        for a in (0.5, 5.0):
                            curves[f"bound H, α = {a:g}"] = nelkin_law(a, beta, 580.0, law)
                            curves[f"free H, α = {a:g}"] = translation(a, beta, 1.0)
                        plot(beta, curves, logy=True, ylim=[1e-6, 100.0])
                    """),
        figs.figure(f"Where a {e_in} eV neutron goes: bound vs free "
                    "hydrogen", "E′ (eV)", "σ(E→E′) (b/eV)", kern,
                    about="The kernel from your `nelkin_lines` (through "
                          "`law_kernel`) for a 0.1 eV neutron, against Day "
                          "8's free gas. The sharp peak at 0.1 eV is "
                          "scattering off the whole molecule; the bumps at "
                          "0.04 and 0.16 eV are a rotation quantum given "
                          "or taken.",
                    recipe=_KERNEL + """
                        from advent.reference.day08 import free_gas_kernel
                        Ep = np.linspace(1e-4, 0.45, 1500)
                        plot(Ep, {"bound H (Nelkin)": k(0.1, Ep),
                                  "free gas H (Day 8)": free_gas_kernel(0.1, Ep, 580.0, 1.0, 20.4)})
                    """),
        figs.figure("Scattering cross section of hydrogen in water",
                    "E (eV)", "σs (b)", sig_fig, logx=True, logy=True,
                    about="The same kernel integrated over $E'$ at every "
                          "$E$. Bound hydrogen scatters 54 b at 0.0253 eV "
                          "(the free gas 38 b) and joins the free-atom "
                          "20.4 b above 1 eV, where the neutron is fast "
                          "enough to treat the proton as free.",
                    recipe=_KERNEL + """
                        from advent.reference.day08 import free_gas_xs
                        E = np.geomspace(1e-4, 4.0, 160)
                        Ep = np.geomspace(1e-5, 4.5, 8001)
                        def integral(f):                         # trapezoid over E'
                            return np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(Ep))
                        sig = np.array([integral(k(e, Ep)) for e in E])
                        plot(E, {"bound H (Nelkin)": sig,
                                 "free gas H": free_gas_xs(E, 580.0, 1.0, 20.4)},
                             logx=True, logy=True)
                    """),
        figs.figure("The smeared cell: free-gas vs bound hydrogen "
                    "(same flux at 1.3–2.1 eV)", "E (eV)", "φ / Δu",
                    [figs.steps(bounds, free / free[j], "free gas (Day 8)"),
                     figs.steps(bounds, bound / bound[j],
                                "bound H (your Nelkin law)")],
                    logx=True, xlim=[1e-3, 10.0],
                    about="Day 8's smeared cell, solved with Day 8's free "
                          "gas and again with your bound hydrogen below "
                          "4 eV (oxygen stays a free gas). Both are scaled "
                          "to agree at 1.3–2.1 eV. Bound hydrogen "
                          "thermalises less well around 0.3–0.6 eV, so the "
                          "spectrum there is 5–10 % harder.",
                    recipe="""
                        import numpy as np
                        from advent.reference import day08
                        from advent.checks.day08 import cell_matrices, medium_flux
                        from advent.checks.day10 import nelkin_matrices
                        free = medium_flux(cell_matrices({"thermal_matrix": day08.thermal_matrix}))
                        bound = medium_flux(nelkin_matrices(nelkin_lines))   # YOUR lines for H-1
                        b = free["bounds"]
                        du = np.log(b[:-1] / b[1:])
                        j = np.argmin(abs(b - 2.1))                 # the 1.3–2.1 eV group
                        f, g = free["flux"] / du, bound["flux"] / du
                        plot(b, {"free gas (Day 8)": f / f[j], "bound H (your Nelkin law)": g / g[j]},
                             logx=True, xlim=[1e-3, 10.0])
                    """),
        figs.figure(f"Σ(g→h) of the smeared cell, free-gas hydrogen (Day 8); "
                    f"thermal cut at {c8.E_THERMAL:g} eV dashed",
                    "to group h", "from group g",
                    [figs.heatmap(med_free["scatter"], "Σs", decades=7,
                                  mark=th, unit="1/cm")],
                    about="The mixture's transfer matrix with Day 8's free "
                          "gas for H-1 and O-16 below the cut. Below the "
                          "dashed line the block fills on both sides of "
                          "the diagonal: upscattering.",
                    recipe="""
                        from advent.reference import day08
                        from advent.checks.day08 import cell_matrices, medium_flux
                        free = medium_flux(cell_matrices({"thermal_matrix": day08.thermal_matrix}))
                        plot(None, {"Σs (1/cm), free gas": free["scatter"]})
                    """),
        figs.figure(f"Σ(g→h) of the smeared cell, bound hydrogen (your "
                    f"Nelkin law); thermal cut at {c8.E_THERMAL:g} eV dashed",
                    "to group h", "from group g",
                    [figs.heatmap(med_bound["scatter"], "Σs", decades=7,
                                  mark=th, unit="1/cm")],
                    about="The same matrix with your bound hydrogen below "
                          "the cut (oxygen stays a free gas). Both scatter "
                          "up, but only to nearby groups: no neutron goes "
                          "from the thermal block back above the cut.",
                    recipe="""
                        from advent.checks.day08 import medium_flux
                        from advent.checks.day10 import nelkin_matrices
                        bound = medium_flux(nelkin_matrices(nelkin_lines))   # YOUR lines for H-1
                        plot(None, {"Σs (1/cm), bound H": bound["scatter"]})
                    """),
    ]
