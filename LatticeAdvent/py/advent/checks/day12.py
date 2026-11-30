"""Day 12 checks: intermediate resonances against the exact slowing down."""

import numpy as np

from ..data import default_cell, load_evaluation
from ..helpers import slowing_down_exact
from ..reference import day01, day04, day05, day12 as ref
from . import close, require, run_all

FUNCS = ["ir_flux", "background_sigma0"]
T_FUEL = 900.0
#: U-238 in UO2 without the rod's escape: the homogeneous background.
SIGMA0_UO2 = 8.0
#: Index of the first group of the window solved exactly (1000 eV) and of
#: the 9.5-5 eV group with the 6.67 eV resonance.
G_TOP, G_667 = 12, 21
_CACHE = {}


def _data():
    return load_evaluation()


def _u8():
    return _data()["nuclides"]["U238"]


def window():
    """Group boundaries of the window solved exactly: 1000 eV to 3 eV,
    every resolved U-238 resonance."""
    b = np.asarray(_data()["groups"], dtype=float)
    return b[G_TOP:G_TOP + 13]


def exact(sigma0, A=None, e_min=3.0, e_max=1000.0):
    """slowing_down_exact for U-238 at 900 K, cached (energy, phi, xs)."""
    key = (round(sigma0, 6), A, e_min, e_max)
    if key not in _CACHE:
        _CACHE[key] = slowing_down_exact(_u8(), T_FUEL, sigma0,
                                         bounds=window(), e_min=e_min,
                                         e_max=e_max, A=A)
    return _CACHE[key]


def exact_groups(sigma0, reaction="capture"):
    """Group values of ``reaction`` over the window with the exact flux."""
    e, phi, xs = exact(sigma0)
    return day04.group_average(e, xs[reaction], window(), phi)


def cell_sigma0(ns):
    """sigma0 of U-238 in the pin: the reader's homogeneous background of
    the fuel plus the rod's escape term 1/(N_U238 lbar), lbar = 2 r (as
    Day 5's Wigner sigma0)."""
    data, cell = _data(), default_cell()
    N = day01.number_densities(cell, data)["fuel"]
    s_hom = float(ns["background_sigma0"](N, "U238", {}, data))
    return s_hom + 1.0 / (2.0 * cell["r_fuel"] * N["U238"])


# ---------------------------------------------------------------- checks

def check_ir_flux(ns):
    """The IR flux: its two limits and one value in between."""
    u8 = _u8()
    e = np.geomspace(5.0, 9.0, 400)
    from ..pointwise import pointwise
    xs = pointwise(u8, e, T_FUEL)
    sp = ref.sigma_p(u8)
    sa = xs["capture"] + xs["fission"]
    nr = np.asarray(ns["ir_flux"](e, xs, 30.0, 1.0, sp), dtype=float)
    close(nr, (sp + 30.0) / (e * (xs["total"] + 30.0)), 1e-12,
          "lambda = 1: the NR flux (sigma_p + sigma0)/(E (sigma_t + sigma0))")
    wr = np.asarray(ns["ir_flux"](e, xs, 30.0, 0.0, sp), dtype=float)
    close(wr, 30.0 / (e * (sa + 30.0)), 1e-12,
          "lambda = 0: the WR flux sigma0/(E (sigma_a + sigma0))")
    close(np.asarray(ns["ir_flux"](e, xs, 30.0, 0.4, sp), dtype=float),
          ref.ir_flux(e, xs, 30.0, 0.4, sp), 1e-12, "IR flux at lambda = 0.4")


def check_ir_group(ns):
    """lambda = 1 gives Day 5's Bondarenko value; per-group lambda works."""
    e, phi, xs = exact(SIGMA0_UO2)
    b = window()
    sp = ref.sigma_p(_u8())
    got = np.asarray(ns["ir_group"](e, xs, b, SIGMA0_UO2, 1.0, sp),
                     dtype=float)
    want = day05.bondarenko(e, xs, b, SIGMA0_UO2, 1.0 / e)["capture"]
    close(got, want, 1e-9, "IR capture at lambda = 1 vs Day 5's Bondarenko "
          "(same sigma0, weight 1/E)")
    lam = np.linspace(0.0, 1.0, len(b) - 1)
    close(np.asarray(ns["ir_group"](e, xs, b, SIGMA0_UO2, lam, sp),
                     dtype=float),
          ref.ir_group(e, xs, b, SIGMA0_UO2, lam, sp), 1e-9,
          "IR capture with one lambda per group")
    close(np.asarray(ns["ir_group"](e, xs, b, SIGMA0_UO2, 0.5, sp, "total"),
                     dtype=float),
          ref.ir_group(e, xs, b, SIGMA0_UO2, 0.5, sp, "total"), 1e-9,
          "IR total at lambda = 0.5")


def _fit_667(ns, A, sigma0=63.0):
    e, phi, xs = slowing_down_exact(_u8(), T_FUEL, sigma0, bounds=[9.5, 5.0],
                                    e_min=4.0, e_max=12.0, A=A)
    b = np.array([9.5, 5.0])
    target = day04.group_average(e, xs["capture"], b, phi)[0]
    return float(ns["fit_lambda"](e, xs, b, 0, sigma0, ref.sigma_p(_u8()),
                                  target))


def check_fit(ns):
    """Fitted lambda: about 1 if U-238 scattered like hydrogen, about 0 if
    it were very heavy; small for the real 6.67 eV resonance."""
    lam_h = _fit_667(ns, A=1.0)
    require(lam_h > 0.9, f"scatterer of mass 1: lambda = {lam_h:.3f}, "
            "expected about 1 (one collision leaves the resonance: NR)")
    lam_heavy = _fit_667(ns, A=3000.0)
    require(lam_heavy < 0.1, f"scatterer of mass 3000: lambda = "
            f"{lam_heavy:.3f}, expected about 0 (collisions do not move the "
            "neutron: WR)")
    e, phi, xs = exact(SIGMA0_UO2)
    b, sp = window(), ref.sigma_p(_u8())
    g = G_667 - G_TOP
    target = exact_groups(SIGMA0_UO2)[g]
    lam = float(ns["fit_lambda"](e, xs, b, g, SIGMA0_UO2, sp, target))
    want = ref.fit_lambda(e, xs, b, g, SIGMA0_UO2, sp, target)
    require(abs(lam - want) < 0.02, f"lambda of U-238 at 6.67 eV in UO2 "
            f"(sigma0 = 8 b): {lam:.3f}, expected {want:.3f}")
    close(float(ref.ir_group(e, xs, b[g:g + 2], SIGMA0_UO2, lam, sp)[0]),
          target, 5e-3, "the IR capture with your lambda equals the exact one")
    require(lam < 0.2, f"lambda(U-238, 6.67 eV) = {lam:.3f}: a low U-238 "
            "resonance should be nearly WR")


def check_background(ns):
    """sigma0 of U-238 in UO2: about 8 b, almost all from oxygen."""
    data, cell = _data(), default_cell()
    N = day01.number_densities(cell, data)["fuel"]
    s = float(ns["background_sigma0"](N, "U238", {}, data))
    close(s, ref.background_sigma0(N, "U238", {}, data), 1e-10,
          "sigma0 of U-238 in UO2, every lambda = 1")
    require(7.5 < s < 8.5, f"sigma0 = {s:.2f} b, expected about 8 b")
    s_no_o = float(ns["background_sigma0"](N, "U238", {"O16": 0.0}, data))
    close(s_no_o, ref.background_sigma0(N, "U238", {"O16": 0.0}, data),
          1e-10, "sigma0 with lambda(O-16) = 0: only U-235 is left")


def run(ns):
    from . import missing
    gone = missing(ns, FUNCS)
    if gone:
        return [{"name": "Functions defined", "ok": False,
                 "detail": "missing: " + ", ".join(gone)}]
    return run_all([
        ("IR flux: NR and WR limits", check_ir_flux),
        ("IR group values", check_ir_group),
        ("λ fitted to the exact flux", check_fit),
        ("Background σ₀ of U-238 in UO₂", check_background),
    ], ns)


# ---------------------------------------------------------------- k-meter

#: Goldstein-Cohen lambda of U-238 in the WIMS-D library: one number for
#: every heavy nuclide (A > 215), every group. The only openly published
#: value, so the k-meter stands on it; the fits below benchmark it.
WIMS_LAMBDA = 0.2


def library_lambda(ns, grid=None, n_lam=101):
    """lambda per group of the window fitted the way a library is made:
    once, over a set of dilutions, not at the problem's own sigma0.

    For each group the lambda on a grid of ``n_lam`` values in [0, 1] that
    minimises the sum over the dilutions of (IR / exact - 1)^2, with the
    reader's ``ir_group``. ``grid`` defaults to Day 5's sigma0 values up to
    1e4 b. (A bisection per dilution is ill-conditioned at high dilution,
    where NR and WR almost coincide; least squares is not.)
    """
    grid = grid or [s for s in day05.SIGMA0_GRID if s <= 1e4]
    key = ("library", tuple(grid), n_lam)
    if key in _CACHE:
        return _CACHE[key]
    w, sp = window(), ref.sigma_p(_u8())
    lam = np.linspace(0.0, 1.0, n_lam)
    err = np.zeros((len(w) - 1, n_lam))
    for s0 in grid:
        e, phi, xs = exact(s0)
        t = day04.group_average(e, xs["capture"], w, phi)
        for j, l in enumerate(lam):
            v = np.asarray(ns["ir_group"](e, xs, w, s0, l, sp), dtype=float)
            err[:, j] += (v / t - 1.0) ** 2
    out = lam[np.argmin(err, axis=1)]
    _CACHE[key] = out
    return out


def in_situ_lambda(ns, s0):
    """lambda per group fitted to the exact flux at ``s0`` itself. By
    construction this reproduces the exact homogeneous captures at s0
    (where a lambda in [0, 1] can): a benchmark, not a prediction."""
    e, phi, xs = exact(s0)
    w, sp = window(), ref.sigma_p(_u8())
    target = day04.group_average(e, xs["capture"], w, phi)
    return np.array([float(ns["fit_lambda"](e, xs, w, g, s0, sp, target[g]))
                     for g in range(len(w) - 1)])


def ir_resonance_integral(ns, lam=WIMS_LAMBDA):
    """Effective resonance integral of U-238 in the pin with the reader's
    IR group captures between 1000 and 3 eV at the cell's sigma0, with
    ``lam`` (one number or one per group of the window); Day 5's tables
    elsewhere. Same group-level formula as Day 5 (checks.day05.group_ri).

    Returns:
        (ri, sigma0).
    """
    cap, flux, du, keep, s0 = ir_rates(ns, lam)
    return float(np.sum((cap * du * flux)[keep])), s0


def ir_rates(ns, lam=WIMS_LAMBDA):
    """The parts of ir_resonance_integral per group: (capture (b), flux
    per unit lethargy, lethargy widths, mask of the groups above 0.625 eV,
    sigma0). Day 13 replaces the statistical groups in them."""
    from .day05 import _setup
    s0 = cell_sigma0(ns)
    data, e5, xs5, b = _setup(T_FUEL)
    if "table" not in _CACHE:
        _CACHE["table"] = day05.bondarenko_table(e5, xs5, b,
                                                 default_cell()["T_water"])
    tab = _CACHE["table"]
    grid = np.log(np.asarray(day05.SIGMA0_GRID))

    def at(r):
        t = np.asarray(tab[r])
        return np.array([np.interp(np.log(s0), grid, t[:, g])
                         for g in range(t.shape[1])])

    cap, tot = at("capture"), at("total")
    e, phi, xs = exact(s0)
    w, sp = window(), ref.sigma_p(_u8())
    sl = slice(G_TOP, G_TOP + len(w) - 1)
    du = np.log(b[:-1] / b[1:])
    keep = b[1:] >= 0.625
    # NR group flux outside the window (Day 5), exact for its tables
    flux = (sp + s0) / (tot + s0)
    # IR group flux inside: integrate (sa + lam ss + s0) phi = (lam sp +
    # s0)/E over a group; with IR-weighted group values it is exact
    lams = np.broadcast_to(np.asarray(lam, dtype=float), (len(w) - 1,))
    g = {r: np.asarray(ns["ir_group"](e, xs, w, s0, lam, sp, r), float)
         for r in ("capture", "fission", "total")}
    sa = g["capture"] + g["fission"]
    cap[sl] = g["capture"]
    flux[sl] = (lams * sp + s0) / (sa + lams * (g["total"] - sa) + s0)
    return cap, flux, du, keep, s0


def benchmark(ns):
    """The resonance integral (b) and k for each way of choosing lambda:
    NR, WIMS, the library fit, the in-situ fit, WR. Cached."""
    if "benchmark" in _CACHE:
        return _CACHE["benchmark"]
    s0 = cell_sigma0(ns)
    rows = []
    for name, lam in (("NR", 1.0),
                      (f"WIMS {WIMS_LAMBDA:g}", WIMS_LAMBDA),
                      ("library fit", library_lambda(ns)),
                      ("in situ", in_situ_lambda(ns, s0)),
                      ("WR", 0.0)):
        ri, _ = ir_resonance_integral(ns, lam)
        rows.append((name, ri, k_with_ri(ri)[0]))
    _CACHE["benchmark"] = rows
    return rows


def k_with_ri(ri):
    """Day 11's k (Cadilhac spectrum) with p from the resonance integral
    ``ri`` (b). Returns (k, factors); later days reuse it."""
    from . import day06 as c6
    from .day07 import adjust_p_for_xi
    from .day09 import cell_gamma, spectrum_data
    from .day11 import Y_CUT, one_over_v, water
    from ..reference import day06 as r6, day07 as r7, day11 as r11
    if "spectrum" not in _CACHE:
        G, H = water()
        y, phi = r11.cadilhac(G, H, one_over_v(cell_gamma()), y_max=Y_CUT)
        _CACHE["spectrum"] = spectrum_data(np.asarray(y), np.asarray(phi))
    data = _CACHE["spectrum"]
    b = np.asarray(data["groups"], dtype=float)
    chi = r6.chi_groups(b, data["watt"]["a"], data["watt"]["b"])
    k, f, _, _ = adjust_p_for_xi(c6.k_four_factor(data, chi, ri=ri), r7.xi)
    return k, f


def kmeter(ns):
    """Day 11's k with p from the IR resonance integral, WIMS's lambda."""
    ri, s0 = ir_resonance_integral(ns, WIMS_LAMBDA)
    k, f = k_with_ri(ri)
    nr, _ = ir_resonance_integral(ns, 1.0)
    return {"k": k, "factors": f,
            "note": f"p from your IR captures between 1000 and 3 eV with "
                    f"WIMS's lambda = {WIMS_LAMBDA:g} for U-238 at sigma0 = "
                    f"{s0:.0f} b: I_eff = {ri:.1f} b (NR on the same sigma0: "
                    f"{nr:.1f} b)"}


# ---------------------------------------------------------------- figures

_SETUP = """
    import numpy as np
    from advent.helpers import slowing_down_exact
    u8 = data["nuclides"]["U238"]
    sp = 4 * np.pi * u8["ap"] ** 2                 # potential scattering, 11.3 b
    s0 = 8.0                                       # U-238 in UO2, no escape
    bounds = data["groups"][12:25]                 # 1000 eV ... 3 eV
    # the exact flux: U-238's own scattering exact, the background as 1/E
    E, phi, xs = slowing_down_exact(u8, 900.0, s0, bounds=bounds)
"""


def figures(ns):
    """Flux in the 6.67 eV resonance; group captures exact vs NR vs WR;
    fitted lambdas; the 6.67 eV group against sigma0."""
    from .. import figs
    u8 = _u8()
    sp = ref.sigma_p(u8)
    e, phi, xs = exact(SIGMA0_UO2)
    w = window()
    g = G_667 - G_TOP
    target = exact_groups(SIGMA0_UO2)
    lam = float(ns["fit_lambda"](e, xs, w, g, SIGMA0_UO2, sp, target[g]))
    m = (e > 6.2) & (e < 7.2)
    flux = [figs.line(e[m], (e * phi)[m], "exact")]
    for label, l, dash in (("NR (λ = 1)", 1.0, True), ("WR (λ = 0)", 0.0, True),
                           (f"IR, λ = {lam:.2f} (fitted)", lam, False)):
        part = {k: v[m] for k, v in xs.items()}
        y = e[m] * np.asarray(ns["ir_flux"](e[m], part, SIGMA0_UO2, l, sp))
        flux.append(figs.line(e[m], y, label, dash=dash))

    nr = np.asarray(ns["ir_group"](e, xs, w, SIGMA0_UO2, 1.0, sp), float)
    wr = np.asarray(ns["ir_group"](e, xs, w, SIGMA0_UO2, 0.0, sp), float)
    groups = [figs.steps(w, target, "exact"),
              figs.steps(w, nr, "NR (Day 5)", dash=True),
              figs.steps(w, wr, "WR", dash=True)]

    s_pin = cell_sigma0(ns)
    lib = library_lambda(ns)
    lam_fig = [figs.steps(w, in_situ_lambda(ns, SIGMA0_UO2),
                          "in situ, σ₀ = 8 b (UO₂)"),
               figs.steps(w, in_situ_lambda(ns, s_pin),
                          f"in situ, σ₀ = {s_pin:.0f} b (the pin)"),
               figs.steps(w, lib, "library fit, σ₀ = 1 b … 10⁴ b",
                          dash=True),
               figs.steps(w, np.full(len(w) - 1, WIMS_LAMBDA),
                          f"WIMS, {WIMS_LAMBDA:g}", dash=True)]
    bench = benchmark(ns)

    s0s = np.array(day05.SIGMA0_GRID[:-1])
    b667 = np.array([9.5, 5.0])
    one = {"exact": [], "NR (Bondarenko)": [], "WR": []}
    for s0 in s0s:
        ee, pp, xx = slowing_down_exact(u8, T_FUEL, s0, bounds=b667,
                                        e_min=4.0, e_max=12.0)
        one["exact"].append(day04.group_average(ee, xx["capture"], b667,
                                                pp)[0])
        for key, l in (("NR (Bondarenko)", 1.0), ("WR", 0.0)):
            one[key].append(float(ns["ir_group"](ee, xx, b667, s0, l,
                                                 sp)[0]))
    return [
        figs.figure(
            "Flux in the 6.67 eV resonance of U-238 in UO₂ (σ₀ = 8 b, 900 K)",
            "E (eV)", "E·φ(E)", flux,
            about="The exact flux from the provided "
                  "`slowing_down_exact` against your `ir_flux`. NR assumes "
                  "that U-238's own scattering refills the dip like the "
                  "moderator does, so it puts too much flux in the "
                  "resonance. WR lets U-238 scatter without moving the "
                  "neutron and is close. The fitted IR flux lies between "
                  "them, near WR.",
            recipe=_SETUP + f"""
                g = 9                                          # the 9.5–5 eV group
                target = group_average(E, xs["capture"], bounds, phi)[g]
                lam = fit_lambda(E, xs, bounds, g, s0, sp, target)
                m = (E > 6.2) & (E < 7.2)
                part = {{k: v[m] for k, v in xs.items()}}
                plot(E[m], {{"exact": (E * phi)[m],
                            "NR (λ = 1)": E[m] * ir_flux(E[m], part, s0, 1.0, sp),
                            "WR (λ = 0)": E[m] * ir_flux(E[m], part, s0, 0.0, sp),
                            f"IR, λ = {{lam:.2f}} (fitted)": E[m] * ir_flux(E[m], part, s0, lam, sp)}})
            """.replace("\n                ", "\n    ")),
        figs.figure(
            "U-238 capture per group in UO₂ (σ₀ = 8 b): exact, NR and WR",
            "E (eV)", "σc,g (b)", groups, logx=True, logy=True,
            about="Your `ir_group` with $\\lambda = 1$ (Day 5's "
                  "Bondarenko value) and $\\lambda = 0$, against the group "
                  "average with the exact flux. At 6.67 eV NR overestimates "
                  "capture by 36 %. Around 36, 66 and 102 eV the exact "
                  "value lies above both: neutrons scattered out of a "
                  "strong scattering resonance pile up just below it, "
                  "where its wing still captures. One λ cannot describe "
                  "that.",
            recipe=_SETUP + """
                exact_g = group_average(E, xs["capture"], bounds, phi)
                plot(bounds, {"exact": exact_g,
                              "NR (Day 5)": ir_group(E, xs, bounds, s0, 1.0, sp),
                              "WR": ir_group(E, xs, bounds, s0, 0.0, sp)},
                     logx=True, logy=True)
            """.replace("\n                ", "\n    ")),
        figs.figure(
            "λ of U-238 per group: fitted three ways, and WIMS's value",
            "E (eV)", "λ", lam_fig, logx=True, ylim=[0, 1.05],
            about="Your `fit_lambda` in every group of the window, at "
                  "UO₂'s σ₀ and at the pin's, and a library-style fit: one "
                  "λ per group that matches the exact capture best over "
                  "Day 5's dilutions at once (least squares of the "
                  "relative error, with your `ir_group`). The in-situ fits "
                  "jump with σ₀ (6.67 eV: 0.05 at 8 b, 0.26 at 62 b) and "
                  "often end at 0 or 1, because no IR shape reproduces the "
                  "pile-up below a scattering resonance. Groups without a "
                  "resonance have no meaningful λ and show 0. WIMS uses "
                  "one λ for every group.",
            recipe="""
                import numpy as np
                from advent.helpers import slowing_down_exact
                from advent.checks.day12 import library_lambda
                u8 = data["nuclides"]["U238"]
                sp = 4 * np.pi * u8["ap"] ** 2
                bounds = data["groups"][12:25]
                curves = {}
                for s0 in (8.0, 62.46):                   # UO2, the pin
                    E, phi, xs = slowing_down_exact(u8, 900.0, s0, bounds=bounds)
                    exact_g = group_average(E, xs["capture"], bounds, phi)
                    curves[f"in situ, σ0 = {s0:g} b"] = [
                        fit_lambda(E, xs, bounds, g, s0, sp, exact_g[g])
                        for g in range(len(bounds) - 1)]
                # least squares over sigma0 = 1 ... 1e4 b, with your ir_group
                curves["library fit"] = library_lambda(globals())
                curves["WIMS"] = [0.2] * (len(bounds) - 1)
                plot(bounds, curves, logx=True, ylim=[0, 1.05])
            """),
        figs.figure(
            "U-238 resonance integral in the pin, by choice of λ",
            "", "I_eff (b)",
            [figs.bars([r[0] for r in bench], [r[1] for r in bench], "I_eff")],
            about="The k-meter's effective resonance integral with each "
                  "λ: " + "; ".join(f"{r[0]} {r[1]:.2f} b (k∞ {r[2]:.4f})"
                                    for r in bench) + ". NR is λ = 1 in "
                  "every group, WR λ = 0, the library fit one λ per group "
                  "over all of Day 5's dilutions. The in-situ fit "
                  "reproduces the exact homogeneous answer at the pin's "
                  "σ₀ by construction, so it is the benchmark, not a "
                  "method. WIMS's single λ = 0.2 lands between NR and "
                  "that benchmark, closer to the benchmark; the library "
                  "fit, made for all dilutions at once, does worse at "
                  "this one.",
            recipe="""
                from advent.checks.day12 import benchmark
                rows = benchmark(globals())                # (name, I_eff, k)
                plot([r[0] for r in rows], {"I_eff": [r[1] for r in rows]})
            """),
        figs.figure(
            "The 6.67 eV group against dilution: Bondarenko vs exact",
            "σ₀ (b)", "σc,g (b)",
            [figs.line(s0s, one["exact"], "exact"),
             figs.line(s0s, one["NR (Bondarenko)"], "NR (Bondarenko)",
                       dash=True),
             figs.line(s0s, one["WR"], "WR", dash=True)],
            logx=True, logy=True,
            about="U-238 capture in the 9.5–5 eV group for Day 5's "
                  "dilutions, with the exact flux, NR and WR. At high "
                  "dilution all three agree. The denser the absorber, the "
                  "more NR overestimates: at $\\sigma_0 = 1$ b it gives "
                  "twice the exact capture. WR follows the exact value "
                  "everywhere for this group.",
            recipe="""
                import numpy as np
                from advent.helpers import slowing_down_exact
                u8 = data["nuclides"]["U238"]
                sp = 4 * np.pi * u8["ap"] ** 2
                b = [9.5, 5.0]
                s0s = [1.0, 10.0, 30.0, 100.0, 300.0, 1e3, 1e4]
                ex, nr, wr = [], [], []
                for s0 in s0s:
                    # a short window around the group is enough
                    E, phi, xs = slowing_down_exact(u8, 900.0, s0, bounds=b, e_min=4.0, e_max=12.0)
                    ex.append(group_average(E, xs["capture"], b, phi)[0])
                    nr.append(ir_group(E, xs, b, s0, 1.0, sp)[0])
                    wr.append(ir_group(E, xs, b, s0, 0.0, sp)[0])
                plot(s0s, {"exact": ex, "NR (Bondarenko)": nr, "WR": wr},
                     logx=True, logy=True)
            """),
    ]
