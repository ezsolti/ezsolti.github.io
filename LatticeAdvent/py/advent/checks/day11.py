"""Day 11 checks: Cadilhac's synthetic model against exact kernels."""

import math

import numpy as np

from ..data import K_BOLTZMANN, load_evaluation
from ..helpers import law_kernel, tabulated, water_gh
from ..reference import day09, day10, day11 as ref
from . import close, require, run_all

FUNCS = ["cadilhac_derivatives"]
#: Given in the starter, used by the checks as the reader has them.
GIVEN = ["proton_gas_gh", "cadilhac"]
T = 580.0
KT = K_BOLTZMANN * T
Y_CUT = 4.0 / KT                  # the thermal cutoff, 4 eV
#: Absorbers of the water fit, sigma_a(kT) / sigma_free (1/v).
FIT_GAMMAS = (0.05, 0.3, 1.0)


def _law():
    return load_evaluation()["thermal_laws"]["H_in_H2O"]


def one_over_v(gamma):
    """a(y) = gamma / sqrt(y): a 1/v absorber, gamma = sigma_a(kT)/sigma_free."""
    return lambda y: gamma / np.sqrt(y)


def pu_like(ratio=0.2):
    """A Pu-239-like absorber: 1/v plus one resonance at 0.296 eV (width
    0.1 eV), scaled to sigma_a(0.0253 eV)/sigma_free = ``ratio``
    (the case of Cadilhac's report, Fig. 2). Function of y at 580 K."""
    def shape(e):
        g2 = 0.05 ** 2
        return (450.0 * np.sqrt(0.0253 / e)
                + 5000.0 * g2 / ((e - 0.296) ** 2 + g2) * np.sqrt(0.296 / e))
    c = ratio / shape(0.0253)
    return lambda y: c * shape(y * KT)


def water():
    """Fast G(y), H(y) of the fitted water."""
    law = _law()
    return (tabulated(lambda y: water_gh(y, law)[0]),
            tabulated(lambda y: water_gh(y, law)[1]))


def heavy_gas():
    return (lambda y: 1.0), (lambda y: 0.0)


def proton_gas(fn):
    """Fast G, H from a proton_gas_gh implementation."""
    return (tabulated(lambda y: np.asarray(fn(y), float)[0]),
            tabulated(lambda y: np.asarray(fn(y), float)[1]))


# ------------------------------------------------- exact integral spectra

_FINE = {}


def _fine():
    """Fine log groups (260 to 8 eV, solved below 4 eV) with Day 10's
    Nelkin and Day 8's free proton kernels as transfer matrices."""
    if not _FINE:
        data = load_evaluation()
        law = data["thermal_laws"]["H_in_H2O"]
        h = data["nuclides"]["H1"]
        A, sf = h["awr"], h["thermal"]["scatter"]
        edges = np.geomspace(1e-5, 8.0, 261)
        mid = np.sqrt(edges[1:] * edges[:-1])
        nsub = 8
        sub = np.concatenate([np.geomspace(a, b, nsub + 1)[:-1]
                              for a, b in zip(edges[:-1], edges[1:])])
        sub = np.append(sub, edges[-1])
        from ..reference import day08
        kernels = {
            "Nelkin": law_kernel(lambda a: day10.nelkin_lines(a, T, law),
                                 law["translation"], T, A,
                                 sf * ((A + 1) / A) ** 2, e_max=8.6),
            "free": lambda e, ep: day08.free_gas_kernel(e, ep, T, A, sf)}
        mats = {}
        for name, k in kernels.items():
            s = k(mid[:, None], sub[None, :])
            seg = 0.5 * (s[:, 1:] + s[:, :-1]) * np.diff(sub)[None, :]
            mats[name] = seg.reshape(len(mid), len(mid), nsub).sum(axis=2)
        _FINE.update(edges=edges, mid=mid, sf=sf, mats=mats)
    return _FINE


def exact_spectrum(sigma_a, model="Nelkin"):
    """E phi(E) per H atom in an infinite medium of the model's hydrogen
    with absorber ``sigma_a`` (function of y), = 1 per unit slowing down
    above 4 eV. Returns (y, E phi) on the fine groups below 4 eV."""
    F = _fine()
    mid, edges, sf = F["mid"], F["edges"], F["sf"]
    K = F["mats"][model]
    w = np.diff(edges)
    th = mid < 4.0
    phi = 1.0 / mid
    it, ft = np.where(th)[0], np.where(~th)[0]
    sa = sf * sigma_a(mid[it] / KT)
    Amat = (np.diag((K[it].sum(axis=1) + sa) * w[it])
            - (K[np.ix_(it, it)] * w[it][:, None]).T)
    b = (K[np.ix_(ft, it)] * (phi[ft] * w[ft])[:, None]).sum(axis=0)
    b += sf * w[it] / edges[-1]          # from above 8 eV (1/E, free H)
    phi[it] = np.linalg.solve(Amat, b)
    return mid[it] / KT, (mid * phi)[it]


def _yphi(res, y):
    """The reader's y phi interpolated at y (log-linear)."""
    yr, ph = (np.asarray(v, dtype=float) for v in res)
    return np.interp(np.log(y), np.log(yr), yr * ph)


# ---------------------------------------------------------------- checks

def check_derivatives(ns):
    """[u', q'] at a few points, with simple G, H and absorber."""
    G = lambda y: 0.8 + 0.1 * y
    H = lambda y: 0.5
    a = one_over_v(0.3)
    for y, z in ((0.05, (0.04, 0.01)), (1.0, (0.5, 0.2)), (20.0, (0.05, 0.9))):
        got = np.asarray(ns["cadilhac_derivatives"](y, np.array(z), G, H, a),
                         dtype=float)
        close(got, ref.cadilhac_derivatives(y, np.array(z), G, H, a), 1e-10,
              f"[u', q'] at y = {y}")


def check_maxwellian(ns):
    """Without absorption every moderator gives the Maxwellian."""
    for name, (G, H) in (("heavy gas", heavy_gas()), ("water", water())):
        y, phi = (np.asarray(v, dtype=float) for v in
                  ns["cadilhac"](G, H, lambda t: 0.0, y_max=30.0))
        m = y < 15
        shape = phi[m] / (y[m] * np.exp(-y[m]))
        close(shape / shape[len(shape) // 2], np.ones(m.sum()), 1e-4,
              f"phi / (y e^-y) for the {name} without absorption")


def check_proton_gas_exact(ns):
    """With the proton-gas G, H the ODE is Wigner-Wilkins (Day 9)."""
    G, H = proton_gas(ns["proton_gas_gh"])
    g = 0.2
    res = ns["cadilhac"](G, H, one_over_v(g), y_max=40.0)
    y, phi = day09.wigner_wilkins(g)
    m = (y > 0.05) & (y < 30)
    got, exact = _yphi(res, y[m]), y[m] * phi[m]
    j = int(np.argmin(np.abs(y[m] - 20.0)))      # the two normalise
    close(got / got[j], exact / exact[j], 2e-3,  # differently: compare shapes
          "Cadilhac with the proton gas's G, H vs Wigner-Wilkins, "
          "gamma = 0.2 (both 1 at y = 20)")


def check_water(ns):
    """Water's G, H: within about 1 % of Nelkin's exact spectra, also for
    the Pu-like absorber that was not in the fit."""
    G, H = water()
    for g in FIT_GAMMAS:
        y, ref_ = exact_spectrum(one_over_v(g))
        m = (y * KT > 2e-3) & (y * KT < 3.0)
        got = _yphi(ns["cadilhac"](G, H, one_over_v(g), y_max=Y_CUT), y[m])
        dev = got / ref_[m] - 1
        rms = float(np.sqrt(np.mean(dev ** 2)))
        require(rms < 0.015, f"gamma = {g}: rms deviation from Nelkin "
                f"{rms:.1%} (expected about 1 %)")
    y, ref_ = exact_spectrum(pu_like())
    m = (y * KT > 2e-3) & (y * KT < 3.0)
    got = _yphi(ns["cadilhac"](G, H, pu_like(), y_max=Y_CUT), y[m])
    worst = float(np.max(np.abs(got / ref_[m] - 1)))
    require(worst < 0.03, f"Pu-like absorber: largest deviation from "
            f"Nelkin {worst:.1%} (expected under 2 %)")


def run(ns):
    from . import missing
    gone = missing(ns, FUNCS + GIVEN)
    if gone:
        return [{"name": "Functions defined", "ok": False,
                 "detail": "missing: " + ", ".join(gone)}]
    return run_all([
        ("The two derivatives", check_derivatives),
        ("No absorption gives the Maxwellian", check_maxwellian),
        ("Proton gas reproduces Wigner–Wilkins", check_proton_gas_exact),
        ("Water: Nelkin's spectra within ~1 %", check_water),
    ], ns)


# ------------------------------------------------------------------ cell

def kmeter(ns):
    """Four-factor k with thermal cross sections averaged over the cell's
    Cadilhac spectrum (water G, H; the cell's gamma)."""
    from . import day06 as c6
    from .day07 import adjust_p_for_xi
    from .day09 import cell_gamma, spectrum_data
    from ..reference import day06 as r6, day07 as r7
    g = cell_gamma()
    G, H = water()
    y, phi = ns["cadilhac"](G, H, one_over_v(g), y_max=Y_CUT)
    data = spectrum_data(np.asarray(y), np.asarray(phi))
    b = np.asarray(data["groups"], dtype=float)
    chi = r6.chi_groups(b, data["watt"]["a"], data["watt"]["b"])
    k, f, _, _ = adjust_p_for_xi(c6.k_four_factor(data, chi), r7.xi)
    u5 = data["nuclides"]["U235"]["thermal"]["fission"]
    return {"k": k, "factors": f,
            "note": f"thermal sigma over your Cadilhac spectrum of the cell "
                    f"(water G, H; gamma = {g:.3f}; U-235 fission {u5:.0f} b)"}


#: The absorbers as the reader sees them in the recipes (same as
#: one_over_v(0.3) and pu_like() above, written out).
_ABSORBER = {
    "1/v": """
        # The absorber, sigma_a / sigma_free as a function of y = E/kT:
        # 1/v, equal to 0.3 at E = kT (y = 1)
        def sigma_a(y):
            return 0.3 / np.sqrt(y)""",
    "Pu": """
        # The absorber, sigma_a / sigma_free as a function of y = E/kT:
        # a 1/v part plus one resonance at 0.296 eV (half-width 0.05 eV),
        # like Pu-239, scaled so that sigma_a = 0.2 sigma_free at 0.0253 eV
        def shape(E):
            g2 = 0.05 ** 2
            return (450.0 * np.sqrt(0.0253 / E)
                    + 5000.0 * g2 / ((E - 0.296) ** 2 + g2) * np.sqrt(0.296 / E))
        def sigma_a(y):
            return 0.2 * shape(y * kT) / shape(0.0253)""",
}

_SPECTRA = """
    import numpy as np
    from advent.data import K_BOLTZMANN
    from advent.checks.day11 import exact_spectrum
    kT = K_BOLTZMANN * 580.0
    law = data["thermal_laws"]["H_in_H2O"]
    {absorber}

    # 1) the exact answer: Nelkin's kernel (Day 10) with this absorber,
    #    solved as an integral equation on 260 fine groups below 4 eV
    y_ex, Ephi_ex = exact_spectrum(sigma_a)
    y_free, Ephi_free = exact_spectrum(sigma_a, "free")   # Day 8's free gas
    # 2) your Cadilhac ODE with three choices of G and H
    G = tabulated(lambda y: water_gh(y, law)[0])
    H = tabulated(lambda y: water_gh(y, law)[1])
    models = {{"Cadilhac, water": (G, H),
              "Cadilhac, water with H = 0": (G, lambda y: 0.0),
              "heavy gas": (lambda y: 1.0, lambda y: 0.0)}}
    yphi = {{}}
    for name, (g, h) in models.items():
        y, phi = cadilhac(g, h, sigma_a, y_max=4.0 / kT)
        yphi[name] = np.interp(y_ex, y, y * phi)    # y phi(y) = E phi(E)
"""


def _spectra_recipe(absorber, ratio):
    """Recipe of a spectrum (or ratio) figure for one absorber."""
    a = _ABSORBER[absorber].replace("\n        ", "\n    ")
    code = _SPECTRA.format(absorber=a.strip())
    if ratio:
        code += """
    plot(y_ex * kT, {name: v / Ephi_ex for name, v in yphi.items()},
         logx=True, xlim=[1e-3, 3.0], ylim=[0.7, 1.3])
"""
    else:
        code += """
    curves = {"Nelkin kernel (exact)": Ephi_ex, **yphi,
              "free proton gas": (y_free * kT, Ephi_free)}
    plot(y_ex * kT, curves, logx=True, xlim=[1e-3, 3.0], ylim=[0, 3.2])
"""
    return code


_ABOUT = {
    "1/v": "The absorber is $1/v$ with $\\sigma_a = 0.3\\,\\sigma_\\text{free}$ "
           "at $E = kT$, one of the three of the water fit. ",
    "Pu": "The absorber is written out in the recipe: "
          "$\\sigma_a/\\sigma_\\text{free} = 0.2\\,s(E)/s(0.0253)$ with "
          "$s(E) = 450\\sqrt{0.0253/E} + 5000\\,\\frac{\\Gamma^2}"
          "{(E - 0.296)^2 + \\Gamma^2}\\sqrt{0.296/E}$ and "
          "$\\Gamma = 0.05$ eV: a $1/v$ part and one resonance at 0.3 eV, "
          "like Pu-239. It was not in the fit. ",
}


def figures(ns):
    """G and H; spectra for a 1/v and a Pu-like absorber against Nelkin;
    what H does at a resonance."""
    from .. import figs
    G, H = water()
    Gp, Hp = proton_gas(ns["proton_gas_gh"])
    y = np.geomspace(1e-3, Y_CUT, 400)
    gh = [figs.line(y, G(y), "G, water"), figs.line(y, H(y), "H, water"),
          figs.line(y, Gp(y), "G, proton gas", dash=True),
          figs.line(y, Hp(y), "H, proton gas", dash=True)]
    out = [figs.figure("What the model knows about the moderator: G(y) "
                       "and H(y) (heavy gas: G = 1, H = 0)", "y = E/kT",
                       "G, H", gh, logx=True, ylim=[0, 1.3],
                       about="The water's $G$ and $H$ from `water_gh` (fitted "
                             "so that the model reproduces Nelkin's spectra "
                             "at 580 K) and your `proton_gas_gh`. Both go to "
                             "1 at high energy, where the proton scatters "
                             "as if free. The heavy gas would be the line "
                             "$G = 1$, $H = 0$.",
                       recipe="""
                           import numpy as np
                           from advent.data import K_BOLTZMANN
                           law = data["thermal_laws"]["H_in_H2O"]
                           y = np.geomspace(1e-3, 4.0 / (K_BOLTZMANN * 580.0), 400)
                           G, H = water_gh(y, law)
                           Gp, Hp = proton_gas_gh(y)
                           plot(y, {"G, water": G, "H, water": H,
                                    "G, proton gas": Gp, "H, proton gas": Hp},
                                logx=True, ylim=[0, 1.3])
                       """)]
    cases = (("1/v absorber, σa(kT)/σfree = 0.3", one_over_v(0.3), "1/v"),
             ("Pu-239-like absorber (resonance at 0.3 eV)", pu_like(), "Pu"))
    for title, sa, key in cases:
        ye, ex = exact_spectrum(sa)
        e = ye * KT
        m = (e > 1e-3) & (e < 3.0)
        series = [figs.line(e[m], ex[m], "Nelkin kernel (exact)")]
        ratios = []
        for label, (g, h), dash in (("Cadilhac, water", (G, H), False),
                                    ("Cadilhac, water with H = 0",
                                     (G, lambda t: 0.0), True),
                                    ("heavy gas", heavy_gas(), True)):
            v = _yphi(ns["cadilhac"](g, h, sa, y_max=Y_CUT), ye[m])
            series.append(figs.line(e[m], v, label, dash=dash))
            ratios.append(figs.line(e[m], v / ex[m], label, dash=dash))
        yw, ew = exact_spectrum(sa, "free")
        mw = (yw * KT > 1e-3) & (yw * KT < 3.0)
        series.append(figs.line(yw[mw] * KT, ew[mw], "free proton gas",
                                dash=True))
        out.append(figs.figure(
            title, "E (eV)", "E·φ(E)", series, logx=True, ylim=[0, 3.2],
            about=_ABOUT[key] + "The solid line is the exact answer: "
                  "Day 10's Nelkin kernel with this absorber, solved as an "
                  "integral equation on 260 fine groups. The others are "
                  "your `cadilhac` with the water's $G$ and $H$, with $H$ "
                  "switched off, and the heavy gas; the free proton gas is "
                  "Day 8/9's physics. All are one neutron slowing down "
                  "from above 4 eV, per unit lethargy.",
            recipe=_spectra_recipe(key, ratio=False)))
        out.append(figs.figure(
            f"{title}: ratio to Nelkin", "E (eV)", "ratio", ratios,
            logx=True, ylim=[0.7, 1.3],
            about="The same Cadilhac curves divided by the exact Nelkin "
                  "spectrum. " + ("With the water's $G$ and $H$ the model "
                  "stays within 1.6 %; without $H$ or with the heavy gas "
                  "the low-energy end is off by 10–20 %." if key == "1/v"
                  else "With the water's $G$ and $H$ the model stays "
                  "within 1.5 %, although this absorber was not in the "
                  "fit. With $H = 0$ the flux in the resonance is 50 % too "
                  "high: neutrons can only drift through it, so the model "
                  "cannot let them jump across."),
            recipe=_spectra_recipe(key, ratio=True)))
    return out
