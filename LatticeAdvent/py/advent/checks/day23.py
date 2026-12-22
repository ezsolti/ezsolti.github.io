"""Day 23 checks: leakage by the B1 fundamental mode."""

import math

import numpy as np

from .. import library as L
from ..data import load_evaluation
from ..reference import day18 as r18, day21 as r21, day23 as ref
from . import close, require, run_all
from .day19 import N_FUEL, N_WATER

FUNCS = ["b1_spectrum", "critical_buckling"]
GIVEN = ["b1_alpha"]
#: A bare cylindrical core, radius and height (cm): about a 3-loop PWR.
CORE_R, CORE_H = 170.0, 366.0
_CACHE = {}


def _bounds():
    return np.asarray(load_evaluation()["groups"], dtype=float)


def core_buckling():
    """Geometric buckling of the bare cylinder (1/cm^2)."""
    return (2.405 / CORE_R) ** 2 + (math.pi / CORE_H) ** 2


def p1_matrix(region):
    """S1 of a region: each row of S0 times the group's mean cosine
    mu = dtr / Sigma_s, so that the row sums are dtr."""
    S = np.asarray(region["scatter"], dtype=float)
    ss = S.sum(axis=1)
    mu = np.asarray(region["dtr"], float) / np.where(ss > 0, ss, 1.0)
    return mu[:, None] * S


def b1_cell(dataset):
    """(total, S0, S1, nu_fission, chi) of the homogenised cell, weighted
    with Day 20's ring fluxes. The data are not transport corrected: the
    B1 equations carry the anisotropy in S1 themselves."""
    if dataset not in _CACHE:
        from .day21 import cell
        _, V, phi, chi, _ = cell(dataset)
        micro = L.micro_ours() if dataset == "ours" else L.micro_endf()
        N, _ = L.cell_geometry()
        F = r18.region_library(N["fuel"], micro["fuel"])
        W = r18.region_library(N["water"], micro["water"])
        raw = [F] * N_FUEL + [W] * N_WATER
        h0 = r21.homogenize(raw, V, phi)
        h1 = r21.homogenize([dict(r, scatter=p1_matrix(r)) for r in raw],
                            V, phi)
        _CACHE[dataset] = (h0["total"], h0["scatter"], h1["scatter"],
                         h0["nu_fission"], np.asarray(chi, float))
    return _CACHE[dataset]


def _toy():
    """Three groups with upscatter, a forward-peaked light scatterer."""
    t = np.array([0.25, 0.9, 1.6])
    S0 = np.array([[0.12, 0.10, 0.0], [0.0, 0.70, 0.12],
                   [0.0, 0.04, 1.30]])
    S1 = np.array([[0.06, 0.06, 0.0], [0.0, 0.25, 0.05],
                   [0.0, 0.01, 0.20]])
    nf = np.array([0.012, 0.03, 0.42])
    chi = np.array([0.97, 0.03, 0.0])
    return t, S0, S1, nf, chi


# ---------------------------------------------------------------- checks

def check_alpha(ns):
    s = np.array([0.05, 0.3, 1.0, 2.5, 40.0])
    for B2 in (0.01, 0.3, 2.0, -0.001, -0.01):
        close(np.asarray(ns["b1_alpha"](B2, s), float),
              ref.b1_alpha(B2, s), 1e-9, f"alpha at B^2 = {B2}")
    close(np.asarray(ns["b1_alpha"](0.0, s), float), np.ones(5), 1e-12,
          "B = 0: alpha = 1, B1 is P1")
    x2 = np.array([1e-8, 1e-6, 1e-5])
    close(np.asarray(ns["b1_alpha"](1.0, 1.0 / np.sqrt(x2)), float),
          1.0 + 4.0 / 15.0 * x2, 1e-8,
          "small B/Sigma: x - arctan x cancels, use the series "
          "1 + 4x^2/15")
    a = np.asarray(ns["b1_alpha"](0.05, s), float)
    require(np.all(a > 1.0) and np.all(np.diff(a) < 0),
            "B^2 > 0: alpha > 1, and closer to 1 where Sigma is large")


def check_spectrum(ns):
    t, S0, S1, nf, chi = _toy()
    for B2 in (0.0, 0.004, 0.02, -0.003):
        for b1 in (True, False):
            k, psi, D = ns["b1_spectrum"](t, S0, S1, nf, chi, B2, b1)
            kr, pr, Dr = ref.b1_spectrum(t, S0, S1, nf, chi, B2, b1)
            name = "B1" if b1 else "P1"
            close(float(k), kr, 1e-10, f"{name} k at B^2 = {B2}")
            close(np.asarray(psi, float), pr, 1e-10, f"{name} spectrum")
            close(np.asarray(D, float), Dr, 1e-10, f"{name} D per group")
    # one group: k = nuSigma_f / (Sigma_a + B^2 D), D = 1/(3(Sigma - S1))
    one = [np.array([x]) for x in (0.8, 0.0, 0.0, 0.3, 1.0)]
    one[1], one[2] = np.array([[0.7]]), np.array([[0.2]])
    for B2 in (0.0, 0.01):
        k, _, D = ns["b1_spectrum"](*one, B2, False)
        Dp = 1.0 / (3.0 * (0.8 - 0.2))
        close(float(np.asarray(D)[0]), Dp, 1e-12,
              "one group, P1: D = 1 / (3 (Sigma_t - Sigma_s1))")
        close(float(k), 0.3 / (0.1 + B2 * Dp), 1e-12,
              "one group, P1: k = nuSigma_f / (Sigma_a + B^2 D)")
    T, A, A1, F, c = b1_cell("ours")
    from .day21 import cell
    k0 = ns["b1_spectrum"](T, A, A1, F, c, 0.0)[0]
    close(float(k0), cell("ours")[4], 1e-8,
          "B = 0 is the infinite lattice: Day 20's k")


def check_buckling(ns):
    t, S0, S1, nf, chi = _toy()
    for b1 in (True, False):
        B2, k_inf, hist = ns["critical_buckling"](t, S0, S1, nf, chi, b1)
        Br, kr, _ = ref.critical_buckling(t, S0, S1, nf, chi, b1)
        close(float(k_inf), kr, 1e-10, "k-inf of the toy")
        close(float(B2), Br, 1e-6, "its critical buckling")
        k = ref.b1_spectrum(t, S0, S1, nf, chi, float(B2), b1)[0]
        close(k, 1.0, 1e-6, "k = 1 at the critical buckling")
        require(len(hist) >= 2, "history: (B^2, k) per step")
    weak = 0.6 * nf
    B2 = float(ns["critical_buckling"](t, S0, S1, weak, chi)[0])
    require(B2 < 0, f"k-inf < 1 needs a negative B^2 (got {B2:.3g}): the "
            "medium must be fed from outside, cosh instead of cos")
    close(ref.b1_spectrum(t, S0, S1, weak, chi, B2)[0], 1.0, 1e-6,
          "k = 1 at the negative buckling too (arctan -> artanh)")
    B2 = float(ns["critical_buckling"](*b1_cell("ours"))[0])
    close(B2, ref.critical_buckling(*b1_cell("ours"))[0], 1e-6,
          "critical buckling of the cell")


def run(ns):
    from . import missing
    gone = missing(ns, FUNCS + GIVEN)
    if gone:
        return [{"name": "Functions defined", "ok": False,
                 "detail": "missing: " + ", ".join(gone)}]
    return run_all([
        ("The B1 factor alpha", check_alpha),
        ("Fundamental-mode spectrum", check_spectrum),
        ("Critical buckling", check_buckling),
    ], ns)


# ---------------------------------------------------------------- k-meter

def leakage(ns, track):
    """(k_inf, B2 B1, B2 P1, k_eff of the bare core), cached."""
    key = (track, id(ns.get("critical_buckling")), id(ns.get("b1_spectrum")))
    if key not in _CACHE:
        d = b1_cell(track)
        B2, k, _ = ns["critical_buckling"](*d)
        B2p = ns["critical_buckling"](*d, b1=False)[0]
        ke = ns["b1_spectrum"](*d, core_buckling())[0]
        _CACHE[key] = (float(k), float(B2), float(B2p), float(ke))
    return _CACHE[key]


def kmeter(ns):
    from .day21 import FUEL, cell, _bounds as bb
    out = {}
    for track in ("ours", "endf"):
        regs, V, phi, _, _ = cell(track)
        k, B2, B2p, ke = leakage(ns, track)
        f = r21.rate_factors(regs, V, phi, bb(), FUEL)
        note = (f"critical buckling {B2 * 1e3:.2f}e-3 /cm^2 by B1 (P1 "
                f"{B2p * 1e3:.2f}e-3), M^2 = (k-1)/B^2 = {(k - 1) / B2:.0f} "
                f"cm^2. A bare core {2 * CORE_R / 100:.1f} m wide and "
                f"{CORE_H / 100:.2f} m tall: k_eff = {ke:.4f}, "
                f"{(1 / ke - 1 / k) * 1e5:.0f} pcm of leakage")
        out[track] = (k, f, note)
    k, f, note = out["ours"]
    ke, fe, notee = out["endf"]
    return {"k": k, "factors": f, "convention": "rates",
            "note": "k-inf of the lattice, your B1 mode on top: " + note,
            "endf": {"k": ke, "factors": fe,
                     "note": "same method on ENDF/B-VIII.0 group data: "
                             + notee}}


# ---------------------------------------------------------------- figures

def _two_group_buckling(c, D):
    """B^2 with k = 1 for two-group diffusion data c and coefficients D."""
    def k(B2):
        A = np.diag(c["total"] + B2 * np.asarray(D)) - c["scatter"].T
        return float(c["nu_fission"] @ np.linalg.solve(A, c["chi"])) - 1.0
    x0, x1 = 0.0, 1e-3
    f0, f1 = k(x0), k(x1)
    for _ in range(50):
        if abs(f1) < 1e-10:
            break
        x0, x1 = x1, x1 - f1 * (x1 - x0) / (f1 - f0)
        f0, f1 = f1, k(x1)
    return x1


def figures(ns):
    from .. import figs, references
    b = _bounds()
    th = b[:-1] <= 0.625 * 1.0001
    lines, dl = [], []
    share = {}
    for track, dash in (("ours", False), ("endf", True)):
        d = b1_cell(track)
        k, B2, _, _ = leakage(ns, track)
        _, p0, D0 = ns["b1_spectrum"](*d, 0.0)
        _, pc, Dc = ns["b1_spectrum"](*d, B2)
        p0, pc, Dc = (np.asarray(x, float) for x in (p0, pc, Dc))
        name = "" if track == "ours" else ", ENDF"
        lines.append(figs.steps(b, pc / p0, "critical / infinite" + name,
                                dash=dash))
        lk = B2 * Dc * pc
        share[track] = (pc[th].sum() / p0[th].sum(), lk.sum(),
                        lk[b[1:] >= 1e5 * 0.9999].sum() / lk.sum())
        if track == "ours":
            dl.append(figs.steps(b, Dc, "B1 current, your data"))
            T, _, S1 = d[0], d[1], d[2]
            dl.append(figs.steps(b, 1.0 / (3.0 * (T - S1.sum(axis=1))),
                                 "1 / (3 Σ_tr), your data", dash=True))
        else:
            dl.append(figs.steps(b, Dc, "B1 current, ENDF"))
    # Day 21's two-group diffusion: D = 1 / (3 Sigma_tr) of the collapsed
    # Sigma_tr, and with 1 / (3 Sigma_tr) itself flux-averaged
    from .day21 import cell, two_group
    from ..reference import day21 as r21_
    c = two_group(vars(r21_), "ours")
    regs, V, phi, _, _ = cell("ours")
    h = r21_.homogenize(regs, V, phi)
    Dg = 1.0 / (3.0 * np.asarray(h["total"]))
    Dmfp = np.array([(Dg[m] * h["phi"][m]).sum() / h["phi"][m].sum()
                     for m in (~th, th)])
    B2d, B2m = _two_group_buckling(c, c["D"]), _two_group_buckling(c, Dmfp)
    k, B2, B2p, ke = leakage(ns, "ours")
    d = b1_cell("ours")
    Dc = np.asarray(ns["b1_spectrum"](*d, B2)[2], float)
    ratio = Dc * 3.0 * (d[0] - d[2].sum(axis=1))
    about2 = ("The B1 mode defines D in each group by the current it "
              "carries, J = −D ∇φ, including the anisotropic scattering "
              "into the group from the groups above (S1 off the diagonal). "
              "The out-scatter estimate 1/(3 Σ_tr) leaves that in-scatter "
              "out. They differ both ways: above 0.5 MeV the B1 D is "
              "smaller, below 0.25 MeV larger, by up to "
              f"{(ratio.max() - 1) * 100:.0f} % in the coldest groups. "
              "Collapsing to two groups matters more than either: "
              "Day 21's D = 1/(3 Σ_tr) of the averaged Σ_tr gives a "
              f"critical B² of {B2d * 1e3:.2f}e-3 /cm², averaging the "
              f"mean free path instead gives {B2m * 1e3:.2f}e-3, and B1 "
              f"{B2 * 1e3:.2f}e-3.")
    return [
        figs.figure(
            "Leakage: critical spectrum over infinite-medium spectrum",
            "E (eV)", "ψ(B_c) / ψ(0)", lines, logx=True,
            about="Both spectra for one fission neutron. At the critical "
                  f"buckling B² = {B2 * 1e3:.2f}e-3 /cm² "
                  f"{share['ours'][1] * 100:.1f} % of the neutrons leak "
                  "(B² Σ D ψ), so that the rest make exactly one new one. "
                  "Above 1 MeV some of the newborn neutrons leak at once; "
                  "below, the ratio falls with lethargy, as each group has "
                  "lost what leaked from every group above it. "
                  f"{share['ours'][2] * 100:.0f} % of the leakage happens "
                  "above 0.1 MeV, where mean free paths are long. Only "
                  f"{share['ours'][0] * 100:.0f} % of the thermal flux of "
                  "the infinite lattice is left (ENDF "
                  f"{share['endf'][0] * 100:.0f} %), and below 1 eV the "
                  "ratio hardly changes: thermal neutrons do not get far "
                  "before they are absorbed.",
            recipe="""
                from advent.checks.day23 import b1_cell
                total, S0, S1, nu_fission, chi = b1_cell("ours")
                B2, k_inf, hist = critical_buckling(total, S0, S1, nu_fission, chi)
                k0, psi0, D0 = b1_spectrum(total, S0, S1, nu_fission, chi, 0.0)
                kc, psic, Dc = b1_spectrum(total, S0, S1, nu_fission, chi, B2)
                plot(data["groups"], {"critical / infinite": psic / psi0}, logx=True)
            """),
        figs.figure(
            "Diffusion coefficient per group", "E (eV)", "D (cm)", dl,
            logx=True, logy=True, about=about2,
            recipe="""
                from advent.checks.day23 import b1_cell
                total, S0, S1, nu_fission, chi = b1_cell("ours")
                B2, k_inf, hist = critical_buckling(total, S0, S1, nu_fission, chi)
                kc, psic, Dc = b1_spectrum(total, S0, S1, nu_fission, chi, B2)
                plot(data["groups"], {"B1 current, your data": Dc,
                                      "1 / (3 Σ_tr), your data": 1 / (3 * (total - S1.sum(axis=1)))},
                     logx=True, logy=True)
            """),
    ]
