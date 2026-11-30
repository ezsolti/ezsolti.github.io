"""Day 13 checks: unresolved resonances by statistics."""

import math

import numpy as np

from ..data import K_BOLTZMANN, load_evaluation
from ..reference import day12 as r12, day17 as r17
from ..reference.day02 import wavenumber
from ..reference import day13 as ref
from . import close, require, run_all
from .day12 import T_FUEL, _u8

FUNCS = ["penetrability", "probability_table"]
#: Wigner spacings sampled per group (s-wave), the seed and the bands.
N_SPACINGS = 500
SEED = 2027
N_BANDS = 20
_CACHE = {}


def params():
    """U-238's average resonance parameters, with awr, channel radius and
    potential scattering added."""
    u8 = _u8()
    p = dict(u8["unresolved"])
    p["awr"] = u8["awr"]
    p["radius"] = 0.123 * round(u8["mass"]) ** (1.0 / 3.0) + 0.08
    p["sigma_p"] = r12.sigma_p(u8)
    return p


def doppler_width(energy, p=None, temperature=T_FUEL):
    p = p or params()
    return math.sqrt(4.0 * energy * K_BOLTZMANN * temperature / p["awr"])


def ladder_window(ns, e_lo, e_hi, rng, temperature=T_FUEL, step=None):
    """One realisation of every spin sequence on [e_lo, e_hi): the energy
    grid (a quarter Doppler width apart) and the capture and total cross
    sections. Levels are sampled 20 spacings beyond both ends, so the
    window's edges see their neighbours' wings."""
    p = params()
    d0 = p["D0"]
    step = step or doppler_width(e_lo, p, temperature) / 4.0
    e = np.arange(e_lo, e_hi, step)
    cap = np.zeros_like(e)
    tot = np.full_like(e, p["sigma_p"])
    for l, J in p["sequences"]:
        D = d0 * 2.0 / (2.0 * J + 1.0)
        S = p["S0"] if l == 0 else p["S1"]
        e0, gn = ns["sample_ladder"](max(e_lo - 20.0 * d0, 1.0),
                                     e_hi + 20.0 * d0, D, S * D, l,
                                     p["awr"], p["radius"], rng)
        c, t = ns["ladder_xs"](e, e0, gn, p["gamma_g"], (2.0 * J + 1.0) / 2.0,
                               p["awr"], temperature, 0.0)
        cap += np.asarray(c, dtype=float)
        tot += np.asarray(t, dtype=float)
    return e, cap, tot


def group_points(ns, e1, e2, n_spacings=N_SPACINGS, seed=SEED):
    """The sampled pointwise data of U-238 in the group [e1, e2] at 900 K.

    A window of at most n_spacings s-wave spacings at the group's centre in
    lethargy, sampled as often as it takes to cover n_spacings spacings in
    all; points weighted by 1/E (lethargy). Returns (total, capture,
    weight, first) with first = (e, capture, total) of the first
    realisation."""
    p = params()
    d0 = p["D0"]
    width = min(e2 - e1, n_spacings * d0)
    c = math.sqrt(e1 * e2)
    lo = min(max(e1, c - width / 2.0), e2 - width)
    hi = lo + width
    rng = np.random.default_rng(seed)
    caps, tots, ws = [], [], []
    first = None
    for _ in range(math.ceil(n_spacings * d0 / width)):
        e, cap, tot = ladder_window(ns, lo, hi, rng)
        if first is None:
            first = (e, cap, tot)
        caps.append(cap)
        tots.append(tot)
        ws.append(1.0 / e)
    return (np.concatenate(tots), np.concatenate(caps), np.concatenate(ws),
            first)


def unresolved_group(ns, e1, e2, n_spacings=N_SPACINGS, seed=SEED,
                     n_bands=N_BANDS):
    """Probability table of U-238 in the group [e1, e2] at 900 K from
    group_points. Returns {p, sigma_t, sigma_c, dilute} plus the first
    realisation (e, capture, total)."""
    tot, cap, w, first = group_points(ns, e1, e2, n_spacings, seed)
    pb, st, sc = ns["probability_table"](tot, cap, w, n_bands)
    return {"p": np.asarray(pb, float), "sigma_t": np.asarray(st, float),
            "sigma_c": np.asarray(sc, float),
            "dilute": float(np.sum(w * cap) / np.sum(w)),
            "e": first[0], "capture": first[1], "total": first[2]}


def groups():
    """Indices and bounds of the groups inside the statistical range."""
    data = load_evaluation()
    b = np.asarray(data["groups"], dtype=float)
    lo, hi = params()["range"]
    idx = [g for g in range(len(b) - 1)
           if b[g + 1] >= lo * 0.999 and b[g] <= hi * 1.001]
    return idx, b


def unresolved_tables(ns, key="ours"):
    """Probability tables of every statistical group (cached per key):
    (idx, list of unresolved_group dicts)."""
    ck = ("tables", key)
    if ck not in _CACHE:
        idx, b = groups()
        _CACHE[ck] = (idx, [unresolved_group(ns, b[g + 1], b[g])
                            for g in idx])
    return _CACHE[ck]


def unresolved_capture(ns, sigma0s, betas, key="ours"):
    """Shielded U-238 capture and group flux in the statistical groups
    for the rod's background terms: (idx, capture, flux, dilute, tables)."""
    idx, tabs = unresolved_tables(ns, key)
    sp = params()["sigma_p"]
    cap, phi = [], []
    for t in tabs:
        c, f = ns["table_shielding"](t["p"], t["sigma_t"], t["sigma_c"], sp,
                                     sigma0s, betas)
        cap.append(float(c))
        phi.append(float(f))
    return (idx, np.array(cap), np.array(phi),
            np.array([t["dilute"] for t in tabs]), tabs)


# ---------------------------------------------------------------- checks

def check_penetrability(ns):
    p = params()
    e = np.array([1.0, 200.0, 1e3, 1e4, 1e5, 1e6, 1e7])
    close(np.asarray(ns["penetrability"](0, e, p["awr"], p["radius"]), float),
          np.ones_like(e), 1e-12, "s-waves: v0 = 1")
    v1 = np.asarray(ns["penetrability"](1, e, p["awr"], p["radius"]), float)
    close(v1, ref.penetrability(1, e, p["awr"], p["radius"]), 1e-10,
          "p-waves: v1 = x/(1 + x), x = (ka)^2")
    require(v1[0] < 1e-5 and v1[-1] > 0.9,
            "p-waves barely get in at 1 eV and freely at 10 MeV")


def check_ladder(ns):
    p = params()
    args = (1000.0, 3000.0, 20.5, 2.2e-3, 1, p["awr"], p["radius"])
    e0, gn = ns["sample_ladder"](*args, np.random.default_rng(7))
    e0r, gnr = ref.sample_ladder(*args, np.random.default_rng(7))
    e0, gn = np.asarray(e0, float), np.asarray(gn, float)
    require(e0.shape == e0r.shape, f"{len(e0)} levels between 1 and 3 keV, "
            f"expected {len(e0r)} with the same random numbers: draw u, then "
            "y, n = int(2 (e_hi - e_lo)/D) + 10 of each")
    close(e0, e0r, 1e-12, "level energies (same seed)")
    close(gn, gnr, 1e-10, "neutron widths (same seed)")
    # statistics of a long s-wave ladder
    e0, gn = ns["sample_ladder"](1e4, 1e4 + 2e4, 1.0, 1e-3, 0, p["awr"],
                                 p["radius"], np.random.default_rng(1))
    e0, gn = np.asarray(e0, float), np.asarray(gn, float)
    d = np.diff(e0)
    require(abs(d.mean() - 1.0) < 0.02,
            f"mean spacing {d.mean():.3f}, expected D = 1")
    small = float(np.mean(d < 0.1))
    require(small < 0.02, f"{small:.1%} of the spacings are below D/10: "
            "Wigner's levels repel (0.8 %), random ones would give 9.5 %")
    x = gn / (1e-3 * np.sqrt(e0))
    require(abs(x.mean() - 1.0) < 0.05,
            f"mean reduced width {x.mean():.3f} of the average, expected 1")
    require(np.median(x) < 0.6, f"median reduced width {np.median(x):.2f}: "
            "Porter-Thomas (one degree of freedom) has its median at 0.45")


def check_xs(ns):
    p = params()
    awr, sp = p["awr"], p["sigma_p"]
    e = np.linspace(980.0, 1020.0, 4001)
    e0, gn = np.array([1000.0]), np.array([0.3])
    for T in (1e-3, 900.0):
        c, t = ns["ladder_xs"](e, e0, gn, 0.023, 1.0, awr, T, sp)
        cr, tr = ref.ladder_xs(e, e0, gn, 0.023, 1.0, awr, T, sp)
        close(np.asarray(c, float) + cr.max() * 1e-3, cr + cr.max() * 1e-3,
              1e-6, f"capture of one level at {T:g} K")
        close(np.asarray(t, float), tr, 1e-6, f"total at {T:g} K")
    c, _ = ns["ladder_xs"](e, e0, gn, 0.023, 1.0, awr, 1e-3, sp)
    k0 = float(wavenumber(1000.0, awr))
    peak = 4 * math.pi / k0 ** 2 * gn[0] / 0.323 * 0.023 / 0.323
    close(float(np.max(c)), peak, 2e-3,
          "near 0 K the capture peak is sigma0 Gamma_g/Gamma")
    rng = np.random.default_rng(3)
    e = np.arange(2000.0, 2300.0, 0.25)
    e0, gn = ref.sample_ladder(1500.0, 2800.0, 20.5, 2.2e-3, 0, awr,
                               p["radius"], rng)
    c, t = ns["ladder_xs"](e, e0, gn, 0.023, 1.0, awr, 900.0, sp)
    cr, tr = ref.ladder_xs(e, e0, gn, 0.023, 1.0, awr, 900.0, sp)
    close(np.asarray(c, float) + cr.max() * 1e-3, cr + cr.max() * 1e-3, 1e-6,
          "capture of a ladder at 900 K")


def check_table(ns):
    e = np.linspace(1.0, 2.0, 5001)
    st = 12.0 + 300.0 / (1.0 + (40.0 * (e - 1.5)) ** 2)
    sc = 0.8 * (st - 12.0)
    w = 1.0 / e
    for n in (1, 7, 20):
        pb, tb, cb = (np.asarray(v, float)
                      for v in ns["probability_table"](st, sc, w, n))
        pr, trf, crf = ref.probability_table(st, sc, w, n)
        require(pb.shape == pr.shape, f"{n} bands: {len(pb)} non-empty, "
                f"expected {len(pr)}")
        close(pb, pr, 1e-10, f"{n} bands: probabilities")
        close(tb, trf, 1e-10, f"{n} bands: band totals")
        close(cb, crf, 1e-10, f"{n} bands: band captures")
        close(float(pb.sum()), 1.0, 1e-12, "probabilities sum to 1")
        close(float(np.sum(pb * cb)), float(np.sum(w * sc) / np.sum(w)),
              1e-10, "the table keeps the average capture")


def check_shielding(ns):
    pb = np.array([0.6, 0.3, 0.1])
    st = np.array([12.0, 40.0, 400.0])
    sc = np.array([0.1, 10.0, 300.0])
    sp = 11.3
    c, f = ns["table_shielding"](pb, st, sc, sp, [1e12], [1.0])
    close(float(c), float(np.sum(pb * sc)), 1e-9,
          "infinite dilution: the plain average")
    close(float(f), 1.0, 1e-9, "and the flux is 1/E")
    for s0, bet in (([50.0], [1.0]), ([61.0, 243.0], [1.081, -0.081])):
        c, f = ns["table_shielding"](pb, st, sc, sp, s0, bet)
        cr, fr = ref.table_shielding(pb, st, sc, sp, s0, bet)
        close(float(c), cr, 1e-10, f"sigma0 = {s0}: shielded capture")
        close(float(f), fr, 1e-10, f"sigma0 = {s0}: group flux")
    # the table shields like the pointwise data it came from
    p = params()
    e, cap, tot = ladder_window(vars(ref), 1000.0, 1400.0,
                                np.random.default_rng(5))
    w = 1.0 / e
    phi = sum(b * (sp + s) / (tot + s) for s, b in ((61.0, 1.081),
                                                   (243.0, -0.081)))
    exact = float(np.sum(w * cap * phi) / np.sum(w * phi))
    tb = ns["probability_table"](tot, cap, w, N_BANDS)
    c, _ = ns["table_shielding"](*tb, p["sigma_p"], [61.0, 243.0],
                                 [1.081, -0.081])
    close(float(c), exact, 0.02, "20 bands shield a sampled ladder like its "
          "pointwise cross sections (within 2 %)")


def run(ns):
    from . import missing
    gone = missing(ns, FUNCS)
    if gone:
        return [{"name": "Functions defined", "ok": False,
                 "detail": "missing: " + ", ".join(gone)}]
    return run_all([
        ("Penetrability", check_penetrability),
        ("A ladder: Wigner spacings, Porter-Thomas widths", check_ladder),
        ("Doppler-broadened cross sections of a ladder", check_xs),
        ("Probability table", check_table),
        ("Shielding with a table", check_shielding),
    ], ns)


# ---------------------------------------------------------------- k-meter

def cell_backgrounds():
    """(sigma0s, betas) of U-238 in our rod as Day 12 has it: one term,
    the fuel's background plus Wigner's escape term."""
    from . import day12 as c12
    return [c12.cell_sigma0(vars(r12))], [1.0]


def rod_backgrounds():
    """(sigma0s, betas) of U-238 in our rod from Day 17 on: the two terms
    of the equivalence with Sauer's Dancoff factor (reference functions)."""
    if "rod" not in _CACHE:
        from . import day17 as c17
        C = c17.cell_dancoff()
        s0s = c17.shielded(vars(r17), C)[2]
        _CACHE["rod"] = (list(s0s), list(r17.dancoff_coefficients(C)[1]))
    return _CACHE["rod"]


def with_unresolved(x_capture, phi, sigma0s, betas, ns=None, key="ours"):
    """Group capture and flux of U-238 (all groups) with the statistical
    groups replaced by the probability tables shielded with (sigma0s,
    betas), and the resonance integral sum capture x flux x du above
    0.625 eV. ``ns`` holds table_shielding etc. (default: the reference).

    Returns:
        (capture, phi, ri).
    """
    from .day05 import _setup
    ns = ns or vars(ref)
    idx, cap, ph, _, _ = unresolved_capture(ns, sigma0s, betas, key)
    c = np.array(x_capture, dtype=float)
    f = np.array(phi, dtype=float)
    c[idx] = cap
    f[idx] = ph
    b = _setup(T_FUEL)[3]
    du = np.log(b[:-1] / b[1:])
    keep = b[1:] >= 0.625
    return c, f, float(np.sum((c * f * du)[keep]))


def completed_ri(ns=None):
    """Day 12's resonance integral (WIMS lambda, reference functions)
    with the statistical groups from the probability tables at Day 12's
    sigma0 (``ns``: the URR functions, default the reference). Returns
    (ri, ri12, sigma0)."""
    from . import day12 as c12
    if ns is None or ns is vars(ref):
        ns = None
    key = ("completed", id(ns))
    if key not in _CACHE:
        cap, flux, du, keep, s0 = c12.ir_rates(vars(r12), c12.WIMS_LAMBDA)
        ri12 = float(np.sum((cap * du * flux)[keep]))
        s0s, betas = cell_backgrounds()
        _, _, ri = with_unresolved(cap, flux, s0s, betas, ns,
                                   "ours" if ns is None else id(ns))
        _CACHE[key] = (ri, ri12, s0)
    return _CACHE[key]


def kmeter(ns):
    """Day 12's k with the resonance integral completed above 200 eV."""
    from .day12 import k_with_ri
    ri, ri12, s0 = completed_ri(ns)
    k, f = k_with_ri(ri)
    return {"k": k, "factors": f,
            "note": f"p from Day 12's IR resonance integral, with U-238 "
                    f"capture between 200 eV and 100 keV from your "
                    f"probability tables at the rod's sigma0 = {s0:.0f} b: "
                    f"I_eff = {ri:.1f} b, was {ri12:.1f} b"}


# ---------------------------------------------------------------- figures

def figures(ns):
    """One ladder; the group capture against the smooth guess and ENDF."""
    import json
    import os
    from .. import figs
    e, cap, _ = ladder_window(ns, 1000.0, 1300.0, np.random.default_rng(1))
    from . import day12 as c12
    ri, ri12, s0 = completed_ri(ns)
    idx, b = groups()
    _, scap, _, dil, _ = unresolved_capture(ns, *cell_backgrounds(),
                                            key="ours" if ns is vars(ref)
                                            else id(ns))
    lo, hi = idx[0], idx[-1] + 1
    bb = b[lo:hi + 1]
    with open(os.path.join(os.path.dirname(os.path.dirname(__file__)),
                           "endf8_cell.json")) as fh:
        endf = json.load(fh)
    ce = np.asarray(endf["fuel"]["U238"]["capture"], dtype=float)[lo:hi]
    old = c12.ir_rates(vars(r12), c12.WIMS_LAMBDA)[0][lo:hi]
    dev = np.abs(scap / ce - 1).max()
    dev_old = (1 - old / ce).max()
    return [
        figs.figure(
            "A sampled ladder of U-238 at 1 keV, 900 K",
            "E (eV)", "σ_c (b)",
            [figs.line(e, cap, "capture")],
            logy=True,
            about="Your `sample_ladder` and `ladder_xs`, 300 eV of one "
                  "draw: s-wave levels about 20 eV apart, and two "
                  "p-wave sequences in between whose neutron widths the "
                  "centrifugal barrier still holds down, so their peaks are "
                  "low. No two s-wave levels sit close together (Wigner), "
                  "and the peak heights scatter widely (Porter–Thomas). The "
                  "1–3 keV group's table is made from six draws of the "
                  "whole group.",
            recipe="""
                import numpy as np
                from advent.checks.day13 import ladder_window
                E, cap, tot = ladder_window(globals(), 1000.0, 1300.0,
                                            np.random.default_rng(1))
                plot(E, {"capture": cap}, logy=True)
            """),
        figs.figure(
            "U-238 capture in the rod above 200 eV",
            "E (eV)", "σ_c (b)",
            [figs.steps(bb, scap, "shielded, your statistics"),
             figs.steps(bb, dil, "infinite dilution, your statistics",
                        dash=True),
             figs.steps(bb, old, "the smooth guess (Days 2–12)", dash=True),
             figs.steps(bb, ce, "ENDF/B-VIII.0, shielded in the lattice")],
            logx=True, logy=True,
            about="Group capture of U-238 in our rod, shielded with Day "
                  f"12's background σ₀ = {s0:.0f} b. The smooth table our "
                  "evaluation carried above 200 eV was a guess, up to "
                  f"{dev_old * 100:.0f} % below ENDF/B-VIII.0. Four average "
                  "parameters and statistics land within "
                  f"{dev * 100:.0f} % of it in every group; part of the "
                  "rest is that ENDF's numbers are shielded the way Day 17 "
                  "will shield ours, with the neighbours' shadow. "
                  "Shielding matters most at the bottom: at 200–450 eV the "
                  f"table cuts the dilute capture by a factor of "
                  f"{dil[-1] / scap[-1]:.1f}. The resonance integral grows "
                  f"from {ri12:.1f} b to {ri:.1f} b.",
            recipe="""
                import numpy as np
                from advent.checks.day13 import (groups, unresolved_group, params,
                                                 cell_backgrounds)
                idx, b = groups()
                s0s, betas = cell_backgrounds()     # Day 12's sigma0, one term
                cap, dil = [], []
                for g in idx:
                    t = unresolved_group(globals(), b[g + 1], b[g])
                    c, f = table_shielding(t["p"], t["sigma_t"], t["sigma_c"],
                                           params()["sigma_p"], s0s, betas)
                    cap.append(c)
                    dil.append(t["dilute"])
                bounds = b[idx[0]:idx[-1] + 2]
                plot(bounds, {"shielded": cap, "infinite dilution": dil},
                     logx=True, logy=True)
            """),
    ]
