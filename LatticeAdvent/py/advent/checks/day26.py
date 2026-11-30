"""Bonus day checks: probability tables from moments (Ribon).

The data are Day 13's: the sampled ladders of U-238 at 900 K in the
statistical groups, made with the reference functions, so that every
table here is built from the same points as Day 13's binned tables.
"""

import numpy as np

from ..reference import day13 as r13
from ..reference import day26 as ref
from . import close, require, run_all
from . import day13 as c13

FUNCS = ["moments", "moment_table", "partial_table"]
#: Orders compared in the figures and checked against the pointwise data.
ORDERS = (2, 4, 6, 8)
#: Day 13's binned tables, for comparison.
N_BINS = c13.N_BANDS
_CACHE = {}


def group_data(g=None):
    """(total, capture, weight, e1, e2) of Day 13's sampled ladders in one
    statistical group (default: the lowest, 200-450 eV), cached."""
    idx, b = c13.groups()
    g = idx[-1] if g is None else g
    if g not in _CACHE:
        st, sc, w, _ = c13.group_points(vars(r13), b[g + 1], b[g])
        _CACHE[g] = (st, sc, w, b[g + 1], b[g])
    return _CACHE[g]


def tables(ns, st, sc, w, n_bands):
    """Ribon's N-band table of total and capture from the points:
    (p, sigma_t, sigma_c), with the reader's functions in ns."""
    I = 1 - n_bands
    p, sig = ns["moment_table"](ns["moments"](st, w, range(I, I + 2 * n_bands)),
                                n_bands, I)
    p, sig = np.asarray(p, float), np.asarray(sig, float)
    m0 = -(n_bands // 2)
    mc = ns["moments"](st, w, range(m0, m0 + n_bands), sc)
    return p, sig, np.asarray(ns["partial_table"](p, sig, mc), float)


def pointwise_capture(st, sc, w, sigma0s, betas, sigma_p):
    """Shielded capture and flux straight from the points, with the same
    narrow-resonance flux as table_shielding: the exact answer a table
    should reproduce."""
    phi = sum(b * (sigma_p + s) / (st + s) for s, b in zip(sigma0s, betas))
    return float(np.sum(w * sc * phi) / np.sum(w * phi)), \
        float(np.sum(w * phi) / np.sum(w))


# ---------------------------------------------------------------- checks

#: Three "cross section values" with their probabilities: a table of three
#: bands must find them again from their six moments.
_P3 = np.array([0.6, 0.3, 0.1])
_S3 = np.array([12.0, 40.0, 400.0])
_C3 = np.array([0.1, 10.0, 300.0])


def check_moments(ns):
    rng = np.random.default_rng(4)
    st = 11.0 + rng.exponential(50.0, 400)
    sc = 0.8 * (st - 11.0)
    w = 1.0 / np.linspace(200.0, 450.0, 400)
    orders = range(-3, 4)
    got = np.asarray(ns["moments"](st, w, orders), float)
    close(got, ref.moments(st, w, orders), 1e-12, "moments of sigma_t")
    close(float(got[3]), 1.0, 1e-12, "M_0 = 1: the weights are normalised")
    got = np.asarray(ns["moments"](st, w, orders, sc), float)
    close(got, ref.moments(st, w, orders, sc), 1e-12,
          "mixed moments <sigma_c sigma_t^n>")


def check_three_bands(ns):
    m = ref.moments(_S3, _P3, range(-2, 4))
    p, s = (np.asarray(v, float) for v in ns["moment_table"](m, 3, -2))
    require(p.shape == (3,), f"{p.shape} probabilities, expected 3")
    order = np.argsort(s)
    close(s[order], _S3, 1e-8, "three bands from six moments: the values")
    close(p[order], _P3, 1e-8, "three bands from six moments: probabilities")
    mc = ref.moments(_S3, _P3, range(-1, 2), _C3)
    c = np.asarray(ns["partial_table"](p, s, mc), float)
    close(c[order], _C3, 1e-8, "capture of the three bands from three "
          "mixed moments")
    # two bands cannot hold three values, but they keep four moments
    m = ref.moments(_S3, _P3, range(-1, 3))
    p, s = (np.asarray(v, float) for v in ns["moment_table"](m, 2, -1))
    close(np.array([np.sum(p * s ** n) for n in range(-1, 3)]), m, 1e-10,
          "two bands keep the moments -1 ... 2")
    require(np.all(p > 0) and s.min() > 12.0 and s.max() < 400.0,
            f"two bands {s} with p {p}: positive, inside the data")


def check_group(ns):
    st, sc, w, e1, e2 = group_data()
    # The moment problem gets ill-conditioned fast: with sigma_t from 11 b
    # to 3 kb, M_8 / M_-7 is 3e31. Double precision keeps 8 bands to
    # about 1e-4.
    for N, tol in ((1, 1e-9), (3, 1e-8), (5, 1e-6), (8, 1e-3)):
        I = 1 - N
        orders = range(I, I + 2 * N)
        p, s, c = tables(ns, st, sc, w, N)
        pr, sr = ref.moment_table(ref.moments(st, w, orders), N, I)
        require(p.shape == (N,), f"N = {N}: {len(p)} bands")
        close(np.sort(s), sr, 1e-6, f"N = {N}: band cross sections")
        close(float(p.sum()), 1.0, 1e-9, f"N = {N}: probabilities sum to 1")
        require(np.all(p > 0) and np.all(c > 0),
                f"N = {N}: every probability and band capture positive")
        require(s.min() >= st.min() * 0.999 and s.max() <= st.max() * 1.001,
                f"N = {N}: bands {s.min():.1f} ... {s.max():.0f} b outside "
                f"the data, {st.min():.1f} ... {st.max():.0f} b")
        mom = ref.moments(st, w, orders)
        close(np.array([np.sum(p * s ** n) for n in orders]), mom, tol,
              f"N = {N}: the table keeps the moments {I} ... {N}")


def check_limits(ns):
    st, sc, w, _, _ = group_data()
    sp = c13.params()["sigma_p"]
    p, s, c = tables(ns, st, sc, w, 4)
    for s0, what in ((1e-6, "no background (σ₀ → 0)"),
                     (1e9, "infinite dilution")):
        got = r13.table_shielding(p, s, c, sp, [s0], [1.0])[0]
        exact = pointwise_capture(st, sc, w, [s0], [1.0], sp)[0]
        close(got, exact, 1e-6, f"4 bands, {what}: capture exactly as the "
              "points give it")
    p, s, c = tables(ns, st, sc, w, 8)
    for s0 in np.geomspace(1.0, 1e4, 9):
        got = r13.table_shielding(p, s, c, sp, [s0], [1.0])[0]
        exact = pointwise_capture(st, sc, w, [s0], [1.0], sp)[0]
        close(got, exact, 1e-3, f"8 bands at σ₀ = {s0:.3g} b")


def run(ns):
    from . import missing
    gone = missing(ns, FUNCS)
    if gone:
        return [{"name": "Functions defined", "ok": False,
                 "detail": "missing: " + ", ".join(gone)}]
    return run_all([
        ("Moments", check_moments),
        ("Three bands from six moments", check_three_bands),
        ("Tables of the 200–450 eV group", check_group),
        ("Exact at both ends, close in between", check_limits),
    ], ns)


def kmeter(ns):
    """A bonus day: the tables stay out of the calendar's k."""
    return None


# ---------------------------------------------------------------- figures

def rod_comparison(ns):
    """Capture x flux of U-238 in the rod (Day 17's two terms) per
    statistical group: pointwise, Day 13's bins and the moment tables.
    Returns (idx, bounds, exact, {name: values}), cached per ns."""
    key = ("rod", id(ns))
    if key not in _CACHE:
        idx, b = c13.groups()
        s0s, betas = c13.rod_backgrounds()
        sp = c13.params()["sigma_p"]
        exact, out = [], {"bins": []}
        out.update({N: [] for N in ORDERS})
        for g in idx:
            st, sc, w, _, _ = group_data(g)
            c, f = pointwise_capture(st, sc, w, s0s, betas, sp)
            exact.append(c * f)
            c, f = r13.table_shielding(*r13.probability_table(st, sc, w,
                                                              N_BINS),
                                       sp, s0s, betas)
            out["bins"].append(c * f)
            for N in ORDERS:
                c, f = r13.table_shielding(*tables(ns, st, sc, w, N), sp,
                                           s0s, betas)
                out[N].append(c * f)
        _CACHE[key] = (idx, b, np.array(exact),
                       {k: np.array(v) for k, v in out.items()})
    return _CACHE[key]


def figures(ns):
    from .. import figs
    st, sc, w, e1, e2 = group_data()
    sp = c13.params()["sigma_p"]
    s0 = np.geomspace(0.1, 1e5, 61)
    exact = np.array([pointwise_capture(st, sc, w, [x], [1.0], sp)[0]
                      for x in s0])
    binned = r13.probability_table(st, sc, w, N_BINS)

    def err(tab):
        got = np.array([r13.table_shielding(*tab, sp, [x], [1.0])[0]
                        for x in s0])
        return np.abs(got / exact - 1.0) * 100.0

    tabs = {N: tables(ns, st, sc, w, N) for N in ORDERS}
    lines = [figs.line(s0, np.maximum(err(binned), 1e-6),
                       f"Day 13: {len(binned[0])} bins")]
    lines += [figs.line(s0, np.maximum(err(tabs[N]), 1e-6),
                        f"moments, {N} bands", dash=True) for N in ORDERS]
    e_bin = err(binned)
    e8 = err(tabs[8])
    # at the rod's main background term (Day 17)
    s_rod = c13.rod_backgrounds()[0][0]
    ex_rod = pointwise_capture(st, sc, w, [s_rod], [1.0], sp)[0]
    at_rod = {k: abs(r13.table_shielding(*t, sp, [s_rod], [1.0])[0] / ex_rod
                     - 1.0) * 100.0
              for k, t in (("bins", binned), (8, tabs[8]))}
    idx, b, ex, rc = rod_comparison(ns)
    lo, hi = idx[0], idx[-1] + 1
    bb = b[lo:hi + 1]
    du = np.log(b[lo:hi] / b[lo + 1:hi + 1])
    ri = {k: float(np.sum(v * du)) for k, v in rc.items()}
    ri_ex = float(np.sum(ex * du))
    p8, s8, _ = tabs[8]
    return [
        figs.figure(
            f"Shielded capture against the points, {e1:.0f}–{e2:.0f} eV",
            "σ₀ (b)", "|error| (%)", lines, logx=True, logy=True,
            about="One background term, σ₀ from 0.1 b to 100 kb, in the "
                  "group with the strongest resonances. The error of each "
                  "table is measured against the pointwise ladders the "
                  "table was made from. Day 13's bins are averages, so they "
                  f"are off most at small σ₀ ({e_bin[0]:.1f} % at 0.1 b) "
                  "and exact only at infinite dilution. A moment table is "
                  "exact at both ends by construction: the negative "
                  "moments hold σ₀ → 0, the positive ones σ₀ → ∞. In "
                  "between, its error falls with every pair of moments "
                  "added; it is largest around σ₀ = "
                  f"{s0[np.argmax(e8)]:.0f} b, where neither end's "
                  "expansion holds. Eight bands stay below "
                  f"{e8.max():.2f} % everywhere. At the rod's background, "
                  f"σ₀ = {s_rod:.0f} b, the bins are off by "
                  f"{at_rod['bins']:.2f} %, eight bands by "
                  f"{at_rod[8]:.3f} %.",
            recipe="""
                import numpy as np
                from advent.checks.day13 import groups, group_points, params
                from advent.checks.day26 import tables
                from advent.reference import day13
                idx, b = groups()
                g = idx[-1]                                   # 200-450 eV
                st, sc, w, _ = group_points(vars(day13), b[g + 1], b[g])
                sp = params()["sigma_p"]
                s0 = np.geomspace(0.1, 1e5, 61)
                def exact(x):
                    phi = (sp + x) / (st + x)
                    return np.sum(w * sc * phi) / np.sum(w * phi)
                curves = {}
                for N in (2, 4, 6, 8):
                    tab = tables(globals(), st, sc, w, N)
                    curves[f"moments, {N} bands"] = [
                        max(abs(table_shielding(*tab, sp, [x], [1.0])[0] / exact(x) - 1)
                            * 100, 1e-6) for x in s0]
                plot(s0, curves, logx=True, logy=True)
            """),
        figs.figure(
            f"Where the bands sit, {e1:.0f}–{e2:.0f} eV",
            "σ_t (b)", "p", [
                figs.dots(binned[1], binned[0],
                          f"Day 13: {len(binned[0])} bins"),
                figs.dots(s8, p8, "moments, 8 bands")],
            logx=True, logy=True,
            about="Day 13 spaces its bins evenly in ln σ_t and lets the "
                  "probabilities fall where they may: most of the weight "
                  "sits in the first bins, between the resonances. The "
                  "moment table chooses the band cross sections itself, as "
                  "the nodes of a Gauss quadrature; the lowest band "
                  f"carries p = {p8[0]:.2f}, the highest p = {p8[-1]:.1e} "
                  f"at {s8[-1]:.0f} b, a resonance peak.",
            recipe="""
                from advent.checks.day13 import groups, group_points
                from advent.checks.day26 import tables
                from advent.reference import day13
                idx, b = groups()
                st, sc, w, _ = group_points(vars(day13), b[idx[-1] + 1], b[idx[-1]])
                p, s, c = tables(globals(), st, sc, w, 8)
                pb, sb, cb = probability_table(st, sc, w, 20)
                plot(s, {"moments, 8 bands": p}, logx=True, logy=True)
            """),
        figs.figure(
            "U-238 capture in the rod, table over points",
            "E (eV)", "error (%)",
            [figs.steps(bb, (rc["bins"] / ex - 1) * 100,
                        f"Day 13: {N_BINS} bins")]
            + [figs.steps(bb, (rc[N] / ex - 1) * 100,
                          f"moments, {N} bands", dash=True)
               for N in ORDERS[1:]],
            logx=True,
            about="The rod's two background terms from Day 17, in every "
                  "statistical group: capture times group flux from each "
                  "table, over the same from the points. Two bands miss by "
                  f"up to {abs(rc[2] / ex - 1).max() * 100:.0f} % (left "
                  "out). Summed over the groups (capture × flux × Δu) "
                  f"the points give {ri_ex:.3f} b of resonance integral, "
                  f"Day 13's bins {ri['bins']:.3f} b, and 4, 6 and 8 "
                  f"moment bands {ri[4]:.3f}, {ri[6]:.3f} and "
                  f"{ri[8]:.3f} b. Swapping the bins for 8 moment bands "
                  f"would change I_eff by {ri[8] - ri['bins']:+.3f} b out "
                  "of 22, below 10 pcm in k. That is why the calendar "
                  "keeps Day 13's tables.",
            recipe="""
                from advent.checks.day26 import rod_comparison
                idx, b, exact, by = rod_comparison(globals())
                bounds = b[idx[0]:idx[-1] + 2]
                plot(bounds, {"Day 13: 20 bins": (by["bins"] / exact - 1) * 100,
                              "moments, 8 bands": (by[8] / exact - 1) * 100},
                     logx=True)
            """),
    ]
