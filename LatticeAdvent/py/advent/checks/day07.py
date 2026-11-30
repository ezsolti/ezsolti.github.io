"""Day 7 checks: alpha, xi, landing fractions, elastic matrices, sweep."""

import math

import numpy as np

from ..data import default_cell, load_evaluation
from ..helpers import XI
from ..reference import day01, day04, day06, day07 as ref
from . import close, require, run_all

FUNCS = ["xi", "landing", "elastic_matrix", "slowing_down"]

_BOUNDS = np.array([1e4, 3e3, 1e3, 300.0, 100.0, 30.0, 10.0])


def _grid():
    return np.unique(np.concatenate([np.geomspace(10.0, 1e4, 3001),
                                     _BOUNDS]))


def check_alpha_xi(ns):
    """alpha and xi against the closed forms, including A = 1."""
    for A in (1.0, 0.99917, 15.858, 236.006):
        close(float(ns["alpha"](A)), ref.alpha(A), 1e-12, f"alpha({A})")
        close(float(ns["xi"](A)), ref.xi(A), 1e-10, f"xi({A})")
    require(float(ns["xi"](1.0)) == 1.0, "xi(1) must be exactly 1 "
            "(the limit of alpha ln alpha / (1 - alpha) as alpha -> 0)")


def check_landing(ns):
    """Overlap fractions: a hand value, zero above E, sum 1 over a cover."""
    close(float(ns["landing"](100.0, 0.5, 60.0, 80.0)), 0.4, 1e-12,
          "landing(100 eV, alpha 0.5, 60-80 eV)")
    close(float(ns["landing"](100.0, 0.5, 120.0, 200.0)), 0.0, 1e-12,
          "landing in a group above E")
    edges = [1e3, 99.0, 75.0, 52.0, 40.0, 0.0]
    e = np.array([60.0, 99.0, 100.0])
    tot = sum(np.asarray(ns["landing"](e, 0.4, lo, hi))
              for hi, lo in zip(edges[:-1], edges[1:]))
    close(tot, np.ones(3), 1e-12, "landing summed over groups covering "
          "[alpha E, E]")
    got = np.asarray(ns["landing"](e, 0.0, 50.0, 70.0))
    close(got, ref.landing(e, 0.0, 50.0, 70.0), 1e-12, "landing for A = 1")


def check_matrix_properties(ns):
    """Constant sigma_s: rows sum to sigma_s, nothing goes up, H closed form."""
    e = _grid()
    w = 1 / e
    G = len(_BOUNDS) - 1
    for A in (15.858, 1.0):
        S = np.asarray(ns["elastic_matrix"](e, np.full_like(e, 10.0), w,
                                            _BOUNDS, A))
        require(S.shape == (G, G), f"matrix shape {S.shape}, expected "
                f"({G}, {G})")
        require(np.all(np.tril(S, -1) == 0), "a nucleus at rest cannot "
                "scatter a neutron up: entries below the diagonal must be 0")
        if A > 1:
            # The last group loses what lands below the lowest boundary.
            close(S.sum(axis=1)[:-1], np.full(G - 1, 10.0), 1e-9,
                  f"row sums for A = {A} (= sigma_s)")
    # Hydrogen, 1/E weight, constant sigma: group 0 -> group 3 in closed form
    hi, lo = _BOUNDS[0], _BOUNDS[1]
    dh = _BOUNDS[3] - _BOUNDS[4]
    expect = 10.0 * dh * (1 / lo - 1 / hi) / math.log(hi / lo)
    close(float(S[0, 3]), expect, 1e-4, "H, 10 b, group 0 -> 3 "
          "(sigma dE_h (1/E_lo - 1/E_hi) / ln(E_hi/E_lo))")


def check_matrix_reference(ns):
    """O-16 and U-238 matrices from the evaluation match the reference."""
    from ..pointwise import fine_grid, pointwise
    data = load_evaluation()
    bounds = np.asarray(data["groups"], dtype=float)
    e = fine_grid(data, 300.0)
    w = day04.weight_function(e, 580.0)
    for name in ("O16", "U238"):
        nuc = data["nuclides"][name]
        s = pointwise(nuc, e, 300.0)["elastic"]
        got = np.asarray(ns["elastic_matrix"](e, s, w, bounds, nuc["awr"]))
        close(got, ref.elastic_matrix(e, s, w, bounds, nuc["awr"]), 1e-8,
              f"{name} elastic matrix")


def check_slowing_down(ns):
    """Sweep: reference values and neutron balance (absorbed = born)."""
    rng = np.random.default_rng(7)
    G = 6
    S = np.triu(rng.uniform(0.1, 1.0, (G, G)))
    total = S.sum(axis=1) + rng.uniform(0.05, 0.3, G)
    q = rng.uniform(0, 1, G)
    phi = np.asarray(ns["slowing_down"](S, total, q))
    close(phi, ref.slowing_down(S, total, q), 1e-12, "group fluxes")
    absorbed = float(((total - S.sum(axis=1)) * phi).sum())
    close(absorbed, float(q.sum()), 1e-12, "absorbed = source")


def run(ns):
    from . import missing
    gone = missing(ns, FUNCS)
    if gone:
        return [{"name": "Functions defined", "ok": False,
                 "detail": "missing: " + ", ".join(gone)}]
    return run_all([
        ("alpha and xi", check_alpha_xi),
        ("Landing fractions", check_landing),
        ("Matrix: row sums, no upscatter, hydrogen", check_matrix_properties),
        ("O-16 and U-238 matrices", check_matrix_reference),
        ("Slowing-down sweep and neutron balance", check_slowing_down),
    ], ns)


def adjust_p_for_xi(result, xi_fn):
    """Redo p of a k-meter result with xi from ``xi_fn`` instead of the
    rounded Day 1 values (H 1, O 0.12): p = exp(-c / (xi Sigma_s)), so
    p_new = p_old ** (old / new). Returns (k, factors, new xi Sigma_s,
    old xi Sigma_s)."""
    data = load_evaluation()
    cell = default_cell()
    N = day01.number_densities(cell, data)["water"]
    nucs = data["nuclides"]
    ss = {n: N[n] * nucs[n]["thermal"]["scatter"] for n in N}
    old = sum(ss[n] * XI[n] for n in ss)
    new = sum(ss[n] * float(xi_fn(nucs[n]["awr"])) for n in ss)
    f = dict(result["factors"])
    p_new = f["p"] ** (old / new)
    k = result["k"] * p_new / f["p"]
    f["p"] = p_new
    return k, f, new, old


def kmeter(ns):
    """Day 6's k-inf with p using the reader's xi (the only ingredient of
    today that the four-factor formula takes)."""
    from . import day06 as c6
    from ..reference import day06 as r6
    base = c6.kmeter(vars(r6))
    k, f, new, old = adjust_p_for_xi(base, ns["xi"])
    xo = float(ns["xi"](load_evaluation()["nuclides"]["O16"]["awr"]))
    return {"k": k, "factors": f,
            "note": f"only p moves: your xi for O-16 ({xo:.4f}, Day 1 "
                    f"rounded it to 0.12) makes water's xi*Sigma_s "
                    f"{new:.5f} /cm instead of {old:.5f}, "
                    f"{(1 / base['k'] - 1 / k) * 1e5:+.0f} pcm. The matrices do not "
                    f"enter the four-factor formula; they feed the spectrum "
                    f"from Day 8 on."}


_MEDIUM = {}


def homogeneous_medium(ns):
    """The pin cell smeared into one mixture: group data (infinite
    dilution, Day 4), chi (Day 6), the reader's matrices.

    Returns:
        dict: bounds, total, scatter (mixture, 1/cm), micro (per nuclide
        matrices, b), chi and the reader's flux phi.
    """
    data = load_evaluation()
    cell = default_cell()
    bounds = np.asarray(data["groups"], dtype=float)
    if "lib" not in _MEDIUM:
        lib = day04.infinite_dilution(data, cell["T_fuel"], cell["T_water"])
        _MEDIUM["lib"] = lib
    lib = _MEDIUM["lib"]
    e = lib["energy"]
    w = day04.weight_function(e, cell["T_water"])
    from ..pointwise import pointwise
    N = day01.number_densities(cell, data)
    V = day01.cell_volumes(cell)
    vc = V["fuel"] + V["water"]
    mix = {}
    for reg in ("fuel", "water"):
        for n, d in N[reg].items():
            mix[n] = mix.get(n, 0.0) + d * V[reg] / vc
    G = len(bounds) - 1
    total = np.zeros(G)
    S = np.zeros((G, G))
    micro = {}
    for n, d in mix.items():
        nuc = data["nuclides"][n]
        total += d * lib[n]["total"]
        xs = pointwise(nuc, e, cell["T_fuel"])
        # Inelastic is lumped with elastic (kinematics of a nucleus at rest)
        # until it gets its own treatment.
        s = xs["elastic"] + xs["inelastic"]
        micro[n] = np.asarray(ns["elastic_matrix"](e, s, w, bounds,
                                                   nuc["awr"]))
        S += d * micro[n]
    chi = day06.chi_groups(bounds, data["watt"]["a"], data["watt"]["b"])
    phi = np.asarray(ns["slowing_down"](S, total, chi))
    return {"bounds": bounds, "total": total, "scatter": S, "micro": micro,
            "chi": chi, "phi": phi}


def figures(ns):
    """Where one collision sends a neutron, the H, O and U-238 matrices as
    heatmaps, and the spectrum of the smeared cell."""
    from .. import figs
    data = load_evaluation()
    nucs = data["nuclides"]
    u = np.linspace(0.0, 1.0, 2001)                  # E'/E
    land = []
    for name in ("H1", "O16", "U238"):
        a = float(ns["alpha"](nucs[name]["awr"]))
        dens = np.where(u >= a, 1.0 / (1.0 - a), 0.0)
        land.append(figs.line(u, dens, f"{name} (ξ = "
                              f"{float(ns['xi'](nucs[name]['awr'])):.4f})"))
    med = homogeneous_medium(ns)
    bounds, phi = med["bounds"], med["phi"]
    du = np.log(bounds[:-1] / bounds[1:])
    G = len(bounds) - 1
    def _a(n):
        a = float(ns["alpha"](nucs[n]["awr"]))
        return "α ≈ 0" if a < 1e-4 else f"α = {a:.3f}"
    mats = [figs.figure(f"{n}: σ(g→h) of nuclei at rest, {G} groups "
                        f"({_a(n)})",
                        "to group h", "from group g",
                        [figs.heatmap(med["micro"][n], n, unit="b")],
                        about=f"Your `elastic_matrix` for {n}: row $g$ is "
                              "where a neutron scattered in group $g$ "
                              "lands. Nuclei at rest never give energy, so "
                              "everything sits on or right of the "
                              "diagonal; the lighter the nucleus, the "
                              "further right it reaches.",
                        recipe=f"""
                            E = fine_grid(data, 900.0)
                            w = weight_function(E, 580.0)        # in-group weight
                            nuc = data["nuclides"]["{n}"]
                            xs = pointwise(nuc, E, 900.0)
                            sigma_s = xs["elastic"] + xs["inelastic"]
                            M = elastic_matrix(E, sigma_s, w, data["groups"], nuc["awr"])
                            plot(None, {{"{n}": M}})               # a matrix draws as a heatmap
                        """)
            for n in ("H1", "O16", "U238")]
    return [
        figs.figure("One collision: where E′ lands (uniform on [αE, E])",
                    "E′/E", "probability density", land,
                    ylim=[0, 5],
                    about="After one elastic collision with a nucleus at "
                          "rest, $E'$ is uniform between $\\alpha E$ and "
                          "$E$, with your `alpha` for each nucleus. Hydrogen "
                          "($\\alpha = 0$) can take everything; U-238 "
                          "takes less than 2 %.",
                    recipe="""
                        import numpy as np
                        r = np.linspace(0.0, 1.0, 2001)            # E'/E
                        curves = {}
                        for n in ("H1", "O16", "U238"):
                            a = alpha(data["nuclides"][n]["awr"])
                            curves[n] = np.where(r >= a, 1.0 / (1.0 - a), 0.0)
                        plot(r, curves, ylim=[0, 5])
                    """),
        *mats,
        figs.figure("The pin cell smeared into one mixture: flux per unit "
                    "lethargy (fission source, nuclei at rest)", "E (eV)",
                    "φ / Δu", [figs.steps(bounds, phi / du, "your sweep")],
                    logx=True, logy=True,
                    about="Fuel and water smeared into one mixture "
                          "(volume-weighted number densities), Day 4's "
                          "group totals, Day 6's $\\chi$ as the source, "
                          "your matrices and your `slowing_down` sweep. "
                          "Per unit lethargy the flux falls slowly through "
                          "the slowing-down range, stepping down at the "
                          "U-238 resonances. There is no thermal peak: "
                          "nuclei at rest only take energy, so nothing "
                          "brings neutrons back up (Day 8 fixes that).",
                    recipe="""
                        import numpy as np
                        from advent.checks.day07 import homogeneous_medium
                        # builds the mixture and calls YOUR elastic_matrix
                        # and slowing_down (see its docstring)
                        med = homogeneous_medium({"elastic_matrix": elastic_matrix,
                                                  "slowing_down": slowing_down})
                        b = med["bounds"]
                        du = np.log(b[:-1] / b[1:])
                        plot(b, {"your sweep": med["phi"] / du},
                             logx=True, logy=True)
                    """),
    ]
