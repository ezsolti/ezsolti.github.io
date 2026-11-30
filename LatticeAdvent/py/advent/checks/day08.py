"""Day 8 checks: Maxwellian, free-gas cross section and kernel, thermal matrix."""

import math

import numpy as np

from ..data import K_BOLTZMANN, default_cell, load_evaluation
from ..reference import day04, day06, day07, day08 as ref
from . import close, require, run_all

FUNCS = ["free_gas_xs", "free_gas_kernel"]

#: Thermal cutoff: below it the water nuclei move; above it Day 7 applies.
E_THERMAL = 4.0
#: Few-group split for the k-meter's thermal constants (as OpenMC's factors).
E_CUT = 0.625
_A = {"H1": 0.99917, "O16": 15.858}


def check_maxwellian(ns):
    """Normalised, peaks at kT, matches the formula."""
    t = 580.0
    kt = K_BOLTZMANN * t
    e = np.geomspace(1e-6, 2.0, 40001)
    m = np.asarray(ns["maxwellian"](e, t))
    close(float(np.sum(0.5 * (m[1:] + m[:-1]) * np.diff(e))), 1.0, 1e-6,
          "int M dE")
    close(float(e[np.argmax(m)]), kt, 1e-3, "peak of M(E) (at kT)")
    close(m[::500], ref.maxwellian(e[::500], t), 1e-12, "M(E)")


def check_free_gas_xs(ns):
    """Closed form; tends to sigma_free at high E; 1/v at low E."""
    t = 580.0
    e = np.array([1e-4, 0.01, 0.0253, 0.1, 1.0, 4.0])
    for A, sf in ((_A["H1"], 20.4), (_A["O16"], 3.76)):
        got = np.asarray(ns["free_gas_xs"](e, t, A, sf))
        close(got, ref.free_gas_xs(e, t, A, sf), 1e-10,
              f"free-gas sigma_s, A = {A}")
    hi = float(ns["free_gas_xs"](10.0, t, _A["O16"], 3.76))
    close(hi, 3.76, 2e-3, "O-16 free gas at 10 eV -> sigma_free")
    lo = np.asarray(ns["free_gas_xs"](np.array([1e-6, 4e-6]), t, 1.0, 20.4))
    close(float(lo[0] / lo[1]), 2.0, 1e-3, "H at 1 and 4 micro-eV: "
          "sigma_s ~ 1/v (ratio 2)")


def check_kernel(ns):
    """Kernel values (down and up, A = 1 and 16), and the A = 1 shape."""
    t = 580.0
    e = np.array([0.01, 0.05, 0.05, 0.3, 2.0, 0.02])
    ep = np.array([0.005, 0.02, 0.2, 0.31, 1.5, 0.5])
    for A, sf in ((_A["H1"], 20.4), (_A["O16"], 3.76)):
        got = np.asarray(ns["free_gas_kernel"](e, ep, t, A, sf))
        close(got, ref.free_gas_kernel(e, ep, t, A, sf), 1e-7,
              f"sigma(E -> E'), A = {A}")
    kt = K_BOLTZMANN * t
    got = float(ns["free_gas_kernel"](0.2, 0.05, t, 1.0, 20.4))
    close(got, 20.4 / 0.2 * math.erf(math.sqrt(0.05 / kt)), 1e-9,
          "A = 1, down: sigma_free/E erf(sqrt(E'/kT))")


def check_integral_and_balance(ns):
    """Your kernel integrates to your sigma_s and obeys detailed balance."""
    t = 580.0
    ep = np.geomspace(1e-8, 40.0, 200001)
    for A, sf in ((1.0, 20.4), (_A["O16"], 3.76)):
        for e in (0.01, 0.1, 1.0):
            k = np.asarray(ns["free_gas_kernel"](e, ep, t, A, sf))
            tot = float(np.sum(0.5 * (k[1:] + k[:-1]) * np.diff(ep)))
            close(tot, float(ns["free_gas_xs"](e, t, A, sf)), 1e-5,
                  f"int sigma({e} eV -> E') dE' vs sigma_s, A = {A:g}")
        e, e2 = 0.03, 0.11
        m = ns["maxwellian"]
        a = float(m(e, t)) * float(ns["free_gas_kernel"](e, e2, t, A, sf))
        b = float(m(e2, t)) * float(ns["free_gas_kernel"](e2, e, t, A, sf))
        close(a, b, 1e-9, f"detailed balance M(E) s(E->E') = "
              f"M(E') s(E'->E), A = {A:g}")


def _group_maxwellian(b, t):
    """int_g M dE exactly: -(1 + x) exp(-x) between the group's x = E/kT."""
    kt = K_BOLTZMANN * t

    def F(e):
        return -(1.0 + e / kt) * np.exp(-e / kt)
    return np.array([F(hi) - F(lo) for hi, lo in zip(b[:-1], b[1:])])


def check_matrix(ns):
    """Group matrix: reference values and detailed balance in groups."""
    t = 580.0
    b = np.array([1.0, 0.3, 0.1, 0.03, 0.01])
    S = np.asarray(ns["thermal_matrix"](b, t, 1.0, 20.4))
    require(S.shape == (4, 4), f"matrix shape {S.shape}, expected (4, 4)")
    close(S, ref.thermal_matrix(b, t, 1.0, 20.4), 1e-6, "H matrix")
    # the matrix's own group Maxwellians are trapezoidal sums, so the
    # exact ones balance the flows only to ~1e-3
    flow = _group_maxwellian(b, t)[:, None] * S
    require(np.max(np.abs(flow - flow.T)) < 2e-3 * flow.max(),
            "M_g S[g, h] = M_h S[h, g] is off by "
            f"{np.max(np.abs(flow - flow.T)) / flow.max():.1e} of the "
            "largest flow")
    require(S[3, 0] > 0, "no upscatter: a moving gas must send some "
            "neutrons from the lowest group to the highest")
    lib_w = library_weight(t)
    b = np.array([4.0, 1.0, 0.3, 0.1, 0.03, 0.01])
    for A, sf in ((1.0, 20.4), (_A["O16"], 3.76)):
        S = np.asarray(ns["thermal_matrix"](b, t, A, sf, weight=lib_w))
        close(S, ref.thermal_matrix(b, t, A, sf, weight=lib_w), 1e-6,
              f"A = {A:g} matrix with the library weight (Maxwellian "
              "joined to 1/E)")


_CONV = {}


def check_converged(ns):
    """With the linearized grid the matrix is within 0.3 % of a converged
    one (48 points per group, 0.3 %); 16 fixed points miss by 10 %."""
    t = 580.0
    lib_w = library_weight(t)
    b = np.array([4.0, 1.0, 0.3, 0.1, 0.03, 0.01])
    A, sf = _A["O16"], 3.76
    S = np.asarray(ns["thermal_matrix"](b, t, A, sf, weight=lib_w))
    if "conv" not in _CONV:                     # once per session
        _CONV["conv"] = ref.thermal_matrix(b, t, A, sf, weight=lib_w,
                                           n_sub=48, tol=3e-3)
    conv = _CONV["conv"]
    err = np.max(np.abs(S - conv) / conv.max(axis=1, keepdims=True))
    require(err < 3e-3, f"O-16 matrix off by {err:.1%} of a row's largest "
            "element: refine the points with linearize (Step 4)")


def library_weight(T):
    """Day 4's weight function at T as a function of E: the in-group
    spectrum a library uses for its thermal matrices."""
    return lambda e: day04.weight_function(e, T)


def cell_matrices(ns):
    """The reader's thermal matrices of H-1 and O-16 on the library's
    thermal groups, weighted like a library (Day 4's weight function)."""
    L = _library()
    data, bounds = L["data"], L["bounds"]
    T = L["cell"]["T_water"]
    th = int(np.argmin(np.abs(bounds - E_THERMAL)))
    return {n: np.asarray(ns["thermal_matrix"](
        bounds[th:], T, data["nuclides"][n]["awr"],
        data["nuclides"][n]["thermal"]["scatter"],
        weight=library_weight(T))) for n in ("H1", "O16")}


def run(ns):
    from . import missing
    gone = missing(ns, FUNCS)
    if gone:
        return [{"name": "Functions defined", "ok": False,
                 "detail": "missing: " + ", ".join(gone)}]
    return run_all([
        ("Maxwellian", check_maxwellian),
        ("Free-gas cross section", check_free_gas_xs),
        ("Free-gas kernel", check_kernel),
        ("Kernel integrates to sigma_s; detailed balance",
         check_integral_and_balance),
        ("Thermal group matrix", check_matrix),
        ("Linearized points: matrix converged", check_converged),
    ], ns)


# ------------------------------------------------------------------ medium

_LIB = {}


def _library():
    """Day 4 infinite-dilution groups and Day 7 at-rest matrices of every
    nuclide (reference), computed once."""
    if not _LIB:
        from ..pointwise import pointwise
        data = load_evaluation()
        cell = default_cell()
        bounds = np.asarray(data["groups"], dtype=float)
        lib = day04.infinite_dilution(data, cell["T_fuel"], cell["T_water"])
        e = lib["energy"]
        w = day04.weight_function(e, cell["T_water"])
        rest = {}
        for n, nuc in data["nuclides"].items():
            xs = pointwise(nuc, e, cell["T_fuel"])
            rest[n] = day07.elastic_matrix(e, xs["elastic"] + xs["inelastic"],
                                           w, bounds, nuc["awr"])
        _LIB.update(data=data, cell=cell, bounds=bounds, lib=lib, rest=rest)
    return _LIB


def mixture():
    """Number densities of the pin cell smeared over its area."""
    data, cell = _library()["data"], _library()["cell"]
    from ..reference import day01
    N = day01.number_densities(cell, data)
    V = day01.cell_volumes(cell)
    vc = V["fuel"] + V["water"]
    mix = {}
    for reg in ("fuel", "water"):
        for n, d in N[reg].items():
            mix[n] = mix.get(n, 0.0) + d * V[reg] / vc
    return mix


def medium_flux(thermal_matrices=None):
    """Group flux of the smeared cell with a fission source.

    Above E_THERMAL, and for the uranium isotopes everywhere, the Day 7
    matrices of nuclei at rest; below it, ``thermal_matrices`` {nuclide:
    matrix on the thermal groups} for H-1 and O-16 (None: at rest
    everywhere). The total cross section of a thermal group is absorption
    plus the row sum of its scattering, so every neutron is accounted for.
    The system has upscatter, so it is solved directly.

    Returns:
        dict: bounds, flux, scatter (mixture, from -> to), absorption.
    """
    L = _library()
    data, bounds, lib, rest = L["data"], L["bounds"], L["lib"], L["rest"]
    mix = mixture()
    G = len(bounds) - 1
    th = int(np.argmin(np.abs(bounds - E_THERMAL)))   # first thermal group
    S = np.zeros((G, G))
    absorb = np.zeros(G)
    for n, d in mix.items():
        m = rest[n].copy()
        if thermal_matrices and n in thermal_matrices:
            m[th:, :] = 0.0
            m[th:, th:] = thermal_matrices[n]
        S += d * m
        absorb += d * (lib[n]["capture"] + lib[n]["fission"])
    total = absorb + S.sum(axis=1)
    chi = day06.chi_groups(bounds, data["watt"]["a"], data["watt"]["b"])
    phi = np.linalg.solve(np.diag(total) - S.T, chi)
    return {"bounds": bounds, "flux": phi, "scatter": S, "absorption": absorb,
            "first_thermal": th}


def thermal_data(phi):
    """The evaluation with each nuclide's "thermal" capture and fission
    replaced by averages over the groups below E_CUT weighted with ``phi``
    (instead of the 2200 m/s values Day 1 started from)."""
    L = _library()
    data, bounds, lib = L["data"], L["bounds"], L["lib"]
    low = bounds[1:] < E_CUT * 1.0001
    out = dict(data, nuclides={})
    for n, nuc in data["nuclides"].items():
        th = dict(nuc["thermal"])
        for r in ("capture", "fission"):
            th[r] = float((lib[n][r] * phi)[low].sum() / phi[low].sum())
        out["nuclides"][n] = dict(nuc, thermal=th)
    return out


def kmeter(ns):
    """Four-factor k with thermal cross sections averaged over the free-gas
    spectrum of the smeared cell (your thermal matrices for H and O)."""
    from . import day06 as c6
    from .day07 import adjust_p_for_xi
    L = _library()
    data, bounds = L["data"], L["bounds"]
    med = medium_flux(cell_matrices(ns))
    chi = day06.chi_groups(bounds, data["watt"]["a"], data["watt"]["b"])
    base = c6.k_four_factor(thermal_data(med["flux"]), chi)
    k, f, _, _ = adjust_p_for_xi(base, day07.xi)
    u5 = thermal_data(med["flux"])["nuclides"]["U235"]["thermal"]
    return {"k": k, "factors": f,
            "note": f"thermal sigma averaged over your free-gas spectrum "
                    f"(U-235 fission {u5['fission']:.0f} b instead of "
                    f"{data['nuclides']['U235']['thermal']['fission']:.0f} b "
                    f"at 2200 m/s)"}


def figures(ns):
    """Kernels, sigma_s(E), the smeared-cell spectrum at rest vs free gas,
    and the cell's scattering matrix with its upscatter block."""
    from .. import figs
    L = _library()
    data, bounds = L["data"], L["bounds"]
    T = L["cell"]["T_water"]
    e_in = 0.1
    ep = np.linspace(1e-4, 0.4, 1200)
    rest = np.where(ep < e_in, 20.4 / e_in, np.nan)
    kern = [figs.line(ep, np.asarray(ns["free_gas_kernel"](e_in, ep, T, 1.0,
                                                           20.4)),
                      f"H, free gas {T:g} K"),
            figs.line(ep, rest, "H at rest (Day 7)", dash=True),
            figs.line(ep, 5 * np.asarray(ns["free_gas_kernel"](
                e_in, ep, T, _A["O16"], 3.76)), "O, free gas (×5)")]
    e = np.geomspace(1e-4, 10.0, 600)
    sig = [figs.line(e, np.asarray(ns["free_gas_xs"](e, t, 1.0, 20.4)),
                     f"H free gas {t:g} K") for t in (300.0, 580.0)]
    sig.append(figs.line(e, np.full_like(e, 20.4), "H at rest", dash=True))
    th = int(np.argmin(np.abs(bounds - E_THERMAL)))
    mats = cell_matrices(ns)
    du = np.log(bounds[:-1] / bounds[1:])
    cellmed = medium_flux(mats)
    free = cellmed["flux"] / du
    still = medium_flux(None)["flux"] / du
    kt = K_BOLTZMANN * T
    em = np.geomspace(1e-4, 1.0, 400)
    mw = em * ref.maxwellian(em, T)
    scale = free[th:].max() / mw.max()
    return [
        figs.figure(f"Where a {e_in} eV neutron goes: σ(E→E′)", "E′ (eV)",
                    "σ(E→E′) (b/eV)", kern,
                    about="Your `free_gas_kernel` for a 0.1 eV neutron on "
                          "hydrogen ($A = 1$, 20.4 b) and oxygen at 580 K. "
                          "At rest (Day 7) it could only lose energy, "
                          "uniformly; on moving protons it can also gain "
                          "some, up to several $kT$. Oxygen, 16 times "
                          "heavier, keeps the neutron close to 0.1 eV.",
                    recipe="""
                        import numpy as np
                        Ep = np.linspace(1e-4, 0.4, 1200)          # outgoing energies
                        A_O = data["nuclides"]["O16"]["awr"]
                        plot(Ep, {"H, free gas": free_gas_kernel(0.1, Ep, 580.0, 1.0, 20.4),
                                  "H at rest": np.where(Ep < 0.1, 20.4 / 0.1, np.nan),
                                  "O, free gas (×5)": 5 * free_gas_kernel(0.1, Ep, 580.0, A_O, 3.76)})
                    """),
        figs.figure("Scattering on moving nuclei: σs grows like 1/v at "
                    "low E", "E (eV)", "σs (b)", sig, logx=True, logy=True,
                    about="Your `free_gas_xs` for hydrogen at 300 and "
                          "580 K. A slow neutron meets more protons per "
                          "second because they move, so $\\sigma_s$ grows "
                          "like $1/v$ below $kT$; above about 1 eV it is "
                          "the 20.4 b of a proton at rest.",
                    recipe="""
                        import numpy as np
                        E = np.geomspace(1e-4, 10.0, 600)
                        plot(E, {"300 K": free_gas_xs(E, 300.0, 1.0, 20.4),
                                 "580 K": free_gas_xs(E, 580.0, 1.0, 20.4),
                                 "at rest": 20.4 + 0 * E}, logx=True, logy=True)
                    """),
        figs.figure("The smeared cell: nuclei at rest vs a free gas",
                    "E (eV)", "φ / Δu",
                    [figs.steps(bounds, still, "at rest (Day 7)"),
                     figs.steps(bounds, free, "free gas (your matrices)"),
                     figs.line(em, scale * mw, f"Maxwellian {T:g} K "
                               f"(kT = {kt * 1e3:.0f} meV)", dash=True)],
                    logx=True, logy=True, xlim=[1e-3, 10.0],
                    ylim=[3e-3, 3.0],
                    about="Day 7's smeared cell solved twice: with nuclei "
                          "at rest everywhere, and with your "
                          "`thermal_matrix` for H-1 and O-16 below "
                          f"{E_THERMAL:g} eV (weighted with Day 4's "
                          "weight inside each group). Upscatter builds a "
                          "thermal peak, close to a Maxwellian but shifted "
                          "up a little by absorption.",
                    recipe="""
                        import numpy as np
                        from advent.checks.day08 import cell_matrices, medium_flux
                        # cell_matrices calls YOUR thermal_matrix for H-1 and O-16;
                        # medium_flux solves the smeared cell (None: nuclei at rest)
                        free = medium_flux(cell_matrices({"thermal_matrix": thermal_matrix}))
                        still = medium_flux(None)
                        b = free["bounds"]
                        du = np.log(b[:-1] / b[1:])
                        E = np.geomspace(1e-4, 1.0, 400)
                        m = E * maxwellian(E, 580.0)
                        m *= (free["flux"] / du)[free["first_thermal"]:].max() / m.max()
                        plot(b, {"at rest": still["flux"] / du,
                                 "free gas": free["flux"] / du,
                                 "Maxwellian 580 K": (E, m)},
                             logx=True, logy=True, xlim=[1e-3, 10.0], ylim=[3e-3, 3.0])
                    """),
        figs.figure(f"The smeared cell's scattering matrix Σ(g→h): free gas "
                    f"below group {th} ({E_THERMAL:g} eV, dashed)",
                    "to group h", "from group g",
                    [figs.heatmap(cellmed["scatter"], "Σs", decades=7,
                                  mark=th, unit="1/cm")],
                    about="The mixture's macroscopic transfer matrix with "
                          "your thermal matrices: number density times "
                          "microscopic matrix, summed over nuclides. Above "
                          "the dashed line only the diagonal and its right "
                          "side are filled; below it the block fills on "
                          "both sides: neutrons scatter up as well.",
                    recipe="""
                        from advent.checks.day08 import cell_matrices, medium_flux
                        free = medium_flux(cell_matrices({"thermal_matrix": thermal_matrix}))
                        plot(None, {"Σs (1/cm)": free["scatter"]})
                    """),
    ]
