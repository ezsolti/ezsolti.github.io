"""The cell's microscopic multigroup data, assembled for Days 18-21.

Two data sets, same structure, so every later day can run the same method on
both:

* ``micro_ours(evaporation)``: our makeshift evaluation, through the
  reference solutions of Days 4-17 (group averages, chi, elastic matrices,
  thermal matrices with bound hydrogen, U-238 and U-235 shielded in the
  rod by Day 17's two-term equivalence above E_THERMAL (4 eV; below it both
  stay at infinite dilution, since the IR tables carry a 1/E weight, and
  U-235's 0.3-2 eV resonances shield by under 1 %), U-238's capture and
  elastic from 200 eV to 100 keV from Day 13's statistical resonances;
  each nuclide is shielded alone, without the interference of U-235's and
  U-238's resonances, as on the ENDF track) plus inelastic scattering from ``evaporation`` (the reader's
  Day 18 function, or the reference) and the lab mean cosine from the
  evaluation's centre-of-mass table (Day 18), bound hydrogen's from Nelkin;
* ``micro_endf()``: ENDF/B-VIII.0 from a SHEM-281 multigroup library, shielded
  with the same method and collapsed to our groups offline (file endf8_cell.json).

Each is ``{"fuel": {nuclide: d}, "water": {nuclide: d}}`` with d holding
group arrays (barns) capture, fission, nu_fission, mu (mean scattering
cosine in the lab), and scatter (G x G, from g to h, all scattering).
"""

import json
import math
import os

import numpy as np

from .data import default_cell, load_evaluation

_HERE = os.path.dirname(os.path.abspath(__file__))
_CACHE = {}

#: Above this energy the library weight follows the fission spectrum,
#: joined continuously to 1/E (NJOY's thermal + 1/E + fission weight).
E_FISSION_JOIN = 0.82e6
#: Thermal groups (below this) get the thermal scattering matrices.
E_THERMAL = 4.0


def library_weight(energy, temperature, watt=None):
    """Weight for group averages: Day 4's Maxwellian + 1/E, with a Watt
    fission spectrum above E_FISSION_JOIN, continuous at the join."""
    from .reference import day04
    e = np.asarray(energy, dtype=float)
    watt = watt or load_evaluation()["watt"]
    a, b = watt["a"], watt["b"]

    def chi(x):
        return np.exp(-x / a) * np.sinh(np.sqrt(b * x))

    c = (1.0 / E_FISSION_JOIN) / chi(E_FISSION_JOIN)
    return np.where(e > E_FISSION_JOIN, c * chi(e),
                    day04.weight_function(e, temperature))


def mu_bar(nuc, energy, mean_cosine=None):
    """Mean cosine of elastic scattering in the lab off a nucleus at rest:
    the evaluation's centre-of-mass table ``mu_cm`` (ENDF/B-VIII.0 MF4 a_1;
    linear in ln E, constant beyond its last row, isotropic below its
    first) through ``mean_cosine``
    (Day 18's eq. 42.14; None: the reference). Without a table: 2/(3A)."""
    from .reference.day18 import mean_cosine as ref_mc
    mean_cosine = mean_cosine or ref_mc
    e = np.asarray(energy, dtype=float)
    t = nuc.get("mu_cm")
    if t:
        t = np.asarray(t, dtype=float)
        mu_c = np.interp(np.log(e), np.log(t[:, 0]), t[:, 1])
        mu_c = np.where(e < t[0, 0], 0.0, mu_c)
    else:
        mu_c = np.zeros_like(e)
    return np.asarray(mean_cosine(nuc["awr"], mu_c), dtype=float) + 0 * e


def _group_mu(nuc, e, w, bounds, xs, mean_cosine=None):
    """Group mean cosine of all scattering: the elastic mu_bar weighted with
    the elastic cross section, over elastic plus inelastic (inelastic
    scattering, evaporation, counts as isotropic)."""
    from .reference.day04 import group_average
    el = np.asarray(xs["elastic"], dtype=float)
    s = el + np.asarray(xs.get("inelastic", 0.0 * el), dtype=float)
    num = group_average(e, mu_bar(nuc, e, mean_cosine) * el, bounds, w)
    den = group_average(e, s, bounds, w)
    return np.where(den > 0, num / np.where(den > 0, den, 1.0), 0.0)


def micro_ours(evaporation=None, mean_cosine=None, thermal_mean_cosine=None):
    """Our evaluation's micro data of the cell (see module docstring).

    Args:
        evaporation: function (energy, sigma_in, weight, bounds, A) -> G x G
            inelastic matrix (Day 18); None: the reference.
        mean_cosine: function (A, mu_c) -> lab mean cosine (Day 18);
            None: the reference.
        thermal_mean_cosine: function (kernel, kernel_p1, bounds, weight)
            -> group mean cosines of bound hydrogen below E_THERMAL
            (Day 18); None: the reference.
    """
    from .reference import day04, day06, day07, day08 as r8, day10 as r10
    from .reference import day17 as r17, day18 as r18
    from .checks import day08 as c8, day10 as c10, day17 as c17
    from .pointwise import fine_grid, pointwise
    evaporation = evaporation or r18.evaporation_matrix
    mean_cosine = mean_cosine or r18.mean_cosine
    thermal_mean_cosine = thermal_mean_cosine or r18.thermal_mean_cosine
    key = ("ours", evaporation is r18.evaporation_matrix
           and mean_cosine is r18.mean_cosine
           and thermal_mean_cosine is r18.thermal_mean_cosine)
    if key[1] and key in _CACHE:
        return _CACHE[key]
    data, cell = load_evaluation(), default_cell()
    b = np.asarray(data["groups"], dtype=float)
    G = len(b) - 1
    th = int(np.argmin(np.abs(b - E_THERMAL)))
    tw = cell["T_water"]

    def region(T, names):
        e = fine_grid(data, T)
        w = library_weight(e, tw, data["watt"])
        out = {}
        for n in names:
            nuc = data["nuclides"][n]
            xs = pointwise(nuc, e, T)
            g = {r: day04.group_average(e, v, b, w) for r, v in xs.items()}
            S_el = np.asarray(day07.elastic_matrix(e, xs["elastic"], w, b,
                                                   nuc["awr"]))
            S = S_el + np.asarray(evaporation(e, xs["inelastic"], w, b,
                                              nuc["awr"]))
            nf = (np.asarray(day06.nu_fission_groups(e, xs["fission"], nuc,
                                                     b, w))
                  if "nu" in nuc else np.zeros(G))
            out[n] = {"capture": g["capture"], "fission": g["fission"],
                      "nu_fission": nf, "scatter": S, "elastic": S_el,
                      "mu": _group_mu(nuc, e, w, b, xs, mean_cosine)}
        return out

    fuel = region(cell["T_fuel"], ("U235", "U238", "O16"))
    water = region(tw, ("H1", "O16"))
    # thermal groups: bound hydrogen (Nelkin) and free-gas oxygen in the
    # water (Day 10), free-gas oxygen at the fuel temperature in the fuel
    mats = c10.nelkin_matrices(r10.nelkin_lines)
    for n in ("H1", "O16"):
        water[n]["scatter"][th:, :] = 0.0
        water[n]["scatter"][th:, th:] = mats[n]
    # bound hydrogen's mean cosine from the first moment of the same law
    # (oxygen keeps 2/(3A): its free-gas value differs by under 0.01)
    k = c10.bound_kernel(r10.nelkin_lines, tw)
    water["H1"]["mu"] = np.array(water["H1"]["mu"], dtype=float)
    water["H1"]["mu"][th:] = thermal_mean_cosine(k, k.p1, b[th:],
                                                 c8.library_weight(tw))
    o = data["nuclides"]["O16"]
    fuel["O16"]["scatter"][th:, :] = 0.0
    fuel["O16"]["scatter"][th:, th:] = r8.thermal_matrix(
        b[th:], cell["T_fuel"], o["awr"], o["thermal"]["scatter"],
        weight=c8.library_weight(tw))
    # U-238 in the rod: Day 17's equivalence above E_THERMAL (the IR
    # tables carry no thermal weight, so they are not used below it)
    x, _, _, _ = c17.shielded(vars(r17), c17.cell_dancoff())
    u = fuel["U238"]
    hi = b[1:] >= E_THERMAL * 0.999
    rows = u["scatter"].sum(axis=1)
    ss = x["total"] - x["capture"] - x["fission"]
    scale = np.where(hi & (rows > 0), ss / np.where(rows > 0, rows, 1.0), 1.0)
    u["scatter"] = u["scatter"] * scale[:, None]
    u["elastic"] = u["elastic"] * scale[:, None]
    u["capture"] = np.where(hi, x["capture"], u["capture"])
    u["fission"] = np.where(hi, x["fission"], u["fission"])
    _shield_u235(fuel["U235"], data, cell, b, hi)
    # above 200 eV: Day 13's probability tables, shielded by the same terms
    from .checks import day13 as c13
    from .reference import day13 as r13
    s0s, betas = c13.rod_backgrounds()
    idx, cap, _, _, tabs = c13.unresolved_capture(vars(r13), s0s, betas)
    u["capture"] = np.array(u["capture"], dtype=float)
    u["capture"][idx] = cap
    # ... and the elastic from the same tables (sigma_t - sigma_c of each
    # band) with the same flux: only the elastic part of those rows moves
    sp = c13.params()["sigma_p"]
    el = np.array([r13.table_shielding(t["p"], t["sigma_t"],
                                       np.asarray(t["sigma_t"])
                                       - np.asarray(t["sigma_c"]),
                                       sp, s0s, betas)[0] for t in tabs])
    old = u["elastic"][idx].sum(axis=1)
    f_el = el / np.where(old > 0, old, 1.0)
    u["scatter"][idx] += (f_el[:, None] - 1.0) * u["elastic"][idx]
    u["elastic"][idx] *= f_el[:, None]
    for reg in (fuel, water):
        for d in reg.values():
            d.pop("elastic")
    out = {"fuel": fuel, "water": water}
    if key[1]:
        _CACHE[key] = out
    return out


#: IR lambda of U-235 (WIMS value for A > 215, Day 12); in its background
#: U-238 counts with the same 0.2, oxygen with 1 (NR).
LAMBDA_U235 = 0.2
#: sigma0 grid of U-235's table (b): Day 17's, denser where the rod's two
#: backgrounds of U-235 fall (about 1900 and 7600 b). With Day 17's grid
#: alone, interpolation between 1e3, 3e3 and 1e4 b errs by up to 1 % in
#: 5-27.7 eV; with these points the lookup is within 0.03 % of the
#: pointwise two-term flux (Day 15's equivalent_flux).
SIGMA0_GRID_U235 = [1.0, 3.0, 10.0, 20.0, 30.0, 50.0, 70.0, 100.0, 150.0,
                    200.0, 300.0, 500.0, 1e3, 1.5e3, 2e3, 3e3, 5e3, 7.5e3,
                    1e4, 1e5, 1e10]


def _shield_u235(u, data, cell, bounds, hi):
    """U-235 in the rod by the same two-term equivalence as U-238 (Day 17):
    an IR table on the fuel's fine grid at T_fuel (capture, fission,
    total and nu*fission), its own background, the rod's two terms with
    sigma0_n = sigma_b + alpha_n / (N_235 2r), in the groups at or above
    E_THERMAL (``hi``); scattering rows rescaled to the shielded
    total - capture - fission. Below E_THERMAL it stays at infinite
    dilution, like U-238 (the IR tables carry a 1/E weight), and the
    interference of U-235's and U-238's resonances is left out, as on the
    ENDF track. Changes ``u`` in place."""
    from .reference import day01, day06, day12 as r12, day17 as r17
    from .checks import day17 as c17
    from .pointwise import fine_grid, pointwise
    nuc = data["nuclides"]["U235"]
    T = cell["T_fuel"]
    e = fine_grid(data, T)
    xs = dict(pointwise(nuc, e, T))
    xs["nu_fission"] = day06.nu_bar(nuc, e) * np.asarray(xs["fission"])
    sp = r12.sigma_p(nuc)
    grid = SIGMA0_GRID_U235
    tab = r17.ir_table(e, xs, bounds, grid, LAMBDA_U235, sp,
                       ("capture", "fission", "total", "nu_fission"))
    N = day01.number_densities(cell, data)["fuel"]
    sb = r12.background_sigma0(N, "U235", {"U238": LAMBDA_U235}, data)
    alphas, betas = r17.lattice_terms(c17.cell_dancoff())
    s0s = [sb + a / (N["U235"] * 2.0 * cell["r_fuel"]) for a in alphas]
    x, _ = r17.equivalence(tab, grid, s0s, betas, LAMBDA_U235, sp)
    # as self-shielding factors on the library's group values: the table's
    # last row (sigma0 = 1e10 b) is infinite dilution with the same 1/E
    # weight, so the factors carry the shielding and not the change of
    # weight (Watt above E_FISSION_JOIN, Maxwellian below 0.1 eV)
    f = {r: x[r] / np.where(tab[r][-1] > 0, tab[r][-1], 1.0) for r in tab}
    ss_inf = tab["total"][-1] - tab["capture"][-1] - tab["fission"][-1]
    ss = x["total"] - x["capture"] - x["fission"]
    f_s = np.where(ss_inf > 0, ss / np.where(ss_inf > 0, ss_inf, 1.0), 1.0)
    f_s = np.where(hi, f_s, 1.0)
    u["scatter"] = u["scatter"] * f_s[:, None]
    u["elastic"] = u["elastic"] * f_s[:, None]
    for r in ("capture", "fission", "nu_fission"):
        u[r] = np.where(hi, f[r] * np.asarray(u[r], float), u[r])
    return f


def micro_endf():
    """ENDF/B-VIII.0 micro data of the cell (endf8_cell.json), in the same
    structure; mu = transport correction / total scattering."""
    if "endf" not in _CACHE:
        with open(os.path.join(_HERE, "endf8_cell.json")) as fh:
            doc = json.load(fh)
        out = {}
        for reg in ("fuel", "water"):
            out[reg] = {}
            for n, d in doc[reg].items():
                S = np.asarray(d["scatter"], dtype=float)
                rows = S.sum(axis=1)
                dtr = np.asarray(d["dtr"], dtype=float)
                fis = np.asarray(d["fission"], float)
                out[reg][n] = {
                    # the library's absorption counts (n,2n) as negative
                    # absorption (one extra neutron out); "capture" here is
                    # absorption - fission, so capture + fission keeps the
                    # neutron balance of the file
                    "capture": np.asarray(d["absorption"], float) - fis,
                    "fission": fis,
                    "nu_fission": np.asarray(d["nu_fission"], float),
                    "scatter": S,
                    "mu": np.where(rows > 0, dtr / np.where(rows > 0, rows,
                                                            1.0), 0.0)}
        out["chi"] = np.asarray(doc["fuel"]["U235"]["chi"], float)
        out["chi"] = out["chi"] / out["chi"].sum()
        _CACHE["endf"] = out
    return _CACHE["endf"]


def chi_ours():
    """Watt fission spectrum on our groups (Day 6)."""
    from .reference import day06
    data = load_evaluation()
    return np.asarray(day06.chi_groups(np.asarray(data["groups"], float),
                                       data["watt"]["a"], data["watt"]["b"]))


def cell_geometry():
    """Number densities per region and the areas of the square cell
    (fuel, water) per unit height."""
    from .reference import day01
    data, cell = load_evaluation(), default_cell()
    return (day01.number_densities(cell, data),
            day01.cell_volumes(cell))


def rate_factors(regions, volumes, phi, bounds, fuel, cut=0.625):
    """Four factors from reaction rates with a thermal cut, the references'
    convention: eps = nuF / nuF_thermal, p = A_thermal / A, f =
    A_thermal,fuel / A_thermal, eta = nuF_thermal / A_thermal,fuel.

    Args:
        regions: list of macroscopic dicts (absorption, nu_fission).
        volumes: areas of the regions; phi: [region, group] fluxes.
        fuel: list of booleans, True for fuel regions.
    """
    b = np.asarray(bounds, dtype=float)
    t = b[:-1] <= cut * 1.0001                 # groups below the cut
    ab = np.array([v * np.asarray(r["absorption"]) * p
                   for r, v, p in zip(regions, volumes, phi)])
    nf = np.array([v * np.asarray(r["nu_fission"]) * p
                   for r, v, p in zip(regions, volumes, phi)])
    m = np.asarray(fuel, dtype=bool)
    a_th = ab[:, t].sum()
    a_th_f = ab[m][:, t].sum()
    nf_th = nf[:, t].sum()
    eps = nf.sum() / nf_th
    p = a_th / ab.sum()
    f = a_th_f / a_th
    eta = nf_th / a_th_f
    return {"epsilon": float(eps), "p": float(p), "f": float(f),
            "eta": float(eta)}


# ------------------------------------------------- the cell as annuli (18+)

def wigner_seitz_radii(n_fuel=3, n_water=3):
    """Radii of equal-area rings: n_fuel in the fuel, n_water in the water
    of the Wigner-Seitz cylinder (same area as the square or hexagonal
    cell, Day 1's cell_volumes)."""
    from .reference import day01
    cell = default_cell()
    rf = cell["r_fuel"]
    R = day01.cell_volumes(cell)["r_cell"]
    return ([rf * math.sqrt((i + 1) / n_fuel) for i in range(n_fuel)]
            + [math.sqrt(rf ** 2 + (R ** 2 - rf ** 2) * (i + 1) / n_water)
               for i in range(n_water)])


def white_boundary(P, P_esc, volumes, sigma, radius):
    """Close a cylinder with a white (isotropic return) surface: every
    escaping neutron comes back with an isotropic inward current. Day 20
    derives it; the k-meter uses it from Day 19 on.

    P_si = 4 V_i Sigma_i P_i,esc / S is where an entering neutron collides
    (reciprocity), and sum_i P_si = 1 - P_ss; the returns repeat until a
    collision: P^w = P + P_esc P_s / (1 - P_ss)."""
    S = 2.0 * math.pi * radius
    ps = 4.0 * np.asarray(volumes) * np.asarray(sigma) * np.asarray(P_esc) / S
    return np.asarray(P) + np.outer(P_esc, ps) / ps.sum()


def cp_eigenvalue(regions, tracks, chi, collision_probabilities,
                  tol=1e-9, max_it=500):
    """k-inf of the annular cell by collision probabilities with a white
    boundary (Day 20 builds this; Day 19's k-meter uses it).

    Every group's first-flight P_ij comes from ``collision_probabilities``
    (the reader's Day 19 function); the multigroup balance
    Sigma_i V_i phi_i,g = sum_j V_j P^w_ji,g Q_j,g with Q the scattering and
    fission sources is solved for the scattering part directly (the system
    is small) and by power iteration for the fission source.

    Returns:
        (k, phi[region, group]).
    """
    V = np.asarray(tracks["volumes"], dtype=float)
    n, G = len(regions), len(chi)
    T = np.array([np.asarray(r["total"], float) for r in regions])
    S = [np.asarray(r["scatter"], float) for r in regions]
    nf = np.array([np.asarray(r["nu_fission"], float) for r in regions])
    chi = np.asarray(chi, dtype=float)
    M = np.zeros((n, G, n, G))                 # flux response to scattering
    F = np.zeros((n, G, n, G))
    R = tracks["radii"][-1]
    for g in range(G):
        P, E = collision_probabilities(tracks, T[:, g])
        PW = white_boundary(np.asarray(P), np.asarray(E), V, T[:, g], R)
        C = V[:, None] * PW / (T[:, g] * V)[None, :]     # [j, i]
        for j in range(n):
            M[:, g, j, :] += C[j][:, None] * S[j][:, g][None, :]
            F[:, g, j, :] += C[j][:, None] * chi[g] * nf[j][None, :]
    M = M.reshape(n * G, n * G)
    F = F.reshape(n * G, n * G)
    A = np.linalg.solve(np.eye(n * G) - M, F)
    w = (V[:, None] * nf).reshape(-1)
    x, k = np.ones(n * G), 1.0
    for _ in range(max_it):
        y = A @ x
        k_new = float(w @ y / (w @ x))
        x = y / k_new
        if abs(k_new - k) < tol:
            k = k_new
            break
        k = k_new
    return k, x.reshape(n, G)


# ------------------------------------------------- a cluster of cells (22)

def cluster_eigenvalue(cells, chi, collision_probabilities, group_solve,
                       nx, ny, bounds, tol=1e-7, max_outer=400,
                       thermal_sweeps=3, cut=4.0):
    """k of an nx x ny cluster of annular cells coupled by interface
    currents (Day 22), by outer (fission source) and inner (group)
    iterations.

    cells: row-major list of {"regions": [region dict per ring],
    "tracks": annular_tracks(...)}; the reader's group_solve(cells_g, q,
    nx, ny) solves one group. Each outer: one sweep from the fastest group
    down, then thermal_sweeps sweeps over the groups below ``cut`` eV,
    where neutrons also scatter up; k is scaled by the change of the
    total production.

    Returns:
        (k, phi list [ring, group] per cell, number of outers).
    """
    if default_cell().get("lattice", "square") != "square":
        raise ValueError("cluster_eigenvalue couples square cells through "
                         "four faces (DP0); a hexagonal lattice needs six")
    chi = np.asarray(chi, dtype=float)
    G = len(chi)
    b = np.asarray(bounds, dtype=float)
    thermal = [g for g in range(G) if b[g] <= cut * 1.0001]
    data, seen = [], {}
    for c in cells:
        if id(c) in seen:                  # the same cell type again
            data.append(seen[id(c)])
            continue
        regs, t = c["regions"], c["tracks"]
        V = np.asarray(t["volumes"], dtype=float)
        T = np.array([np.asarray(r["total"], float) for r in regs])
        S = np.array([np.asarray(r["scatter"], float) for r in regs])
        nf = np.array([np.asarray(r["nu_fission"], float) for r in regs])
        resp = []
        for g in range(G):
            P, E = collision_probabilities(t, T[:, g])
            resp.append(cell_response_ref(P, E, V, T[:, g], t["radii"][-1]))
        seen[id(c)] = {"V": V, "T": T, "S": S, "nf": nf, "resp": resp}
        data.append(seen[id(c)])
    phi = [np.ones((len(d["V"]), G)) for d in data]

    def production():
        return sum(float(d["V"] @ (d["nf"] * p).sum(axis=1))
                   for d, p in zip(data, phi))

    def sweep(groups, fiss, k):
        for g in groups:
            cg, q = [], []
            for d, p in zip(data, phi):
                s = d["S"][:, :, g]                        # [ring, h]
                own = s[:, g]
                other = (s * p).sum(axis=1) - own * p[:, g]
                q.append(chi[g] * fiss[len(q)] / k + other)
                cg.append({"V": d["V"], "sigma": d["T"][:, g], "self": own,
                           "resp": d["resp"][g]})
            ph, _ = group_solve(cg, q, nx, ny)
            for p, x in zip(phi, ph):
                p[:, g] = np.asarray(x, dtype=float)

    k, prod = 1.0, production()
    for it in range(1, max_outer + 1):
        fiss = [(d["nf"] * p).sum(axis=1) for d, p in zip(data, phi)]
        sweep(range(G), fiss, k)
        for _ in range(thermal_sweeps):
            sweep(thermal, fiss, k)
        new = production()
        k_new = k * new / prod
        prod = new
        done = abs(k_new - k) < tol
        k = k_new
        if done:
            break
    return k, phi, it


def cell_response_ref(P, P_esc, volumes, sigma, radius):
    """The reference cell response (reference/day22.cell_response)."""
    from .reference.day22 import cell_response
    return cell_response(P, P_esc, volumes, sigma, radius)
