"""Day 8 reference: free-gas scattering kernel and thermal group matrices.

A nucleus of mass A in a gas at temperature T moves with a Maxwellian
velocity distribution, so a collision can give the neutron energy as well as
take it. Averaging the at-rest kinematics over that distribution gives the
free-gas kernel sigma(E -> E') in closed form (erf functions).
"""

import math

import numpy as np

from advent.data import K_BOLTZMANN
from advent.helpers import erf, erfc
from advent.helpers import linearize


def maxwellian(energy, temperature):
    """Maxwellian flux shape M(E) = E/(kT)^2 exp(-E/kT), int M dE = 1 (1/eV)."""
    e = np.asarray(energy, dtype=float)
    kt = K_BOLTZMANN * temperature
    return e / kt ** 2 * np.exp(-e / kt)


def free_gas_xs(energy, temperature, A, sigma_free):
    """Total scattering cross section of a free gas (b).

        sigma_s(E) = sigma_free / eta^2 [(eta^2 + 1/2) erf(eta)
                                         + eta exp(-eta^2) / sqrt(pi)],
        eta = sqrt(A E / kT).

    Tends to sigma_free at high E and grows like 1/v at low E (the target
    atoms run into slow neutrons).
    """
    e = np.asarray(energy, dtype=float)
    eta = np.sqrt(A * e / (K_BOLTZMANN * temperature))
    return sigma_free / eta ** 2 * ((eta ** 2 + 0.5) * erf(eta)
                                    + eta * np.exp(-eta ** 2) / math.sqrt(math.pi))


def free_gas_kernel(energy, energy_out, temperature, A, sigma_free):
    """sigma(E -> E') of a free gas, b/eV (arrays broadcast).

    With x = E/kT, x' = E'/kT, theta = (A+1)/(2 sqrt A), rho = (A-1)/(2 sqrt A):

        sigma = sigma_free theta^2 / (2E) {
            erf(theta sqrt x' - rho sqrt x) +- erf(theta sqrt x' + rho sqrt x)
            + exp(x - x') [erf(theta sqrt x - rho sqrt x')
                           -+ erf(theta sqrt x + rho sqrt x')] },

    upper signs for E' < E (down), lower for E' > E (up). The down-scatter
    bracket is written with erfc: it is a difference of two numbers close to
    1 multiplied by a large exp(x - x').
    """
    e, ep = np.broadcast_arrays(np.asarray(energy, dtype=float),
                                np.asarray(energy_out, dtype=float))
    kt = K_BOLTZMANN * temperature
    sx, sxp = np.sqrt(e / kt), np.sqrt(ep / kt)
    th = (A + 1.0) / (2.0 * math.sqrt(A))
    rho = (A - 1.0) / (2.0 * math.sqrt(A))
    pre = sigma_free * th ** 2 / (2.0 * e)
    boltz = np.exp(np.minimum((e - ep) / kt, 700.0))
    down = (erf(th * sxp - rho * sx) + erf(th * sxp + rho * sx)
            + boltz * (erfc(th * sx + rho * sxp) - erfc(th * sx - rho * sxp)))
    up = (erf(th * sxp - rho * sx) - erf(th * sxp + rho * sx)
          + boltz * (erf(th * sx - rho * sxp) + erf(th * sx + rho * sxp)))
    return pre * np.where(ep < e, down, up)


def thermal_matrix(bounds, temperature, A, sigma_free, n_sub=16,
                   weight=None, tol=1e-2):
    """Group-to-group free-gas transfer cross sections (b).

        S[g, h] = int_g w(E) int_h sigma(E -> E') dE' dE / int_g w(E) dE

    with the in-group spectrum w and the trapezoidal rule in E and E' on one
    set of points: n_sub log-spaced intervals per group, refined with Day 2's
    ``linearize`` until every row sigma(E_i -> E') of those starting points
    is linear in E' to ``tol`` (values below 1e-6 of the row's peak are not
    resolved). The same points serve as E and E', so the Maxwellian-weighted
    matrix obeys detailed balance exactly.

    Args:
        bounds: group boundaries (eV), descending (fastest first).
        weight: in-group spectrum, a function of E (eV). None: the
            Maxwellian M(E, T), which makes the group matrix obey detailed
            balance exactly. A library passes its weight function instead
            (Maxwellian joined to 1/E, Day 4): above a few kT the true
            spectrum is 1/E, and a Maxwellian there would put the whole
            weight of a 2-4 eV group at its lower edge.
        tol: linearization tolerance; None keeps the n_sub points (Day 8
            before the refinement: up to 1 % off for oxygen).

    Returns:
        G x G numpy array, row = from, column = to. Neutrons scattered above
        bounds[0] are not counted (the thermal cutoff).
    """
    b = np.asarray(bounds, dtype=float)
    G = len(b) - 1

    def kernel(e, ep):
        return free_gas_kernel(e, ep, temperature, A, sigma_free)

    # starting points: n_sub log intervals per group, boundaries included
    e = np.unique(np.concatenate([np.geomspace(b[g + 1], b[g], n_sub + 1)
                                  for g in range(G)]))
    if tol:
        # one row per starting point; E = E' (the kink) is already a point
        peak = kernel(e[:, None], e[None, :]).max(axis=1, keepdims=True)
        e = linearize(lambda ep: kernel(e[:, None], ep[None, :]), e, tol,
                      1e-6 * peak)
    # W[i, g]: trapezoidal weight of point i in group g
    W = np.zeros((len(e), G))
    for g in range(G):
        i = np.nonzero((e >= b[g + 1]) & (e <= b[g]))[0]
        d = np.diff(e[i])
        W[i[:-1], g] += d / 2
        W[i[1:], g] += d / 2
    K = kernel(e[:, None], e[None, :])                  # point -> point
    spec = maxwellian(e, temperature) if weight is None else weight(e)
    m = np.asarray(spec, dtype=float)[:, None] * W      # in-group weight
    return (m.T @ K @ W) / m.sum(axis=0)[:, None]


from advent.helpers import erf, erfc, group_transfer


# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
T = cell["T_water"]
print("kT =", K_BOLTZMANN * T, "eV")
print("sigma_s(H) at 0.0253 eV:", free_gas_xs(0.0253, T, 1.0, 20.4), "b")

E_in = 0.1
Ep = np.linspace(1e-4, 0.4, 800)
k = free_gas_kernel(E_in, Ep, T, 1.0, 20.4)
if k is not None:
    plot(Ep, {f"H, {E_in} eV -> E'": k}, title="Your free-gas kernel (b/eV)")
    print("check: integral over E' =", np.sum(0.5 * (k[1:] + k[:-1]) * np.diff(Ep)), "b")
