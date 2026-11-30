"""Day 12 reference: beyond narrow resonances.

Day 5's narrow-resonance (NR) flux assumes that one collision with the
absorber throws a neutron far out of the resonance, so the absorber's own
scattering refills the flux like the moderator does. True for a light
scatterer or a narrow resonance; false for U-238's low resonances, whose
width is larger than the 1.7 % a neutron can lose on U-238. The opposite
limit, wide resonance (WR), treats the absorber as infinitely heavy: its
scattering does not move the neutron at all. Goldstein and Cohen's
intermediate resonance (IR) flux interpolates with one number lambda:

    phi(E) = (lambda sigma_p + sigma0) / (E [sigma_a(E) + lambda sigma_s(E)
                                             + sigma0]),

lambda = 1: NR, lambda = 0: WR. The same lambda weights every nuclide's
potential scattering in the background of a mixture,
sigma0 = sum_{m != r} N_m lambda_m sigma_p,m / N_r.
"""

import math

import numpy as np

from advent.reference.day04 import group_average


def sigma_p(nuc):
    """Potential scattering 4 pi a^2 (b) of a nuclide of the evaluation."""
    return 4.0 * math.pi * nuc["ap"] ** 2


def ir_flux(energy, xs, sigma0, lam, sigma_pot):
    """Goldstein-Cohen intermediate-resonance flux per unit energy.

    Args:
        energy: eV.
        xs: pointwise reactions of the absorber (capture, fission, total).
        sigma0: background per absorber atom (b).
        lam: lambda of the absorber, 0 (wide) ... 1 (narrow).
        sigma_pot: its potential scattering (b).

    Returns:
        phi(E), 1/E away from resonances when the absorber does not absorb.
    """
    e = np.asarray(energy, dtype=float)
    sa = np.asarray(xs["capture"]) + np.asarray(xs["fission"])
    ss = np.asarray(xs["total"]) - sa
    return (lam * sigma_pot + sigma0) / (e * (sa + lam * ss + sigma0))


def ir_group(energy, xs, bounds, sigma0, lam, sigma_pot, reaction="capture"):
    """Group averages of ``reaction`` with the IR flux as the weight.

    ``lam`` is one number or one value per group."""
    b = np.asarray(bounds, dtype=float)
    lams = np.broadcast_to(np.asarray(lam, dtype=float), (len(b) - 1,))
    out = np.empty(len(b) - 1)
    for g, l in enumerate(lams):
        phi = ir_flux(energy, xs, sigma0, l, sigma_pot)
        out[g] = group_average(energy, xs[reaction], b[g:g + 2], phi)[0]
    return out


def fit_lambda(energy, xs, bounds, group, sigma0, sigma_pot, target,
               reaction="capture", iterations=40):
    """lambda in [0, 1] whose IR group value of ``reaction`` in ``group``
    equals ``target`` (e.g. from the exact flux), by bisection.

    If no lambda in [0, 1] reaches the target, the end closer to it is
    returned: the one-parameter IR shape cannot do better there.
    """
    b = np.asarray(bounds, dtype=float)[group:group + 2]

    def miss(lam):
        return ir_group(energy, xs, b, sigma0, lam, sigma_pot,
                        reaction)[0] - target

    lo, hi = 0.0, 1.0
    f_lo, f_hi = miss(lo), miss(hi)
    if f_lo * f_hi > 0:
        return lo if abs(f_lo) < abs(f_hi) else hi
    for _ in range(iterations):
        mid = 0.5 * (lo + hi)
        f_mid = miss(mid)
        if f_lo * f_mid <= 0:
            hi, f_hi = mid, f_mid
        else:
            lo, f_lo = mid, f_mid
    return 0.5 * (lo + hi)


def background_sigma0(N, absorber, lam, data):
    """sigma0 = sum over the other nuclides of N_m lambda_m sigma_p,m,
    divided by N of the absorber (b).

    Args:
        N: number densities of one material {nuclide: 1/(b cm)}.
        absorber: the nuclide being shielded, e.g. "U238".
        lam: {nuclide: lambda}; nuclides not listed count with 1 (NR).
        data: the evaluation (for the potential scattering).
    """
    tot = sum(n * lam.get(m, 1.0) * sigma_p(data["nuclides"][m])
              for m, n in N.items() if m != absorber)
    return tot / N[absorber]


from advent.helpers import slowing_down_exact


# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
u8 = data["nuclides"]["U238"]
sp = 4 * math.pi * u8["ap"] ** 2
print("U-238 potential scattering:", round(sp, 2), "b")
bounds = data["groups"][12:25]                  # 1000 eV ... 3 eV
E, phi, xs = slowing_down_exact(u8, cell["T_fuel"], 8.0, bounds=bounds)
print(len(E), "points; exact capture per group:",
      np.round(group_average(E, xs["capture"], bounds, phi), 3))
m = (E > 6.2) & (E < 7.2)
curves = {"exact": (E * phi)[m]}
part = {k: v[m] for k, v in xs.items()}
nr = ir_flux(E[m], part, 8.0, 1.0, sp)
if nr is not None:
    curves["NR"] = E[m] * nr
    curves["WR"] = E[m] * ir_flux(E[m], part, 8.0, 0.0, sp)
plot(E[m], curves, title="E phi(E) in the 6.67 eV resonance, sigma0 = 8 b")
