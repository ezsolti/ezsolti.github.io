"""Day 9 reference: the Wigner-Wilkins spectrum of a proton gas.

Infinite medium of free hydrogen (A = 1) at temperature T with a 1/v
absorber, fed by neutrons slowing down from high energy. In y = E/kT and
per H atom, with cross sections in units of sigma_free, the balance (1)

    Sigma_t(y) phi(y) = int K(y' -> y) phi(y') dy',
    Sigma_t(y) = s(y) + gamma / sqrt(y)

(s = sigma_s / sigma_free of the gas, Day 8 with A = 1) splits at y' = y
into the arrivals from above and from below,

    F = Sigma_t phi = erf(sqrt y) P + R,
    P(y) = int_y^inf phi(y')/y' dy'                               (down)
    R(y) = exp(-y) int_0^y exp(y') erf(sqrt y') phi(y')/y' dy'      (up)

Differentiating removes the integrals and R drops out, leaving

    F' = [erf(sqrt y) + exp(-y)/sqrt(pi y)] P - F
    P' = -F / (y Sigma_t)
    q' = gamma/sqrt(y) F / Sigma_t        (neutrons absorbed below y)

marched upwards from y_min with F = 2 sqrt(y_min/pi), P = 1, q = 0.
phi = F / Sigma_t is normalised to q(y_max) = 1 (one neutron slowing
down into the thermal range), or to int phi dy = 1 without absorption.
"""

import math

import numpy as np

from advent.helpers import erf, rk4


def s_free(y):
    """sigma_s / sigma_free of a free proton gas at y = E/kT (Day 8, A = 1)."""
    if np.ndim(y) == 0:           # scalar path: the ODE calls this a lot
        e = math.sqrt(y)
        return ((y + 0.5) * math.erf(e) + e * math.exp(-y)
                / math.sqrt(math.pi)) / y
    y = np.asarray(y, dtype=float)
    e = np.sqrt(y)
    return ((y + 0.5) * erf(e) + e * np.exp(-y) / math.sqrt(math.pi)) / y


def sigma_t(y, gamma):
    """Left side of (1) per phi: s(y) + gamma / sqrt(y) (given)."""
    return s_free(y) + gamma / np.sqrt(y)


def ww_derivatives(y, z, gamma):
    """[F', P', q'] at y for z = [F, P, q]."""
    F, P, q = z
    r = math.sqrt(y)
    st = s_free(y) + gamma / r
    supply = (math.erf(r) + math.exp(-y) / math.sqrt(math.pi * y)) * P
    return np.array([supply - F, -F / (y * st), gamma / r * F / st])


def wigner_wilkins(gamma, y_max=40.0, n=3000, y_min=1e-6):
    """Wigner-Wilkins spectrum on a log grid in y = E/kT.

    Args:
        gamma: sigma_a(kT) / sigma_free (1/v absorber per H atom).

    Returns:
        (y, phi) with phi per unit y, normalised to q(y_max) = 1 (so
        y phi is close to 1 at the top); without absorption to
        int phi dy = 1 (the Maxwellian y exp(-y)).
    """
    y = np.geomspace(y_min, y_max, n)
    z0 = np.array([2.0 * math.sqrt(y_min / math.pi), 1.0, 0.0])
    z = rk4(lambda t, v: ww_derivatives(t, v, gamma), z0, y)
    phi = z[:, 0] / sigma_t(y, gamma)
    if z[-1, 2] > 0:
        return y, phi / z[-1, 2]
    return y, phi / np.sum(0.5 * (phi[1:] + phi[:-1]) * np.diff(y))


from advent.reference.day09 import s_free


# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
print("s_free at y = 0.01, 1, 10:", s_free(0.01), s_free(1.0), s_free(10.0))
print("[F', P', q'] at y = 1 for F = 0.5, P = 1, q = 0, gamma = 0.1:",
      ww_derivatives(1.0, np.array([0.5, 1.0, 0.0]), 0.1))

curves = {}
for gamma in (0.0, 0.2):
    res = wigner_wilkins(gamma)
    if res is not None:
        y, phi = res
        m = y < 12
        curves[f"gamma = {gamma}"] = phi[m] / phi[m].max()
if curves:
    plot(y[m], curves, title="Your Wigner-Wilkins spectra (peak = 1)")
