"""Day 11 reference: Cadilhac's synthetic model of thermalisation.

Instead of a kernel, two first-order ODEs, in y = E/kT, per hydrogen atom,
cross sections in units of sigma_free (so xi Sigma_s at high energy is 1).
The flow law q = (1/G) y M d(phi~/M)/dy with phi~ = (1 + H sigma_a) phi
and the balance q' = sigma_a phi become, for u = phi~ / y,

    u' = G(y) q / y^2 - u
    q' = sigma_a(y) y u / (1 + H(y) sigma_a(y))
    phi = y u / (1 + H(y) sigma_a(y))

G and H carry everything the model knows about the moderator. G = 1,
H = 0 is Wilkins' heavy gas; the free proton gas is reproduced exactly by
proton_gas_gh (H = 1/s); water's G, H are fitted to Nelkin's law
(helpers.water_gh).
"""

import math

import numpy as np

from advent.helpers import erf, rk4


def proton_gas_gh(y):
    """G and H that make the model exact for a free proton gas (given).

    H = 1/s and G = (1 - erf(sqrt y) / (2 y s)) / s. With
    N(y) = (y + 1/2) erf(sqrt y) + sqrt(y/pi) e^-y (so that the free
    proton cross section is s = N/y) and N' = erf(sqrt y) + e^-y/sqrt(pi y)
    these are

        G = y^2 N' / N^2,    H = y / N.

    Both tend to 1 at high energy and to 0 at y = 0.
    """
    y = np.asarray(y, dtype=float)
    r = np.sqrt(y)
    e = erf(r)
    N = (y + 0.5) * e + r / math.sqrt(math.pi) * np.exp(-y)
    dN = e + np.exp(-y) / np.sqrt(math.pi * y)
    return y * y * dN / N ** 2, y / N


def cadilhac_derivatives(y, z, G, H, sigma_a):
    """[u', q'] at y for z = [u, q]; G, H, sigma_a are functions of y."""
    u, q = z
    a = sigma_a(y)
    return np.array([G(y) * q / (y * y) - u, a * y * u / (1.0 + H(y) * a)])


def cadilhac(G, H, sigma_a, y_max=80.0, n=4000, y_min=1e-5):
    """Spectrum phi(y) on a log grid from y_min to y_max (given).

    Starts with the Maxwellian, u = 1 (phi = y) and q = 0; marches with
    rk4; phi = y u / (1 + H sigma_a), scaled so that q(y_max) = 1 (one
    neutron slowing down from above, y phi -> 1 at the top), or so that
    int phi dy = 1 without absorption.

    Returns:
        (y, phi) numpy arrays.
    """
    y = np.geomspace(y_min, y_max, n)
    z = rk4(lambda t, v: cadilhac_derivatives(t, v, G, H, sigma_a),
            np.array([1.0, 0.0]), y)
    u, q = z[:, 0], z[:, 1]
    a = np.array([sigma_a(t) for t in y], dtype=float)
    h = np.array([H(t) for t in y], dtype=float)
    phi = y * u / (1.0 + h * a)
    if q[-1] > 0:
        return y, phi / q[-1]
    return y, phi / np.sum(0.5 * (phi[1:] + phi[:-1]) * np.diff(y))


from advent.helpers import erf, rk4, tabulated, water_gh
from advent.reference.day09 import s_free


# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
law = data["thermal_laws"]["H_in_H2O"]
y = np.geomspace(1e-3, 80, 300)
Gw, Hw = water_gh(y, law)
Gp, Hp = proton_gas_gh(y)
plot(y, {"G, water": Gw, "H, water": Hw, "G, proton gas": Gp, "H, proton gas": Hp},
     logx=True, title="What the model knows about the moderator")

# G and H wrapped for speed: the ODE calls them thousands of times.
G = tabulated(lambda t: water_gh(t, law)[0])
H = tabulated(lambda t: water_gh(t, law)[1])
sigma_a = lambda t: 0.3 / math.sqrt(t)
d = cadilhac_derivatives(1.0, np.array([1.0, 0.0]), G, H, sigma_a)
print("[u', q'] at y = 1 for u = 1, q = 0:", d)
if d is not None:                     # cadilhac needs your derivatives
    ys, phi = cadilhac(G, H, sigma_a)
    heavy = cadilhac(lambda t: 1.0, lambda t: 0.0, sigma_a)
    plot(ys, {"water": ys * phi, "heavy gas": heavy[0] * heavy[1]}, logx=True,
         title="y phi(y) with a 1/v absorber, gamma = 0.3")
