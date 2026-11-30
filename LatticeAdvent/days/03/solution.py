"""Day 3 reference: Doppler-broadened SLBW with the psi and chi functions."""

import math

import numpy as np

from advent.data import K_BOLTZMANN
from advent.helpers import faddeeva
from advent.reference.day02 import wavenumber


def psi_chi(x, zeta):
    """Doppler line shapes psi(zeta, x) and chi(zeta, x).

    psi + i chi = (sqrt(pi) zeta / 2) w((zeta x + i zeta)/2), with w the Faddeeva
    function. For zeta -> inf (T -> 0) they become 1/(1+x^2) and x/(1+x^2).

    Returns:
        (psi, chi) as numpy arrays.
    """
    x = np.asarray(x, dtype=float)
    w = faddeeva(0.5 * zeta * (x + 1j))
    c = 0.5 * math.sqrt(math.pi) * zeta
    return c * w.real, c * w.imag


def slbw_doppler(energy, nuc, temperature):
    """s-wave SLBW cross sections Doppler-broadened to ``temperature`` (K).

    Widths are taken at E0 (standard psi-chi approximation). Per resonance:
    x = 2(E-E0)/G, Doppler width D = sqrt(4 E0 kT / awr), zeta = G/D,
    peak sigma0 = 4 pi/k0^2 g Gn/G, phase phi = k a at E:

        capture += sigma0 Gg/G sqrt(E0/E) psi
        fission += sigma0 Gf/G sqrt(E0/E) psi
        elastic += sigma0 [(Gn/G - 2 sin^2 phi) psi + sin(2 phi) chi]

    Potential scattering and the 1/v background are added as on Day 2.

    Returns:
        dict of numpy arrays ``capture, fission, elastic, total`` (b).
    """
    if temperature <= 0:
        raise ValueError("temperature must be positive (use Day 2 for 0 K)")
    e = np.asarray(energy, dtype=float)
    awr = nuc["awr"]
    k = wavenumber(e, awr)
    phi = k * nuc["ap"]
    cap = np.zeros_like(e)
    fis = np.zeros_like(e)
    el = 4.0 * math.pi / k ** 2 * np.sin(phi) ** 2
    two_i1 = 2.0 * (2.0 * nuc["spin"] + 1.0)
    for e0, j, gn, gg, gf in nuc["resonances"]:
        g = (2.0 * j + 1.0) / two_i1
        gam = gn + gg + gf
        k0 = wavenumber(e0, awr)
        s0 = 4.0 * math.pi / k0 ** 2 * g * gn / gam
        doppler = math.sqrt(4.0 * e0 * K_BOLTZMANN * temperature / awr)
        psi, chi = psi_chi(2.0 * (e - e0) / gam, gam / doppler)
        v = np.sqrt(e0 / e)
        cap += s0 * gg / gam * v * psi
        fis += s0 * gf / gam * v * psi
        el += s0 * ((gn / gam - 2.0 * np.sin(phi) ** 2) * psi
                    + np.sin(2.0 * phi) * chi)
    bg = nuc["background"]
    one_over_v = np.sqrt(0.0253 / e)
    cap = cap + bg["capture"] * one_over_v
    fis = fis + bg["fission"] * one_over_v
    return {"capture": cap, "fission": fis, "elastic": el,
            "total": cap + fis + el}


from advent.helpers import faddeeva, resonance_grid


# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
u8 = data["nuclides"]["U238"]
E = np.linspace(6.0, 7.4, 2001)
curves = {}
for T in (300.0, 900.0, 2000.0):
    xs = slbw_doppler(E, u8, T)
    if xs is not None:
        curves[f"{T:g} K"] = xs["capture"]
if curves:
    plot(E, curves, logy=True, title="Your Doppler-broadened capture")
