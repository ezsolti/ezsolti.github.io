"""Day 2 reference: single-level Breit-Wigner cross sections at 0 K."""

import math

import numpy as np

from advent.data import C_K
from advent.helpers import linearize  # noqa: F401  (given since Day 2)


def wavenumber(energy, awr):
    """Neutron wavenumber in the centre-of-mass system, in 1e12 1/cm.

    k = C_K * awr/(awr+1) * sqrt(E), so that pi/k^2 comes out in barns.
    """
    return C_K * awr / (awr + 1.0) * np.sqrt(energy)


def slbw(energy, nuc):
    """s-wave SLBW cross sections at 0 K, ENDF convention (LRF=1, l=0).

    For each resonance r with spin J: statistical factor g = (2J+1)/(2(2I+1)),
    neutron width Gn(E) = Gn(E0) sqrt(E/E0) (s-wave penetrability, no shift),
    total width G = Gn(E) + Gg + Gf, phase shift phi = k a.

        capture  = sum pi/k^2 g Gn Gg / d
        fission  = sum pi/k^2 g Gn Gf / d
        elastic  = 4 pi/k^2 sin^2 phi
                 + sum pi/k^2 g [Gn^2 - 2 G Gn sin^2 phi
                                 + 2 (E-E0) Gn sin 2phi] / d
        d = (E-E0)^2 + G^2/4

    The 1/v background of the evaluation is added to capture and fission.

    Args:
        energy: energies (eV), scalar or array.
        nuc: one nuclide of the evaluation.

    Returns:
        dict of numpy arrays ``capture, fission, elastic, total`` (b).
    """
    e = np.asarray(energy, dtype=float)
    k = wavenumber(e, nuc["awr"])
    phi = k * nuc["ap"]
    pk2 = math.pi / k ** 2
    cap = np.zeros_like(e)
    fis = np.zeros_like(e)
    el = 4.0 * pk2 * np.sin(phi) ** 2
    two_i1 = 2.0 * (2.0 * nuc["spin"] + 1.0)
    for e0, j, gn0, gg, gf in nuc["resonances"]:
        g = (2.0 * j + 1.0) / two_i1
        gn = gn0 * np.sqrt(e / e0)
        gam = gn + gg + gf
        d = (e - e0) ** 2 + 0.25 * gam ** 2
        cap += pk2 * g * gn * gg / d
        fis += pk2 * g * gn * gf / d
        el += pk2 * g * (gn ** 2 - 2.0 * gam * gn * np.sin(phi) ** 2
                         + 2.0 * (e - e0) * gn * np.sin(2.0 * phi)) / d
    bg = nuc["background"]
    one_over_v = np.sqrt(0.0253 / e)
    cap = cap + bg["capture"] * one_over_v
    fis = fis + bg["fission"] * one_over_v
    return {"capture": cap, "fission": fis, "elastic": el,
            "total": cap + fis + el}


from advent.helpers import linearize, resonance_grid


# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
u8 = data["nuclides"]["U238"]
print("first U-238 resonance [E0, J, Gn, Gg, Gf]:", u8["resonances"][0])
E = np.linspace(6.0, 7.4, 2001)
xs = slbw(E, u8)
if xs is not None:
    plot(E, {"capture": xs["capture"], "elastic": xs["elastic"]},
         logy=True, title="Your SLBW near 6.67 eV")
    E = resonance_grid(u8, 1.0, 200.0)
    fine = linearize(lambda x: slbw(x, u8)["capture"], E)
    if fine is not None:
        print(f"resonance_grid: {len(E)} points, linearized: {len(fine)}")
