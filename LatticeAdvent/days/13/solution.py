"""Day 13 reference: unresolved resonances by statistics.

Above 200 eV our evaluation lists no U-238 resonances. They are there, but
for a long time nobody could resolve them one by one: what was measured is
their average spacing D, the average radiative width Gamma_gamma and the
strength functions S_l = <Gamma_n^l>/D of s- and p-waves. Statistics fills
in the rest:

* spacings follow Wigner's distribution, p(x) = (pi/2) x exp(-pi x^2/4),
  x = d/D, so levels repel each other;
* reduced neutron widths follow Porter and Thomas, a chi-squared
  distribution with one degree of freedom, mean <Gamma_n^l> = S_l D;
* the neutron width at E0 is Gamma_n = Gamma_n^l sqrt(E0) v_l(E0), with the
  penetrability v_0 = 1, v_1 = (ka)^2/(1 + (ka)^2).

A sampled set of levels (a ladder) is Doppler-broadened like Day 3's
resonances. Its cross sections, binned by the total cross section with
lethargy weights, give a probability table: bands b with probability p_b
and band averages sigma_t,b, sigma_c,b. A table shields like the pointwise
data did on Day 5: the NR flux in band b of a term with background sigma0
is (sigma_p + sigma0)/(sigma_t,b + sigma0).
"""

import math

import numpy as np

from advent.data import K_BOLTZMANN
from advent.reference.day02 import wavenumber
from advent.reference.day03 import psi_chi


def penetrability(l, energy, awr, radius):
    """v_l(E): 1 for s-waves, x/(1+x) with x = (ka)^2 for p-waves.

    Args:
        l: orbital angular momentum (0 or 1).
        energy: neutron energy (eV), scalar or array.
        awr: target mass in neutron masses.
        radius: channel radius a (1e-12 cm, as k is in 1e12 1/cm).
    """
    e = np.asarray(energy, dtype=float)
    if l == 0:
        return np.ones_like(e)
    if l != 1:
        raise ValueError("penetrability: only l = 0 and l = 1")
    x = (wavenumber(e, awr) * radius) ** 2
    return x / (1.0 + x)


def sample_ladder(e_lo, e_hi, spacing, gn0, l, awr, radius, rng):
    """Resonance energies and neutron widths of one spin sequence.

    n = int(2 (e_hi - e_lo)/spacing) + 10 draws of each kind, in this order:
    u = rng.random(n), then y = rng.chisquare(1, n). The first level sits at
    e_lo + D u_0, each next one a Wigner spacing D sqrt(-(4/pi) ln(1 - u_i))
    further on; Gamma_n,i = gn0 sqrt(E_i) v_l(E_i) y_i. Levels at or above
    e_hi are dropped.

    Returns:
        (e0, gamma_n) as numpy arrays (eV).
    """
    n = int(2.0 * (e_hi - e_lo) / spacing) + 10
    u = rng.random(n)
    y = rng.chisquare(1.0, n)
    steps = spacing * np.sqrt(-(4.0 / math.pi) * np.log(1.0 - u[1:]))
    e0 = e_lo + spacing * u[0] + np.concatenate(([0.0], np.cumsum(steps)))
    keep = e0 < e_hi
    e0 = e0[keep]
    gn = gn0 * np.sqrt(e0) * penetrability(l, e0, awr, radius) * y[keep]
    return e0, gn


def ladder_xs(energy, e0, gamma_n, gamma_g, g, awr, temperature, sigma_p):
    """Doppler-broadened capture and total cross section of a ladder (b).

    Per level: Gamma = Gamma_n + Gamma_g, peak sigma0 = 4 pi/k0^2 g Gn/Gamma,
    x = 2(E - E0)/Gamma, xi = Gamma/Delta with Delta = sqrt(4 E0 kT/awr):

        capture += sigma0 Gamma_g/Gamma sqrt(E0/E) psi(x, xi)
        total   += sigma0 psi(x, xi)

    on top of total = sigma_p. A level is added only within
    |E - E0| < 100 (Gamma + Delta): beyond that its wing is below 1e-4 of
    its peak.

    Args:
        energy: increasing energy grid (eV).
        e0, gamma_n: from sample_ladder (one spin sequence).
        gamma_g: radiative width (eV), the same for every level.
        g: statistical spin factor (2J+1)/(2(2I+1)).
        temperature: K.
        sigma_p: potential scattering (b).
    """
    e = np.asarray(energy, dtype=float)
    cap = np.zeros_like(e)
    tot = np.full_like(e, float(sigma_p))
    kt = K_BOLTZMANN * temperature
    for er, gn in zip(np.asarray(e0, float), np.asarray(gamma_n, float)):
        gam = gn + gamma_g
        dop = math.sqrt(4.0 * er * kt / awr)
        w = 100.0 * (gam + dop)
        i0, i1 = np.searchsorted(e, [er - w, er + w])
        if i1 <= i0:
            continue
        k0 = float(wavenumber(er, awr))
        s0 = 4.0 * math.pi / k0 ** 2 * g * gn / gam
        ee = e[i0:i1]
        psi, _ = psi_chi(2.0 * (ee - er) / gam, gam / dop)
        cap[i0:i1] += s0 * gamma_g / gam * np.sqrt(er / ee) * psi
        tot[i0:i1] += s0 * psi
    return cap, tot


def probability_table(sigma_t, sigma_c, weight, n_bands=20):
    """Bin pointwise data by the total cross section.

    Band edges are n_bands + 1 points evenly spaced in ln sigma_t from its
    minimum to its maximum (the last edge included in the last band). Each
    band's p is its share of the weight; sigma_t and sigma_c are
    weight-averaged within it. Empty bands are dropped.

    Returns:
        (p, sigma_t, sigma_c) as numpy arrays, sum p = 1.
    """
    st = np.asarray(sigma_t, dtype=float)
    sc = np.asarray(sigma_c, dtype=float)
    w = np.asarray(weight, dtype=float)
    edges = np.geomspace(st.min(), st.max(), n_bands + 1)
    band = np.clip(np.searchsorted(edges, st, side="right") - 1, 0,
                   n_bands - 1)
    W = np.bincount(band, w, n_bands)
    T = np.bincount(band, w * st, n_bands)
    C = np.bincount(band, w * sc, n_bands)
    k = W > 0
    return W[k] / W.sum(), T[k] / W[k], C[k] / W[k]


def table_shielding(p, sigma_t, sigma_c, sigma_p, sigma0s, betas):
    """Shielded capture and group flux from a probability table.

    phi_b = sum_n beta_n (sigma_p + sigma0_n)/(sigma_t,b + sigma0_n);
    capture = sum_b p_b sigma_c,b phi_b / sum_b p_b phi_b.

    Returns:
        (capture, phi) with phi = sum_b p_b phi_b (1 without resonances).
    """
    p = np.asarray(p, dtype=float)
    st = np.asarray(sigma_t, dtype=float)
    sc = np.asarray(sigma_c, dtype=float)
    phi = sum(b * (sigma_p + s) / (st + s) for s, b in zip(sigma0s, betas))
    f = float(np.sum(p * phi))
    return float(np.sum(p * sc * phi)) / f, f


# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
u8 = data["nuclides"]["U238"]
print("U-238 average parameters:", u8["unresolved"])
a = 0.123 * 238 ** (1 / 3) + 0.08
print("channel radius (1e-12 cm):", round(a, 4))
rng = np.random.default_rng(1)
x = 20.5 * np.sqrt(-(4 / math.pi) * np.log(1 - rng.random(5000)))
print("5000 Wigner spacings of D = 20.5 eV: mean", round(x.mean(), 2),
      "eV, below 2 eV:", round(float(np.mean(x < 2.05)) * 100, 2), "%")
