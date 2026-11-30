import math
import numpy as np
from advent.data import K_BOLTZMANN
from advent.reference.day02 import wavenumber
from advent.reference.day03 import psi_chi


def penetrability(l, energy, awr, radius):
    """Penetrability factor v_l(E) of the centrifugal barrier.

    Parameters
    ----------
    l : int
        Orbital angular momentum, 0 or 1.
    energy : numpy.ndarray
        Neutron energies in eV.
    awr : float
        Mass of the nucleus divided by the neutron mass.
    radius : float
        Channel radius a in 1e-12 cm (k from wavenumber is in 1e12 1/cm).

    Returns
    -------
    numpy.ndarray
        v_l(E), one value per energy.
    """
    pass


def sample_ladder(e_lo, e_hi, spacing, gn0, l, awr, radius, rng):
    """One random ladder of levels of one spin sequence.

    Parameters
    ----------
    e_lo, e_hi : float
        Energy range of the ladder in eV.
    spacing : float
        Mean spacing D_J of the sequence in eV.
    gn0 : float
        Mean reduced neutron width S_l * D_J in eV.
    l : int
        Orbital angular momentum of the sequence, 0 or 1.
    awr : float
        Mass of the nucleus divided by the neutron mass.
    radius : float
        Channel radius in 1e-12 cm.
    rng : numpy.random.Generator
        Random number generator.

    Returns
    -------
    e0 : numpy.ndarray
        Energies of the levels in eV, below e_hi.
    gamma_n : numpy.ndarray
        Their neutron widths in eV.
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
    """Doppler-broadened capture and total cross section of a ladder (given).

    Parameters
    ----------
    energy : numpy.ndarray
        Increasing energy grid in eV.
    e0, gamma_n : numpy.ndarray
        The ladder from sample_ladder.
    gamma_g : float
        Radiative width in eV, the same for every level.
    g : float
        Spin factor of the sequence.
    awr : float
        Mass of the nucleus divided by the neutron mass.
    temperature : float
        Temperature in K.
    sigma_p : float
        Potential scattering in b.

    Returns
    -------
    capture : numpy.ndarray
        Capture cross section in b on energy.
    total : numpy.ndarray
        Total cross section in b on energy.
    """
    e = np.asarray(energy, dtype=float)
    cap = np.zeros_like(e)
    tot = np.full_like(e, float(sigma_p))
    kt = K_BOLTZMANN * temperature
    for er, gn in zip(e0, gamma_n):
        gam = gn + gamma_g
        dop = math.sqrt(4.0 * er * kt / awr)
        w = 100.0 * (gam + dop)
        i0, i1 = np.searchsorted(e, [er - w, er + w])
        if i1 <= i0:
            continue
        s0 = 4.0 * math.pi / float(wavenumber(er, awr)) ** 2 * g * gn / gam
        ee = e[i0:i1]
        psi, _ = psi_chi(2.0 * (ee - er) / gam, gam / dop)
        cap[i0:i1] += s0 * gamma_g / gam * np.sqrt(er / ee) * psi
        tot[i0:i1] += s0 * psi
    return cap, tot


def probability_table(sigma_t, sigma_c, weight, n_bands=20):
    """Probability table of one group, binned by the total cross section.

    Parameters
    ----------
    sigma_t, sigma_c : numpy.ndarray
        Total and capture cross sections in b at the points of the group.
    weight : numpy.ndarray
        Weight of each point, e.g. 1/E times the width of its interval.
    n_bands : int, optional
        Number of bands. Default 20.

    Returns
    -------
    p : numpy.ndarray
        Probability of each non-empty band; they add up to 1.
    sigma_t : numpy.ndarray
        Band averages of the total cross section in b.
    sigma_c : numpy.ndarray
        Band averages of the capture cross section in b.
    """
    pass


def table_shielding(p, sigma_t, sigma_c, sigma_p, sigma0s, betas):
    """Shielded capture of a probability table with the NR flux.

    Parameters
    ----------
    p, sigma_t, sigma_c : numpy.ndarray
        The probability table from probability_table.
    sigma_p : float
        Potential scattering of the absorber in b.
    sigma0s : numpy.ndarray
        Backgrounds sigma_0,n of the terms in b.
    betas : numpy.ndarray
        Weights beta_n of the terms.

    Returns
    -------
    capture : float
        Shielded capture cross section in b.
    phi : float
        Group flux sum_b p_b phi_b.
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
