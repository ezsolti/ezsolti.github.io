"""Day 10 reference: bound hydrogen in water, Nelkin's scattering law.

In the incoherent Gaussian approximation the motion of a proton in water is
a sum of independent modes: free translation of the molecule (mass 18),
a hindered rotation and two vibrations, each an Einstein oscillator. The
asymmetric scattering law (NJOY's script-S, not the symmetric S that ENDF
tabulates; beta = (E' - E)/kT > 0 is a
gain) is the convolution of the modes:

    S(alpha, beta) = sum_k A_k S_t(alpha, beta - c_k),

where S_t is the Gaussian of the translation and (c_k, A_k) are the lines
of the oscillators combined. ``advent.helpers.law_kernel`` turns the lines
into sigma(E -> E').
"""

import math

import numpy as np

from advent.data import K_BOLTZMANN
from advent.helpers import ive

#: Lines below this amplitude are dropped.
TINY = 1e-12


def translation(alpha, beta, w):
    """Asymmetric law of free translation with mass 1/w (a free gas):

        S_t = exp(-(beta + w alpha)^2 / (4 w alpha)) / sqrt(4 pi w alpha).

    A Gaussian in beta with mean -w alpha (the recoil) and variance
    2 w alpha. Broadcasts alpha and beta.
    """
    a = np.asarray(alpha, dtype=float)
    b = np.asarray(beta, dtype=float)
    return np.exp(-(b + w * a) ** 2 / (4 * w * a)) / np.sqrt(4 * math.pi * w * a)


def oscillator(alpha, beta_i, w):
    """Lines of one Einstein oscillator of energy beta_i (in kT) and weight w.

    The neutron gains m quanta (m < 0: gives -m quanta), shift m beta_i,
    amplitude

        a_m = I_m(x) exp(-alpha lam - m beta_i / 2),
        lam = w / (beta_i tanh(beta_i/2)),  x = alpha w / (beta_i sinh(beta_i/2)),

    for m = -M..M, M = 20 + ceil(alpha lam + 8 sqrt(alpha lam)) (the lines
    have mean -alpha w / beta_i and variance alpha lam). exp(-alpha lam) is the
    Debye-Waller factor. Uses ive (I_m e^-x) to stay finite.

    Returns:
        (shifts, amplitudes): arrays, sum(amplitudes) = 1 and
        sum(shifts * amplitudes) = -w alpha.
    """
    lam = w / (beta_i * math.tanh(beta_i / 2))
    x = alpha * w / (beta_i * math.sinh(beta_i / 2))
    M = 20 + int(math.ceil(alpha * lam + 8 * math.sqrt(alpha * lam)))
    m = np.arange(-M, M + 1)
    a = ive(m, x) * np.exp(x - alpha * lam - m * beta_i / 2)
    return m * beta_i, a


def nelkin_lines(alpha, T, law):
    """All oscillators of ``law`` combined: every pair of lines adds its
    shifts and multiplies its amplitudes (the convolution of line spectra).
    Lines below TINY are dropped after each step.

    Args:
        alpha: scalar; T: temperature (K).
        law: data["thermal_laws"]["H_in_H2O"].

    Returns:
        (shifts, amplitudes) in beta units.
    """
    kt = K_BOLTZMANN * T
    c, amp = np.zeros(1), np.ones(1)
    for eps, w in law["oscillators"]:
        s, a = oscillator(alpha, eps / kt, w)
        keep = a > TINY
        c = (c[:, None] + s[keep][None, :]).ravel()
        amp = (amp[:, None] * a[keep][None, :]).ravel()
        keep = amp > TINY
        c, amp = c[keep], amp[keep]
    return c, amp


def nelkin_law(alpha, beta, T, law):
    """S(alpha, beta) of H in water: the translation convolved with the
    lines, sum_k A_k S_t(alpha, beta - c_k). Scalar alpha, array beta."""
    c, amp = nelkin_lines(alpha, T, law)
    b = np.asarray(beta, dtype=float)
    out = np.zeros_like(b)
    for ck, ak in zip(c, amp):
        out += ak * translation(alpha, b - ck, law["translation"])
    return out


# ---- Try it ------------------------------------------------------------
# This part runs on every Run, before the checks, so you can inspect values
# while the functions above are unfinished. print(...) and
# plot(x, {"label": y, ...}, logx=False, logy=False, title=None) show their
# output under the check list.
law = data["thermal_laws"]["H_in_H2O"]
T = cell["T_water"]
kT = K_BOLTZMANN * T
print("modes (energy eV, weight):", law["oscillators"], "translation", law["translation"])
print("rotation in units of kT: beta_i =", 0.06 / kT)

res = oscillator(2.0, 0.06 / kT, 8 / 18)
if res is not None:
    c, a = res
    print("rotation at alpha = 2: sum a =", a.sum(), " sum c a =", (c * a).sum(),
          " (expect 1 and", -8 / 18 * 2.0, ")")

beta = np.linspace(-30, 8, 1500)
curves = {}
for alpha in (0.5, 5.0):
    s = nelkin_law(alpha, beta, T, law)
    if s is not None:
        curves[f"alpha = {alpha}"] = np.maximum(s, 1e-12)
if curves:
    plot(beta, curves, logy=True, title="Your S(alpha, beta) of H in water")
