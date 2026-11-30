Day 8's free proton gas is wrong for water below about 1 eV. In water, the proton is tied to a molecule that moves as a whole, turns (a hindered rotation, with quanta of about 0.06 eV) and vibrates (bending at 0.205 eV, stretching at 0.48 eV). These quanta are as large as the energies of thermal neutrons (kT = 0.05 eV at 580 K), and that is why binding matters here and not at 1 MeV. A molecule takes or gives energy only in whole quanta. A neutron below 0.2 eV has less energy than one vibration quantum, so it cannot excite a vibration, and the water is too cold to give one: only e^(−ε/kT), about 2 % and 0.01 % of the molecules, are excited. For such a neutron the vibrations are frozen, and the proton moves with the rest of the molecule, as if it were heavier. A neutron of several eV can excite every mode, and the proton looks free again (Day 8). The wavelength tells the same story: at 0.05 eV a neutron's wavelength is 1.3 Å, longer than the O–H bond (0.96 Å), so the neutron sees the molecule, not a lone proton. Today we build the **scattering law** S(α, β) of a bound proton with Nelkin's model of water, one kind of motion (a "mode") at a time.

We still solve the balance of Days 8 and 9:

$$\Sigma_t(y)\,\phi(y)=\int_0^\infty\Sigma_s(y'\to y)\,\phi(y')\,dy' .\tag{1}$$

Today changes only the kernel Σ\_s(y′→y) on the right. Day 8 took it from a free gas of protons; today it comes from a model of the molecule. Detailed balance still holds, so without absorption the spectrum still ends as the Maxwellian at the temperature of the water. Binding changes how fast the neutrons get there, not where they end.

Two variables describe a collision. β = (E′ − E)/kT = y′ − y is the energy transfer, in the y = E/kT of Day 8; it is positive when the neutron gains energy. α is the momentum transfer, made dimensionless with AkT (Theory gives it in terms of E, E′ and the angle). The scattering law S(α, β) tells how likely each pair (α, β) is.

Nelkin's model is a short list of the ways in which the proton can move, each with an energy and a weight. Everything else today is a general recipe, the incoherent Gaussian approximation, that turns any such list into S(α, β). Duderstadt and Hamilton give the same recipe, starting from the frequency spectrum ρ(ω) of the proton's motion. Nelkin's ρ is simply one free translation plus three sharp lines.

The model is `law = data["thermal_laws"]["H_in_H2O"]`. `law["translation"]` is the weight w\_t = 1/18 of the free motion of the whole molecule. `law["oscillators"]` lists `[ε (eV), w]` for the hindered rotation `[0.06, 8/18]` and for the two vibrations `[0.205, 3/18]` and `[0.48, 6/18]`. A weight is w = 1/M, where M is the mass, in neutron masses, that the proton seems to have in that mode. The translation moves the whole molecule, so M = 18 and w\_t = 1/18. Nelkin gives the other modes as effective masses too, worked out from the moments of inertia and the normal vibrations of the molecule. The rounded weights here are those of the ENDF/B-VI evaluation of H in H₂O, which kept Nelkin's modes; Nelkin's own masses differ slightly (Theory). The four weights add up to 1: a neutron fast enough to excite every mode hits a proton of mass 1, and each mode takes the share w of its recoil.

The starter code already imports what you need. `ive(m, x)` is the scaled Bessel function I\_m(κ)e^(−κ).

```python
import math
import numpy as np
from advent.data import K_BOLTZMANN
from advent.helpers import ive

TINY = 1e-12   # lines below this amplitude are dropped (Step 3)

translation = lambda alpha, beta, w: np.exp(-(beta + w * alpha) ** 2 / (4 * w * alpha)) / np.sqrt(4 * math.pi * w * alpha)   # Step 1
```

### Step 1: Free translation

The molecule as a whole moves freely, like a gas of mass 1/w. Its law is a Gaussian in β. The centre, −wα, is the recoil of that mass. The variance, 2wα, comes from its thermal motion:

$$S_t(\alpha,\beta) = \frac{1}{\sqrt{4\pi w\alpha}}\exp\left(-\frac{(\beta + w\alpha)^2}{4w\alpha}\right).$$

With w = 1, this is the free proton gas of Day 8. This is the one-line `translation(alpha, beta, w)` in the starter code.

Why the w? α is defined with the mass of the proton (A = 1 in Theory), because every mode is seen by the same proton. A free body of mass M = 1/w feels only α/M = wα of that momentum transfer, and in that variable its law is exactly Day 8's free gas. If α is defined with the mass of the moving body itself, as for a single free gas, the w disappears. Both are the same law.

### Step 2: One oscillator

A vibration of energy ε can only take or give whole quanta, β\_i = ε/kT. So its law is not smooth but a set of **lines** at β = mβ\_i, for m = …, −2, −1, 0, 1, 2, …, with the amplitudes

$$a_m = I_m(\kappa)\,e^{-\alpha\lambda}\,e^{-m\beta_i/2},\qquad \lambda = \frac{w}{\beta_i\tanh(\beta_i/2)},\qquad \kappa = \frac{\alpha w}{\beta_i\sinh(\beta_i/2)}.$$

Each factor has a meaning. e^(−αλ) is the Debye–Waller factor: the chance that the oscillator takes or gives no quantum at all. It falls with α: a hard kick (large momentum transfer) rarely leaves the oscillator untouched. The Bessel function I\_m(κ) says how likely m quanta are; κ grows with α, so a harder kick exchanges more quanta. The factor e^(−mβ\_i/2) makes it more likely that the neutron loses a quantum (m < 0) than gains one (m > 0). Since I\_−m = I\_m, a\_−m = e^(mβ\_i) a\_m: this is detailed balance, line by line. This is the formula in Nelkin's paper: for an isotropic harmonic oscillator, the law is a sum over the quanta exchanged with Bessel-function weights (Zemach and Glauber, 1956). Nelkin writes it with the effective mass M = 1/w and the quantum ħω = ε.

Two practical points. I\_m(κ) alone overflows for large κ, so compute a\_m = `ive(m, x)` · e^(κ − αλ − mβ\_i/2). And you need a finite range of m. The lines are centred near m = −αw/β\_i and spread over about √(αλ) quanta, so take m from −M to M with M = 20 + ⌈αλ + 8√(αλ)⌉.

```python
def oscillator(alpha, beta_i, w):
    """Lines of one Einstein oscillator.

    Parameters
    ----------
    alpha : float
        Momentum transfer.
    beta_i : float
        Energy of one quantum in units of kT.
    w : float
        Weight of the oscillator (inverse mass of the mode).

    Returns
    -------
    shifts : numpy.ndarray
        The energy transfers m * beta_i of the lines, m = -M..M.
    amplitudes : numpy.ndarray
        The amplitudes a_m of the lines.
    """
    pass
```

Two sum rules check it. The amplitudes add up to 1: something always happens. And Σ mβ\_i a\_m = −wα: on average, the neutron loses the recoil energy of the mode's own mass.

### Step 3: All oscillators together

The modes are independent, so their laws combine by convolution. For line spectra this is simple: every line of one oscillator pairs with every line of the next one. The shifts add and the amplitudes multiply.

Start from one line, at zero shift with amplitude 1. For each oscillator, form all pairs with `c[:, None] + s[None, :]` and `amp[:, None] * a[None, :]`, and flatten the result. Drop the amplitudes below `TINY` before and after each pairing, or the arrays grow very fast at large α.

```python
def nelkin_lines(alpha, T, law):
    """Lines of all oscillators of the law, combined.

    Parameters
    ----------
    alpha : float
        Momentum transfer.
    T : float
        Temperature of the water in K.
    law : dict
        The model, data["thermal_laws"]["H_in_H2O"].

    Returns
    -------
    shifts : numpy.ndarray
        Energy transfers of the combined lines, in units of kT.
    amplitudes : numpy.ndarray
        Their amplitudes.
    """
    pass
```

The lines again add up to 1, and their mean shift is now −(1 − w\_t)α: the recoil of all oscillators together.

### Step 4: The scattering law

Last, the free motion of the molecule smears every line into a Gaussian. Put the translation of Step 1 on every line k, with its shift c\_k and amplitude A\_k:

$$S(\alpha,\beta) = \sum_k A_k\,S_t(\alpha,\ \beta - c_k),\qquad w = w_t.$$

```python
def nelkin_law(alpha, beta, T, law):
    """Scattering law S(alpha, beta) of hydrogen in water (Nelkin).

    Parameters
    ----------
    alpha : float
        Momentum transfer.
    beta : numpy.ndarray
        Energy transfers in units of kT.
    T : float
        Temperature of the water in K.
    law : dict
        The model, data["thermal_laws"]["H_in_H2O"].

    Returns
    -------
    numpy.ndarray
        S(alpha, beta), one value per beta.
    """
    pass
```

The mean energy transfer is now ∫βS dβ = −α: the recoil of a free proton, shared among the modes. Every scattering law obeys this, whatever binds the proton. From here the work is bookkeeping, so it is given: `law_kernel` turns your law into the kernel σ(E→E′), and Day 8's `group_transfer` turns the kernel into the thermal matrix.

### What you should see

The law has peaks at the rotation quanta (0.06 eV is 1.2 kT at 580 K), and on the gain side (β > 0) they are smaller by e^(−β). At large α the bound law looks like a ragged comb. It is not noise: every tooth is one combination of quanta (m rotation quanta, plus vibration quanta), and each is smeared by the narrow Gaussian of the molecule's translation. The comb comes from Nelkin's single rotation line. Real water has a band of rotation energies, which smooths the comb into a hump. Bound hydrogen scatters 54 b at 0.0253 eV and 580 K (free gas 38 b), and returns to the free 20.4 b at 4 eV. A neutron of 0.1 eV either keeps its energy, in a sharp peak because the whole molecule recoils, or it exchanges a rotation quantum. It almost never excites a vibration.

The transfer matrix of bound hydrogen sits next to the free gas of Day 8, with the thermal cut at 4 eV marked. Both scatter up, but only to nearby groups: a neutron in the lowest group can go a few groups up, but never back to the fast groups above the cut.

The cell spectrum gets 5–10 % harder around 0.3–0.6 eV. But k∞ moves by only **−3 pcm** from Day 8 (U-235 fission 307 b instead of 312 b). Why so little, after so much physics? Because almost every absorber in the cell, fuel and water alike, goes nearly as 1/v: a harder spectrum lowers all their absorption rates by the same factor, so their ratios, and k∞, hardly move. Binding matters for absorbers that are not 1/v, such as the Pu-239 resonance at 0.3 eV, and Day 11 shows such a case.
