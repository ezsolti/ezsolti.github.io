Our evaluation lists U-238's resonances up to 189.6 eV, and then it stops. Above that, it gives only a smooth capture cross section, without resonances. But the resonances go on, about every 20 eV, up to tens of keV. At high energies they cannot be measured one by one, because the energy resolution of the measurements is coarser than the distance between the resonances. This energy range is called the **unresolved resonance range** (URR). Better measurements move its lower limit up: in ENDF/B-VIII.0, the resolved resonances of U-238 go up to 20 keV. In the URR, only the averages of the resonances can be measured: the mean spacing D, the mean radiative width Γ\_γ, and the strength functions S\_ℓ, which say how strongly neutrons with orbital momentum ℓ couple to the levels. Today we turn these averages back into resonances, by sampling, and shield them. The method is the one of NJOY's PURR module. From today on, the k-meter has U-238's resonance capture up to 100 keV.

The parameters are in `data["nuclides"]["U238"]["unresolved"]`: D₀ = 20.5 eV, Γ\_γ = 23 meV, S₀ = 1.09 × 10⁻⁴ and S₁ = 1.54 × 10⁻⁴, valid from 200 eV to 100 keV. Each resonance is a state of the compound nucleus U-239 with a fixed orbital angular momentum ℓ of the incoming neutron (ℓ = 0 is called an s-wave, ℓ = 1 a p-wave, ℓ = 2 a d-wave, and so on) and a fixed total spin J, which combines ℓ, the neutron's spin ½ and the spin of the target. The resonances with the same ℓ and J form one spin sequence, with its own mean spacing and widths. The higher ℓ, the fewer neutrons reach the nucleus at low energy, so below 100 keV our evaluation keeps only s- and p-waves. U-238 has spin 0, so there are three spin sequences: s-waves (ℓ = 0, J = ½) and p-waves (ℓ = 1, J = ½ and J = 3/2). A sequence with spin J has the spacing D\_J = 2D₀/(2J+1) and the spin factor g\_J = (2J+1)/2.

The starter code already imports what you need. `wavenumber` is Day 2's k(E), and `psi_chi` is Day 3's Doppler line shape.

```python
import math
import numpy as np
from advent.data import K_BOLTZMANN
from advent.reference.day02 import wavenumber
from advent.reference.day03 import psi_chi
```

### Step 1: Penetrability

A neutron with orbital momentum ℓ must get through the centrifugal barrier to reach the nucleus. This enters the neutron width as a penetrability factor v\_ℓ:

$$\Gamma_n = \Gamma_n^{\ell}\,\sqrt{E}\;v_\ell(E),\qquad v_0 = 1,\qquad v_1 = \frac{x}{1+x},\quad x = (ka)^2.$$

Γ\_n^ℓ is the reduced width, and a = 0.123A^(1/3) + 0.08 (in 10⁻¹² cm) is the channel radius. At 1 keV, x ≈ 0.01: very few p-wave neutrons reach the nucleus. At 100 keV, x ≈ 1.

```python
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
```

### Step 2: A ladder

A ladder is one random set of levels with the right statistics. Two rules define it.

- **Spacings.** Neighbouring levels of one sequence repel each other, so small spacings are rare. The spacings follow Wigner's distribution, which is zero at s = 0. To sample a spacing d from a uniform random number u, invert its cumulative distribution:

$$p(s)\,ds = \frac{\pi}{2}\,s\,e^{-\pi s^2/4}\,ds,\qquad s = d/D,\qquad d = D\sqrt{-\tfrac{4}{\pi}\ln(1-u)}.$$

- **Widths.** The reduced neutron widths follow the Porter–Thomas distribution: chi-squared with one degree of freedom, with mean S\_ℓD\_J. So level i gets Γ\_n,i = S\_ℓD\_J √E\_i v\_ℓ(E\_i) y\_i, where y\_i is a chi-squared number with mean 1. The argument `gn0` is the mean reduced width S\_ℓD\_J.

The function below does both. It uses your `penetrability` from Step 1. It draws the random numbers in a fixed order, so that the same seed always gives the same ladder: first the uniform numbers u for the spacings, then the chi-squared numbers y for the widths. The first level is at e\_lo + Du₀, and each next level is one Wigner spacing further.

```python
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
```

### Step 3: Cross sections of a ladder

Each level is a Doppler-broadened SLBW resonance, exactly as on Days 2 and 3, with Γ = Γ\_n + Γ\_γ and peak σ₀ = (4π/k₀²)gΓ\_n/Γ:

$$\sigma_c(E) \mathrel{+}= \sigma_0\,\frac{\Gamma_\gamma}{\Gamma}\sqrt{\frac{E_0}{E}}\;\psi(x,\zeta),\qquad \sigma_t(E) \mathrel{+}= \sigma_0\,\psi(x,\zeta).$$

The total starts from the potential scattering σ\_p. You wrote this on Day 3, so the function is given. It adds each level only within |E − E₀| < 100(Γ + Δ), where its wings are still above 10⁻⁴ of its peak.

```python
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
```

### Step 4: The probability table

A ladder is not the real cross section, only one with the right statistics. So the energies of its resonances have no meaning. Only the **distribution** of the cross section values inside a group has a meaning: in what fraction of the group the total cross section σ\_t has a given value, and what the capture cross section σ\_c is on average at those energies. A probability table stores exactly this.

Sort the points into bands by their σ\_t. Use n\_bands + 1 band edges, evenly spaced in ln σ\_t from the smallest to the largest value. Weight every point with the lethargy weight w = 1/E. Then each band b gets a probability and two average cross sections:

$$p_b = \frac{\sum_{i \in b} w_i}{\sum_i w_i},\qquad \sigma_{x,b} = \frac{\sum_{i\in b} w_i\,\sigma_{x,i}}{\sum_{i\in b} w_i},\quad x = t, c.$$

Drop the empty bands.

```python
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
```

The table keeps the dilute average exactly: Σ p\_b σ\_c,b is the weighted average of σ\_c over the group.

### Step 5: Shielding with a table

Inside a band b the total cross section has one value, σ\_t,b, so the NR flux of Day 5 is one number per band, φ\_b. Today the rod is one homogeneous mixture with one background σ₀. From Day 17 on, the escape probability of the rod is approximated by a sum of a few simple fractions (a rational approximation, Days 14–17). Each fraction n, which we call a term, has the form of a homogeneous mixture with its own background σ₀,n. So the flux in the rod is a weighted sum of the NR fluxes of these mixtures, with weights β\_n that add up to 1. Day 17 uses `table_shielding` again, so it already takes a list of terms today. Today the list has one term: its background is the σ₀ of the mixture, and its weight is β = 1. In the formulas, b runs over the bands of the table and n over the terms:

$$\phi_b = \sum_n \beta_n\,\frac{\sigma_p + \sigma_{0,n}}{\sigma_{t,b} + \sigma_{0,n}},\qquad \bar\sigma_c = \frac{\sum_b p_b\,\sigma_{c,b}\,\phi_b}{\sum_b p_b\,\phi_b}.$$

Above 200 eV the levels are much narrower than the energy a neutron loses on U-238, so NR is right here, and λ (Day 12) is not needed.

```python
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
```

### What you should see

The k-meter builds one table per group from 200 eV to 100 keV and shields it at the rod's σ₀ = 62 b. Every group is within 15 % of ENDF/B-VIII.0. The smooth cross section was up to 36 % too low.

The resonance integral grows from 22.8 b to 24.5 b, and **k∞ = 1.3410**, 1464 pcm below Day 12. Better data changed k by almost 1.5 %. So the earlier, better-looking k values must have contained errors that cancelled.
