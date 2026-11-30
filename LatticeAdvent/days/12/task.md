On Day 5 we shielded U-238 with the narrow-resonance (NR) flux. It rests on one assumption: after a single collision, with any nucleus, the neutron is far outside the resonance. For hydrogen and oxygen this is true. For U-238 itself it is not. A neutron loses at most 1.7 % of its energy in a collision with U-238 (Day 7), and the 6.67 eV resonance is wider than that. One collision takes away at most 6.67 × 0.017 = 0.11 eV, and on average only half of that. But the resonance cross section is much larger than the potential scattering over about 1.1 eV, its practical width Γ√(σ₀/σ\_p) = 0.0245 eV × √(24 000 b / 11.3 b). So a neutron that scatters on U-238 inside the resonance mostly lands inside it again, and NR fails. Today we compare NR with an exact slowing-down solution, and fix NR with one parameter: Goldstein and Cohen's λ.

Everything is per U-238 atom, in a homogeneous mixture with a background σ₀, at 900 K. The exact answer comes from a given solver:

`E, phi, xs = slowing_down_exact(u8, 900.0, sigma0, bounds=bounds)`

Here u8 = data\["nuclides"\]\["U238"\] is U-238's entry in our evaluation, with its resonance parameters (Day 2), and the starter code defines it. The solver solves the slowing-down equation of Day 7 pointwise between 3 and 1000 eV: the background is treated as an NR moderator, so its scattering source is σ₀/E, as if the flux above the resonance were 1/E, while U-238's own elastic scattering is followed exactly, from E up to E/α. It returns an ascending energy grid that holds every group boundary, the exact flux on that grid, and the pointwise cross sections of U-238 (`xs["capture"]`, `xs["fission"]`, `xs["total"]`). Theory explains how it works.

The starter code already imports what you need. `group_average` is Day 4's weighted group average.

```python
import math
import numpy as np
from advent.helpers import slowing_down_exact
from advent.reference.day04 import group_average
```

### Step 1: Two limits and one interpolation

Write the scattering of the absorber as σ\_s = σ\_t − σ\_a. There are two limits.

- **Narrow resonance (NR).** One collision with the absorber removes the neutron from the resonance. The neutrons that come in were scattered far above it, by the background and by the absorber's potential scattering σ\_p.
- **Wide resonance (WR).** The absorber is infinitely heavy, so its scattering does not change the energy of the neutron. A collision with it neither removes a neutron from the resonance nor brings one in.

Goldstein and Cohen's **intermediate resonance** (IR) puts a factor λ on the absorber's scattering, between the two limits:

$$\varphi_\text{NR} = \frac{\sigma_p + \sigma_0}{E\,(\sigma_t + \sigma_0)},\qquad \varphi_\text{WR} = \frac{\sigma_0}{E\,(\sigma_a + \sigma_0)},\qquad \varphi_\text{IR} = \frac{\lambda\sigma_p + \sigma_0}{E\,(\sigma_a + \lambda\sigma_s + \sigma_0)}.$$

λ = 1 is NR, and λ = 0 is WR.

```python
def ir_flux(energy, xs, sigma0, lam, sigma_p):
    """Goldstein-Cohen intermediate-resonance flux.

    Parameters
    ----------
    energy : numpy.ndarray
        Energies in eV.
    xs : dict
        Pointwise cross sections of the absorber in b, on energy:
        "capture", "fission" and "total".
    sigma0 : float
        Background cross section per absorber atom in b.
    lam : float
        lambda of the absorber, from 0 (WR) to 1 (NR).
    sigma_p : float
        Potential scattering of the absorber in b.

    Returns
    -------
    numpy.ndarray
        phi(E) per unit energy, one value per energy.
    """
    pass
```

### Step 2: Group values with the IR flux

The group value is Day 4's `group_average` of `xs[reaction]`, with the IR flux as the weight. This repeats Day 4, so it is given. `lam` can be one number, or one value per group. With λ = 1 you get Day 5's Bondarenko value.

```python
def ir_group(energy, xs, bounds, sigma0, lam, sigma_p, reaction="capture"):
    """Group averages with the IR flux as the weight (given).

    Parameters
    ----------
    energy : numpy.ndarray
        Ascending energy grid in eV that contains every group boundary.
    xs : dict
        Pointwise cross sections of the absorber in b, on energy.
    bounds : numpy.ndarray
        Group boundaries in eV, descending.
    sigma0 : float
        Background cross section per absorber atom in b.
    lam : float or numpy.ndarray
        lambda, one number or one value per group.
    sigma_p : float
        Potential scattering of the absorber in b.
    reaction : str, optional
        The reaction to average. Default "capture".

    Returns
    -------
    numpy.ndarray
        One group value in b per group.
    """
    bounds = np.asarray(bounds, dtype=float)
    lams = np.broadcast_to(np.asarray(lam, dtype=float), (len(bounds) - 1,))
    out = np.empty(len(bounds) - 1)
    for g in range(len(bounds) - 1):
        phi = ir_flux(energy, xs, sigma0, lams[g], sigma_p)
        out[g] = group_average(energy, xs[reaction], bounds[g:g + 2], phi)[0]
    return out
```

### Step 3: Fit λ to the exact flux

The exact group capture is the same average, with the exact flux as the weight: `group_average(E, xs["capture"], bounds, phi)[g]`. The function below finds the λ between 0 and 1 whose IR value equals this target.

Why is this value exact, with no self-shielding step? Self-shielding is the dip of the flux where σ\_t is large. The pointwise solution already contains that dip, so the average of σ\_c with this flux is the shielded group value: no σ₀ table, and no NR or IR assumption. Then why not always do this? Because it is a fine-grid slowing-down calculation for one material, one temperature and one background. A library cannot repeat it for every cell. So it stores group values made with an assumed flux shape (NR or IR) and looks them up by σ₀. Here we solve the exact problem once, in a homogeneous mixture, only to find the λ that makes the assumed shape right. (Some codes do solve a pointwise flux in every cell, at a higher cost.)

Like `linearize` on Day 2, this function is a standard root search, so it is given. The IR value changes smoothly with λ, so it uses bisection on f(λ) = IR value − target. It starts with λ = 0 and λ = 1, halves the interval `iterations` times, and each time keeps the half where f changes sign. If f has the same sign at both ends, no λ reaches the target, and it returns the end with the smaller miss.

```python
def fit_lambda(energy, xs, bounds, group, sigma0, sigma_p, target,
               reaction="capture", iterations=40):
    """lambda whose IR group value equals a target.

    Parameters
    ----------
    energy, xs, bounds, sigma0, sigma_p, reaction
        As in ir_group.
    group : int
        Index of the group to fit.
    target : float
        The group value to reach in b, e.g. from the exact flux.
    iterations : int, optional
        Number of bisection steps. Default 40.

    Returns
    -------
    float
        lambda in [0, 1]; the closer end if no lambda reaches the target.
    """
    b = np.asarray(bounds, dtype=float)[group:group + 2]

    def miss(lam):
        return ir_group(energy, xs, b, sigma0, lam, sigma_p, reaction)[0] - target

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
```

### Step 4: The background of a mixture

In a real material, σ₀ is the potential scattering of the other nuclides, per absorber atom. A collision with a nuclide that leaves the neutron inside the resonance should not count fully, so each nuclide m is counted with its own λ\_m:

$$\sigma_0 = \frac{1}{N_r}\sum_{m \neq r} N_m\,\lambda_m\,\sigma_{p,m},\qquad \sigma_{p,m} = 4\pi a_m^2.$$

Here r is the absorber and a\_m is the scattering radius of nuclide m (`data["nuclides"][m]["ap"]`).

```python
def background_sigma0(N, absorber, lam, data):
    """Background cross section of a mixture per absorber atom.

    Parameters
    ----------
    N : dict
        Number densities of one material, {nuclide: 1/(b cm)}.
    absorber : str
        The nuclide being shielded, e.g. "U238".
    lam : dict
        {nuclide: lambda}; a nuclide not listed counts with 1 (NR).
    data : dict
        The evaluation (for the scattering radii).

    Returns
    -------
    float
        sigma0 in b.
    """
    pass
```

### What you should see

U-238 in UO₂ has σ₀ ≈ 8 b, almost all from oxygen. For the 6.67 eV group at this σ₀, your fit gives λ ≈ 0.05.

This 0.05 is not a value for the k-meter. It belongs to one group at one σ₀: homogeneous UO₂, with no escape from a rod. In the pin, σ₀ is 62 b, and a fit there gives a different λ in each group, from 0 to 0.9. The point of the fit is to see how λ is found and how much it changes, not to get one number for every case.

A library cannot fit λ to the answer of each problem. WIMS publishes one value, λ = 0.2, for every heavy nuclide in every group. It is the only openly published value, so the k-meter uses it from now on. Today showed how such a λ could be obtained.

With λ = 0.2, the effective resonance integral of the pin goes from 21.6 b (NR) to 22.8 b, and **k∞ = 1.3679**, 388 pcm below Day 11.
