Since Day 2, the fuel rod has entered the calculation only through one extra term in the background cross section σ₀: the term 1/(Nℓ̄), where N is the U-238 atom density and ℓ̄ is the mean chord length of the rod (Step 1). Today we derive this term. A neutron in the fuel at a resonance energy E got there in one of two ways. Either it was scattered to E by a collision in the fuel, or it slowed down to E in the moderator and then flew into the fuel. We consider only one fuel rod, in an infinite moderator, with no other fuel rods around it. Fission happens only in this rod, so every neutron that flies into the fuel from the moderator has escaped from this same rod before. Both flows, out of the rod and into it, are therefore described by one property of the rod: its escape probability P, the probability that a neutron born in the rod leaves it without a collision. Step 3 and the Theory show how. In Wigner's rational approximation, P = 1/(1 + Σ\_tℓ̄) (Step 2). Day 1 used the non-escape probability, 1 − P. With this P, the flux in the fuel has the same form as in an infinite homogeneous mixture, with 1/(Nℓ̄) added to the background cross section. Here Σ\_e = 1/ℓ̄ is the escape cross section of the rod, and 1/(Nℓ̄) = Σ\_e/N is the same per U-238 atom. The usual background comes from the other nuclides in the fuel, such as oxygen. The extra term describes the neutrons that escape from the rod into the moderator. So a rod can use the same shielding tables as a homogeneous mixture. The exact escape probability of a cylinder needs an integral over all straight paths through the rod (Theory). It is given in the starter code. Using it instead of Wigner's approximation lowers k∞ by about 950 pcm.

All cross sections and resonance integrals today are per U-238 atom. The rod has radius `cell["r_fuel"]`. The flux in the moderator is 1/E, and the rod does not change it. `cylinder_escape(sigma_t, r)` gives the exact escape probability of a cylinder of radius r for a macroscopic total cross section Σ\_t in 1/cm.

The starter code already imports what you need. The two one-line formulas of Steps 1 and 2, and the integral of Step 4, are given:

```python
import math
import numpy as np
from advent.helpers import cylinder_escape, slowing_down_exact
from advent.pointwise import pointwise

mean_chord = lambda volume, surface: 4 * volume / surface   # Step 1
wigner_escape = lambda sigma_t, lbar: 1 / (1 + np.asarray(sigma_t) * lbar)   # Step 2
```

### Step 1: The mean chord

The escape formulas below use one length of the body, its mean chord ℓ̄: the average length of a straight path across the body. For any convex body, Cauchy showed that

$$\bar\ell = \frac{4V}{S},$$

with V the volume and S the surface area. For a cylinder (per unit height, V = πr², S = 2πr) this is 2r. This is the one-line `mean_chord(volume, surface)` in the starter code.

### Step 2: Wigner's rational approximation

Take a neutron born at a random point in the body and flying in a random direction. Its escape probability P is easy to find in two limits. If Σ\_t ℓ̄ is small, the body is almost transparent and nearly every neutron gets out: P = 1. If Σ\_t ℓ̄ is large, the body is black: only the neutrons born within about one mean free path of the surface get out, and P = 1/(Σ\_t ℓ̄). Wigner's formula has both limits:

$$P_\text{W} = \frac{1}{1 + \Sigma_t\bar\ell}.$$

This is the one-line `wigner_escape(sigma_t, lbar)` in the starter code. Plot it together with `cylinder_escape` as a function of Σ\_t ℓ̄. At which Σ\_t ℓ̄ is Wigner's formula furthest from the exact value, and by how much?

### Step 3: The flux in the rod

The neutrons that collide in the fuel at energy E come from two sources.

- **The fuel itself.** Neutrons are scattered to energy E in the fuel. Per U-238 atom, this source is (λσ\_p + σ\_b)/E, in the IR form of Day 12, with σ\_b the background of the other fuel nuclides (the oxygen). A fraction P of these neutrons leaves the rod without another collision. The rest, 1 − P, have their next collision in the fuel.
- **The water.** Neutrons slow down to E in the water and then fly into the rod. Reciprocity (see Theory) gives their number: they cause Pσ\*/E collisions in the fuel per U-238 atom. This is P times the collision rate σ\*/E that the 1/E flux would cause if it were inside the fuel.

Here σ\* = σ\_a + λσ\_s + σ\_b is the IR total cross section per U-238 atom. The collision rate in the fuel equals the sum of the two sources, σ\*φ = (1 − P)(λσ\_p + σ\_b)/E + Pσ\*/E, so

$$\varphi(E) = \frac{(1 - P)\,(\lambda\sigma_p + \sigma_b) + P\,\sigma^*}{E\,\sigma^*},\qquad P = P(N_r\sigma^*).$$

The argument `escape` of `rod_flux` is a function: it takes the macroscopic total cross section N\_rσ\* in 1/cm and returns P. You will call `rod_flux` twice, once with Wigner's formula and once with the exact `cylinder_escape`.

```python
def rod_flux(energy, xs, N_r, sigma_b, lam, sigma_p, escape):
    """IR flux in a fuel rod in an infinite moderator with a 1/E flux.

    Parameters
    ----------
    energy : numpy.ndarray
        Energies in eV.
    xs : dict
        Pointwise cross sections of U-238 in b, on energy:
        "capture", "fission" and "total".
    N_r : float
        Number density of U-238 in the fuel in 1/(b cm).
    sigma_b : float
        Background of the other fuel nuclides per U-238 atom in b.
    lam : float
        lambda of U-238 (Day 12).
    sigma_p : float
        Potential scattering of U-238 in b.
    escape : callable
        Escape probability as a function of the macroscopic total
        cross section in 1/cm, e.g. lambda S: wigner_escape(S, lbar).

    Returns
    -------
    numpy.ndarray
        phi(E) per unit energy, one value per energy.
    """
    pass
```

Check three limits. With Wigner's P, the formula becomes exactly Day 12's IR flux with σ₀ = σ\_b + 1/(N\_r ℓ̄). This is where the 1/ℓ̄ term in Day 2's σ₀ comes from. With P = 0, no neutron enters or leaves the rod, and you get the flux of an infinite medium of fuel. With P = 1, you get the 1/E flux of the moderator.

### Step 4: The resonance integral

The resonance escape probability p depends on how many neutrons U-238 captures. Per U-238 atom, this is the resonance integral:

$$I = \int_{E_\text{low}}^{E_\text{high}} \sigma_c(E)\,\varphi(E)\,dE.$$

This is the trapezoidal rule of Day 4 over the grid points in \[E\_low, E\_high\], so it is given:

```python
def resonance_integral(energy, capture, phi, e_low, e_high):
    """Integral of capture * phi dE from e_low to e_high (given).

    Parameters
    ----------
    energy : numpy.ndarray
        Ascending energy grid in eV.
    capture, phi : numpy.ndarray
        Capture cross section in b and flux, on energy.
    e_low, e_high : float
        Limits of the integral in eV.

    Returns
    -------
    float
        The integral in b.
    """
    m = (energy >= e_low) & (energy <= e_high)
    f = capture[m] * phi[m]
    return float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(energy[m])))
```

### What you should see

For our rod, Σ\_t ℓ̄ goes from 0.36 between the resonances to 85 at the peak of the 6.67 eV resonance. So in the wings of the resonances it passes through the values around 2, where Wigner's error is largest. The exact P is larger than Wigner's, so more neutrons fly in from the water, and the captures in the resonance groups are 6–13 % higher.

The k-meter now uses the exact escape probability between 200 and 3 eV. The resonance integral goes up from 24.5 to 25.6 b, and **k∞ = 1.3239**, 963 pcm below Day 13. In a lattice, the neighbouring rods change this result again; Day 16 covers that.
