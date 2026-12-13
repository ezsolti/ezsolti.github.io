Until now, the rod was alone in an infinite volume of water. But our rod has neighbours, 1.26 cm away. For resonance self-shielding, only the neutrons at a resonance energy matter, and a neutron keeps its energy only until its next collision. So what matters today is the uncollided path. A neutron that escapes from one rod at a resonance energy can often cross the thin water layer without a collision and enter the next rod. It arrives at the same energy, where U-238 has the same large cross section. This is the only new effect today. A neutron that collides in the water loses on average half of its energy on hydrogen, so it leaves the resonance. The neutrons that slow down in the water and then enter a rod are Day 14's flow from the moderator, which is already counted. The uncollided path also works the other way: fewer neutrons from the water reach a rod, because in some directions other rods are in the way. So the resonances are shielded more. The fraction of escaping neutrons that enter another rod without a collision is the **Dancoff correction** C. It changes k∞ more than any day since Day 5.

Everything stays per U-238 atom, with λ = 0.2 and Day 14's exact escape. In the resonance range, the cross section of the water is its potential scattering, and for C the fuel is treated as black. `lattice_dancoff(r, pitch, sigma_m)` gives the exact C, by Carlvik's direct method (Theory).

The starter code already imports what you need. The one-line formulas of Steps 1 and 3 are given:

```python
import math
import numpy as np
from advent.helpers import cylinder_escape, lattice_dancoff
from advent.reference.day12 import sigma_p

moderator_sigma = lambda N, data: sum(n * sigma_p(data["nuclides"][m]) for m, n in N.items())   # Step 1
lattice_escape = lambda p, x, C: np.asarray(p) * (1 - C) / (1 - C * (1 - np.asarray(x) * np.asarray(p)))   # Step 3
```

### Step 1: The cross section of the moderator

In the resonance range, the water only scatters, with the potential cross sections of its nuclides:

$$\Sigma_m = \sum_m N_m\,4\pi a_m^2.$$

This is the one-line `moderator_sigma(N, data)` in the starter code (`sigma_p` is 4πa² from Day 12). For our water it is 1.058 cm⁻¹, a mean free path of 9.5 mm. The water between two rods is at least 4.4 mm thick along the line of centres, and 9.6 mm across the diagonal. So many neutrons cross it without a collision.

### Step 2: Sauer's approximation

Sauer wrote C as an attenuation over the mean chord of the moderator, ℓ̄\_m = 4V\_m/S, where V\_m is the water volume per cell and S the surface of the rod. A geometric index τ accounts for the fact that the shortest path between rods is shorter than that mean chord. With x = Σ\_mℓ̄\_m and y = r/d (d is the pitch),

$$C = \frac{e^{-\tau x}}{1 + (1 - \tau)\,x},\qquad \tau = \frac{\pi}{2}\,\frac{y\,(1 - 2y)}{1 - \pi y^2} - 0.08\ \text{(square)},\quad \tau = \frac{\pi}{2}\,\frac{y\,(1-2y)}{\sqrt3/2 - \pi y^2} - 0.12\ \text{(hexagonal)}.$$

A square cell has the area d², and a hexagonal cell (√3/2)d².

```python
def sauer_dancoff(r, pitch, sigma_m, lattice="square"):
    """Sauer's approximation of the Dancoff correction.

    Parameters
    ----------
    r : float
        Radius of the rod in cm.
    pitch : float
        Pitch of the lattice in cm.
    sigma_m : float
        Macroscopic cross section of the moderator in 1/cm.
    lattice : str, optional
        "square" (default) or "hex".

    Returns
    -------
    float
        The Dancoff correction C.
    """
    pass
```

### Step 3: Escape into the moderator of a lattice

A neutron born in the rod escapes with probability P. Then, with probability 1 − C, it collides in the water. With probability C it enters another rod. It crosses that rod without a collision with probability T = 1 − Σℓ̄P (Day 14's chord relation, solved for T), and then the same can happen again. Summing the series gives

$$P_\text{FM} = P\,(1 - C)\,\big[1 + CT + (CT)^2 + \dots\big] = \frac{P\,(1 - C)}{1 - C\,(1 - \Sigma\bar\ell\,P)}.$$

This is the one-line `lattice_escape(p, x, C)` in the starter code, with x = Σℓ̄ of the rod. With Wigner's P it stays rational, (1 − C)/(x + 1 − C). That is Wigner's approximation with Σ\_e = (1 − C)/ℓ̄: the textbook escape term corrected with the lattice effect.

### What you should see

Sauer gives C = 0.298 for our cell, and Carlvik's exact Dancoff correction value is 0.301. So about 30 % of the neutrons that leave a rod enter the next one without a collision in the water. Fewer neutrons from the water reach the fuel, and the captures between 1000 and 3 eV fall by 16 %.

In the k-meter (200–3 eV), the resonance integral falls from 25.7 to 22.5 b, and **k∞ = 1.3720**, 2717 pcm above Day 15. The resonances are now shielded in the lattice, not in an isolated rod.
