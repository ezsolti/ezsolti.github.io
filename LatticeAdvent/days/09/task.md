Yesterday we put the free-gas kernel into groups. Many textbooks call its hydrogen version the Wigner–Wilkins kernel. Today we use the second half of Wigner and Wilkins' 1944 work, the Wigner–Wilkins **equation**: for a gas of free protons (A = 1) with a 1/v absorber, the balance of the neutrons turns into two ordinary differential equations. Their solution is the exact spectrum, with no groups at all. We use it to see how absorption pushes the spectrum away from a Maxwellian, and to test Day 8's groups.

The balance is the equation of all the thermal days:

$$\Sigma_t(y)\,\phi(y)=\int_0^\infty\Sigma_s(y'\to y)\,\phi(y')\,dy' .\tag{1}$$

We use the y = E/kT of Day 8, count per hydrogen atom, and divide every cross section by σ\_free. Then s(y) = σ\_s/σ\_free is Day 8's Step 2 with A = 1, and the 1/v absorber is σ\_a/σ\_free = γ/√y, with γ = σ\_a(kT)/σ\_free. γ compares absorption with scattering at kT. For our smeared cell γ = 0.215. In these units, (1) reads

$$\Big[s(y) + \frac{\gamma}{\sqrt y}\Big]\phi(y) = \int_0^\infty K(y' \to y)\,\phi(y')\,dy',$$

where K is Day 8's hydrogen kernel in y. The left side is the neutrons that leave y, by scattering or by absorption. The right side is the neutrons that arrive at y by scattering, from every other energy.

The starter code already imports what you need. `s_free(y)` is s(y). `rk4(f, z0, y)` integrates z′ = f(y, z) on the grid y, starting from z0, and returns the solution at every point, one row per point. The left side of (1) is a one-liner:

```python
import math
import numpy as np
from advent.helpers import erf, rk4
from advent.reference.day09 import s_free

sigma_t = lambda y, gamma: s_free(y) + gamma / np.sqrt(y)   # left side of (1), per phi
```

### Step 1: Where the neutrons at y come from

A neutron can reach y from only two sides, so split the integral at y′ = y. Day 8's kernel gives each side a simple form.

- **From above (y′ > y): scattering down.** The kernel is erf√y / y′. The 1/y′ is hydrogen at rest, as on Day 7: a neutron at y′ lands evenly anywhere on \[0, y′\]. The factor erf√y < 1 is the motion of the protons: when the outgoing energy is far below kT, a moving proton rarely leaves the neutron that slow.
- **From below (y′ < y): scattering up.** The kernel is e^(−(y−y′)) erf√y′ / y′. To gain the energy y − y′, the neutron must meet a proton that can give it, and the Boltzmann factor e^(−(y−y′)) says how rare that is. This is detailed balance (Day 8): the up-scattering follows from the down-scattering.

In both pieces, all that depends on y stands in front of the integral or in its limit, and what is inside depends only on y′. So each piece is a function of y with a meaning of its own:

$$P(y) = \int_y^\infty \frac{\phi(y')}{y'}\,dy',\qquad R(y) = e^{-y}\int_0^y e^{y'}\operatorname{erf}\sqrt{y'}\;\frac{\phi(y')}{y'}\,dy'.$$

- **P(y) is the scattering down from above.** A neutron at y′ > y can lose energy down to y in one collision, with the probability density 1/y′. P is the rate of arrivals at y if the protons were at rest.
- **R(y) is the scattering up from below.** A neutron at y′ < y can gain energy in a collision with a moving proton. The probability to arrive at y falls by a factor e for every kT of energy that the neutron must gain. So only the neutrons within a few kT below y contribute to R.

Their sum is the right side of (1): all the neutrons that arrive at y per second. In a steady state this equals the left side, the **collision density** F = Σ\_tφ:

$$F(y) = \Big[s(y) + \frac{\gamma}{\sqrt y}\Big]\phi(y) = \operatorname{erf}(\sqrt y)\,P(y) + R(y).$$

### Step 2: Three differential equations

P and R still contain φ at all other energies. But y appears only in their limits and in front, so differentiating them with respect to y removes the integrals:

$$P' = -\frac{\phi}{y},\qquad R' = -R + \operatorname{erf}(\sqrt y)\,\frac{\phi}{y}.$$

Both have a simple meaning. When y moves up by dy, the neutrons in \[y, y + dy\] are no longer above y, so they no longer contribute to P. The neutrons below y must now gain dy more energy to reach y, which reduces their contribution by the factor e^(−dy) (the −R). And the neutrons at y are now below the new y, so they start to contribute to R.

Now differentiate F = erf√y·P + R. The terms with φ cancel, and R = F − erf√y·P drops out, because its weight e^(−y) is a pure exponential. What is left is a closed pair, plus a counter q of the neutrons absorbed below y:

$$F' = \Big[\operatorname{erf}\sqrt y + \frac{e^{-y}}{\sqrt{\pi y}}\Big]P - F,\qquad P' = -\frac{F}{y\,\Sigma_t},\qquad q' = \frac{\gamma}{\sqrt y}\,\frac{F}{\Sigma_t}.$$

Where

- **F′:** the collision density relaxes towards the supply from the reservoir, \[erf√y + e^(−y)/√(πy)\]P, at the rate 1 per kT. The rate is 1 because the up-scattering forgets a neutron's energy within about kT (the e^(−(y−y′)) of Step 1).
- **P′:** the reservoir is drained by the flux at y, φ = F/Σ\_t.
- **q′:** every neutron absorbed at y adds to q. Without leakage, the neutrons absorbed below y are exactly the neutrons that slow down past y, so q is the slowing-down density that Day 11 builds on. Here it only fixes the normalisation.

Check the top end at once: far above kT the supply is P and Σ\_t ≈ 1, so F ≈ P ≈ φ and P′ = −P/y. That gives φ ∝ 1/y: the 1/E flux of Day 7 comes out by itself.

```python
def ww_derivatives(y, z, gamma):
    """Right-hand side of the Wigner-Wilkins equations.

    Parameters
    ----------
    y : float
        Neutron energy in units of kT.
    z : numpy.ndarray
        The three values [F, P, q] at y.
    gamma : float
        Strength of the 1/v absorber, sigma_a(kT) / sigma_free.

    Returns
    -------
    numpy.ndarray
        The three derivatives [F', P', q'] at y.
    """
    pass
```

### Step 3: Integrate and normalise

Start at a tiny y\_min with a full reservoir, P = 1. P only sets the scale, because the equations are linear. Near y = 0 the supply is about P/√(πy), so F starts as 2√(y\_min/π): φ grows as y, like a Maxwellian. Nothing is absorbed below y\_min, so q = 0. Integrate with `rk4` on `np.geomspace(y_min, y_max, n)`, then φ = F/Σ\_t at every point.

Then normalise by the neutrons that come in from above: scale φ so that q(y\_max) = 1, one neutron per second slowing down into the thermal range. Nothing leaks, so all of it is absorbed, and yφ ≈ 1 at the top. Without absorption q stays 0, so scale φ so that ∫φ dy = 1 instead.

```python
def wigner_wilkins(gamma, y_max=40.0, n=3000, y_min=1e-6):
    """Wigner-Wilkins spectrum of a proton gas with a 1/v absorber.

    Parameters
    ----------
    gamma : float
        Strength of the 1/v absorber, sigma_a(kT) / sigma_free.
    y_max : float, optional
        Highest energy in units of kT. Default 40.
    n : int, optional
        Number of points of the grid. Default 3000.
    y_min : float, optional
        Lowest energy in units of kT. Default 1e-6.

    Returns
    -------
    y : numpy.ndarray
        The n energies in units of kT, logarithmically spaced.
    phi : numpy.ndarray
        The flux per unit y on that grid: q(y_max) = 1, or
        int phi dy = 1 when gamma = 0.
    """
    pass
```

### What you should see

Without absorption, the spectrum is exactly the Maxwellian y e^(−y), as detailed balance demands (Day 8). With absorption, it **hardens**. Below 10 kT, the mean energy goes from 2.0 kT to 2.24 kT at γ = 0.05, and to 2.84 kT at the cell's γ = 0.215. Above a few kT, a 1/E tail joins on. With q(y\_max) = 1 the tail is close to yφ = 1, the Day 7 slowing-down flux: yφ ≈ 1.

Your ODE and Day 8's groups agree within 1–5 % in every thermal group. The 5 % dip near 0.3 eV is the U-235 resonance, which Day 8 has and your 1/v absorber does not. With a Maxwellian weight in every group, Day 8 would be 20–25 % off. The k-meter now averages the thermal cross sections over your spectrum, point by point: **k∞ = 1.3752**, 2 pcm above Day 8. Why does an exact solution of a simplified problem still make a good test of a full one?
