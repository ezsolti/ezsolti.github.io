Below a few eV, the water molecules move about as fast as the neutrons. A collision can then speed a neutron up as well as slow it down. The neutrons come into an approximate equilibrium with the water: the thermal spectrum. It is only approximate: absorption, mostly 1/v, removes the slowest neutrons first, so the spectrum sits at higher energies than a Maxwellian at the temperature of the water, which is often referred to as spectral hardening. Today, we treat the target nuclei as a **free gas**: unbound atoms whose speeds follow a Maxwellian at the temperature T of the water.

### The equation of the thermal days

Days 8 to 11 all solve one equation. In an infinite medium without leakage, the neutrons that leave an energy per second equal the neutrons that arrive there:

$$\Sigma_t(y)\,\phi(y)=\int_0^\infty\Sigma_s(y'\to y)\,\phi(y')\,dy' .\tag{1}$$

Here y = E/kT is the energy in units of kT (kT = 0.05 eV at 580 K). We use y on all four thermal days. On the left, Σ\_t = Σ\_a + Σ\_s: a neutron leaves y with any collision, absorbed or scattered. On the right, the kernel Σ\_s(y′→y) brings neutrons to y from every other energy y′: from above by down-scattering, and, new today, from below by up-scattering.

Day 7 solved (1) with nuclei at rest. There only y′ > y feeds the right side, so one sweep from the top was enough. Today we build the kernel of a moving gas and put (1) into groups. Day 9 solves (1) exactly for hydrogen, Day 10 builds a better kernel for water, and Day 11 replaces the integral by a differential equation.

`data["nuclides"][name]["thermal"]["scatter"]` is the free-atom cross section σ\_free: 20.4 b for H-1 and 3.76 b for O-16. The starter code already imports what you need:

```python
import math
import numpy as np
from advent.data import K_BOLTZMANN
from advent.helpers import erf, erfc, group_transfer

maxwellian = lambda E, T: E / (K_BOLTZMANN * T) ** 2 * np.exp(-E / (K_BOLTZMANN * T))   # Step 1
```

### Step 1: The Maxwellian

Without absorption, the neutrons end up in equilibrium with the water. Their spectrum per unit energy is then a Maxwellian, normalised to 1, with its peak at kT:

$$M(E) = \frac{E}{(kT)^2}\,e^{-E/kT}.$$

This is the one-line `maxwellian(E, T)` in the starter code.

### Step 2: Collisions with a moving gas

A slow neutron collides more often with moving atoms than with atoms at rest. The collision rate depends on the relative speed |v − V| of the neutron and the atom, and this is never negative. An atom that moves towards the neutron raises it, an atom that moves away lowers it, but averaged over all directions the gain is larger than the loss. For a very slow neutron, the relative speed is simply the speed of the atom, whatever the neutron does. So the number of collisions per second stays finite as v → 0, and σ\_s, which is this rate divided by v, grows as 1/v. The average over the speeds of the atoms gives

$$\sigma_s(E) = \frac{\sigma_\text{free}}{\eta^2}\left[\left(\eta^2 + \tfrac12\right)\operatorname{erf}\eta + \frac{\eta\,e^{-\eta^2}}{\sqrt\pi}\right],\qquad \eta = \sqrt{\frac{AE}{kT}}.$$

At high energy it goes to σ\_free. At low energy it grows as 1/v.

```python
def free_gas_xs(E, T, A, sigma_free):
    """Scattering cross section of a free gas.

    Parameters
    ----------
    E : numpy.ndarray
        Neutron energies in eV.
    T : float
        Temperature of the gas in K.
    A : float
        Mass of the nucleus divided by the neutron mass.
    sigma_free : float
        Free-atom scattering cross section in b.

    Returns
    -------
    numpy.ndarray
        sigma_s(E) in b, one value per energy.
    """
    pass
```

### Step 3: The kernel

The kernel σ(E→E′), in b/eV, tells where a neutron with energy E goes in a collision. Let y = E/kT, y′ = E′/kT, θ = (A+1)/(2√A) and ρ = (A−1)/(2√A). Take the collision of Day 7 (a nucleus at rest, isotropic in the centre-of-mass frame) and average it over the Maxwellian speeds and random directions of the atoms. This can be done in closed form (see Theory), and the free-gas kernel comes out as the following beast

$$\sigma(E\to E') = \frac{\sigma_\text{free}\,\theta^2}{2E}\Big\{\operatorname{erf}(\theta\sqrt{y'}-\rho\sqrt y) \pm \operatorname{erf}(\theta\sqrt{y'}+\rho\sqrt y) + e^{y-y'}\big[\operatorname{erf}(\theta\sqrt y-\rho\sqrt{y'}) \mp \operatorname{erf}(\theta\sqrt y+\rho\sqrt{y'})\big]\Big\},$$

with the upper signs for E′ < E and the lower signs for E′ > E. Start with hydrogen. There ρ = 0 and θ = 1, and the kernel is simply

$$\sigma(E\to E') = \frac{\sigma_\text{free}}{E}\begin{cases}\operatorname{erf}\sqrt{y'}, & E' < E\\ e^{y-y'}\operatorname{erf}\sqrt{y}, & E' > E.\end{cases}$$

Many textbooks (Duderstadt and Hamilton, Bell and Glasstone) call this hydrogen kernel the **Wigner–Wilkins kernel**, after the 1944 report where it first appeared. Tomorrow's Wigner–Wilkins *equation* uses the same kernel, with a subtle difference. Today the kernel is a model for any A, and (1) is solved in groups. Tomorrow, for A = 1 and a 1/v absorber only, (1) with this kernel turns into two differential equations that are solved exactly, with no groups.

One numerical trap: for E′ < E, write the square bracket as erfc(θ√y + ρ√y′) − erfc(θ√y − ρ√y′). As printed, it is a tiny difference of two numbers close to 1, multiplied by a large e^(y−y′).

```python
def free_gas_kernel(E, Ep, T, A, sigma_free):
    """Free-gas scattering kernel sigma(E -> E').

    Parameters
    ----------
    E : numpy.ndarray
        Energies before the collision in eV.
    Ep : numpy.ndarray
        Energies after the collision in eV. E and Ep broadcast, so
        E[:, None] and Ep[None, :] give a matrix.
    T : float
        Temperature of the gas in K.
    A : float
        Mass of the nucleus divided by the neutron mass.
    sigma_free : float
        Free-atom scattering cross section in b.

    Returns
    -------
    numpy.ndarray
        sigma(E -> E') in b/eV.
    """
    pass
```

Two checks. The kernel integrated over E′ gives Step 2. And when the neutrons have a Maxwellian spectrum, as many neutrons scatter from E to E′ as from E′ back to E, for every pair of energies. This is called **detailed balance**:

$$M(E)\,\sigma(E\to E') = M(E')\,\sigma(E'\to E).$$

Detailed balance has two consequences that we use on every thermal day:

- **Without absorption, the Maxwellian solves (1).** Put φ = M on the right of (1) and use detailed balance: ∫M(y′)Σ\_s(y′→y)dy′ = M(y)∫Σ\_s(y→y′)dy′ = M(y)Σ\_s(y). This is the left side of (1) when Σ\_a = 0. So only absorption (and, later, leakage) can push the spectrum away from M.
- **Up-scattering follows from down-scattering.** For E′ > E, σ(E→E′) = σ(E′→E)·M(E′)/M(E), and M(E′)/M(E) = (y′/y)e^(−(y′−y)). Check it in the hydrogen kernel: this is where its e^(y−y′) comes from. A neutron gains energy only when it meets an atom that can give it, and the Boltzmann factor says how rare that is. A model of the moderator therefore only has to get the down-scattering right.

### Step 4: The thermal group matrix

In groups, (1) becomes Σ\_t,g φ\_g = Σ\_h Σ\_h→g φ\_h, and the whole kernel is carried by the matrix. As on Day 7, the group matrix is the kernel averaged over the group before the collision and integrated over the group after it:

$$\sigma_{g\to h} = \frac{\int_g w(E)\int_h \sigma(E\to E')\,dE'\,dE}{\int_g w(E)\,dE}.$$

Everything new today is in the kernel; the double integral is bookkeeping. So the function is given. `group_transfer` from the helpers does the integral for any kernel (Theory explains how):

```python
def thermal_matrix(bounds, T, A, sigma_free, n_sub=16, weight=None, tol=1e-2):
    """Free-gas group transfer matrix (given).

    Parameters
    ----------
    bounds : numpy.ndarray
        Group boundaries in eV, descending.
    T : float
        Temperature of the gas in K.
    A : float
        Mass of the nucleus divided by the neutron mass.
    sigma_free : float
        Free-atom scattering cross section in b.
    n_sub : int, optional
        Starting points per group. Default 16.
    weight : callable, optional
        The weight w(E) inside each group. Default None: the Maxwellian.
    tol : float, optional
        Tolerance of the refinement of the points. Default 1e-2.

    Returns
    -------
    numpy.ndarray
        G x G array in b. Row g is the group before the collision,
        column h the group after it, fastest group first.
    """
    w = weight if weight is not None else (lambda E: maxwellian(E, T))
    kernel = lambda E, Ep: free_gas_kernel(E, Ep, T, A, sigma_free)
    return group_transfer(kernel, bounds, w, n_sub, tol)
```

Which weight w(E) inside a group? The real spectrum is a Maxwellian near kT (0.05 eV at 580 K), which joins the 1/E slowing-down spectrum of Day 7 above about 5kT (0.25 eV). Our thermal groups go up to 4 eV, so the top ones (1–4 eV) count as thermal but lie deep in the 1/E part: the flux there is 1/E, and the Maxwellian is almost zero. A Maxwellian weight falls so fast across such a group that it puts all the weight at the lower edge, as if every neutron in the group had the lowest energy. This is an artifact of grouping: the weight matters most in a group where the spectrum changes shape. The Maxwellian has one advantage: with it, detailed balance holds exactly for the groups too. The checks call the function both ways. For the smeared cell, the weight of Day 4 (Maxwellian plus 1/E) is used, as in a library.

### What you should see

At 580 K, hydrogen scatters 37.6 b at 0.0253 eV (20.4 b at rest) and 20.9 b at 1 eV. Oxygen scatters 3.99 b at 0.0253 eV. A neutron of 0.1 eV that hits hydrogen can come out at 0.3 eV. The cell's matrix now has entries below the diagonal: upscattering. The spectrum of the smeared cell now has a thermal peak, instead of the steady fall of Day 7.

This spectrum comes from the same calculation as Day 7's last step: the smeared cell solved in all 38 groups with a fission source, now with your free-gas matrices for H-1 and O-16 below 4 eV. The total of every group holds the capture and fission of all the nuclides, so the neutrons are absorbed while they thermalise. The peak is therefore close to a Maxwellian, but shifted a little to higher energies. Absorption goes as 1/v and removes the slowest neutrons first, so the spectrum hardens. Day 9 measures this hardening exactly.

The k-meter now averages the thermal cross sections over this spectrum, instead of taking the 2200 m/s values. U-235 fission drops from 585 b to 312 b, and U-238 capture from 2.68 b to 1.40 b. **k∞ = 1.375**. Absorption in the fuel and in the water both fall by nearly half. Why does k hardly change?
