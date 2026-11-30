Yesterday's scattering law is the physics, but it is heavy machinery: a table in α and β, then a kernel, then a matrix. Today we take a shortcut that Cadilhac and the Saclay group found in 1964, back then when computing power was prized, and the direct Nelkin evaluations were not possible in thermalization codes.

**The problem.** Below a few eV, a collision can raise a neutron's energy as well as lower it, because the molecules of the moderator move, turn and vibrate. The balance of the neutrons is the integral equation of all the thermal days:

$$\Sigma_t(y)\,\phi(y)=\int_0^\infty\Sigma_s(y'\to y)\,\phi(y')\,dy' .\tag{1}$$

The flux at y depends on the flux at every other energy y′, through a complicated kernel. In 1964, solving this for every cell, temperature and composition was a real cost.

However, one can observe that the spectrum depends on only a few broad properties of the kernel.

Cadilhac keeps the left side of (1) and replaces the integral on the right by the most general second-order differential operator that keeps two things: the Maxwellian is the equilibrium spectrum (detailed balance), and at high energy it becomes the classical slowing down of Fermi and Wigner (Day 7). That operator has exactly two free functions of energy, G(y) and H(y). A spectrum then costs two simple ODEs, integrated upwards from y = 0 and rescaled at the end. His paper reports a few seconds to a minute per case on an IBM 7094.

In order to calibrate, G and H are fitted once per moderator and temperature, to spectra computed with the real kernel, and then reused for any absorber. We fit nothing ourselves today: `water_gh` gives the G and H of Nelkin's water (Day 10) at 580 K.

Computers made the shortcut unnecessary long ago. It is still worth learning, because two curves, G and H, say what a moderator does to a spectrum.

We work as on Day 9: y = E/kT, per hydrogen atom, with cross sections in units of σ\_free. For hydrogen ξ = 1, so the slowing-down power ξσ\_s is 1 at high energy. The absorption is a function `sigma_a(y)` = σ\_a(y), for example Day 9's 1/v absorber γ/√y. `water_gh(y, law)` returns G and H of our water. `tabulated(f)` makes a fast lookup copy of a function, because the ODE calls G and H thousands of times. The starter code already imports what you need:

```python
import math
import numpy as np
from advent.helpers import erf, rk4, tabulated, water_gh
from advent.reference.day09 import s_free
```

### Step 1: Flux and flow

Two quantities describe a thermal spectrum. The flux φ(y) says how many neutrons there are at y. The **slowing-down density** q(y) is the net number of neutrons per second that cross y downwards: those that go down through y, minus those that go up through y. Neutrons are conserved, so q changes only where neutrons are absorbed:

$$q' = \sigma_a(y)\,\phi(y),\qquad q(0) = 0.$$

In words: the flow across y + dy is larger than the flow across y by what is absorbed in between, and nothing crosses y = 0.

Without absorption, q = 0 at every y. Neutrons do cross y, in both directions, but nothing below y removes them, so in a steady state as many go up as come down. This is detailed balance again (Day 8): in a Maxwellian, the flow from y to y′ equals the flow back.

So a net flow needs a spectrum that is **not** a Maxwellian. Absorption at low energy must be fed by a flow from above, and there is a flow only where the spectrum is tilted away from equilibrium, with more neutrons at high energy than the Maxwellian M(y) = y e^(−y) has. Heat behaves the same way: it flows only where the temperature changes. The simplest flow law of this kind is Wilkins' **heavy gas**, in which every collision changes the energy a little:

$$q = y\,M\,\frac{d}{dy}\!\left(\frac{\phi}{M}\right) = y\,\phi' + (y-1)\,\phi .$$

The flow is proportional to how fast φ/M, the flux relative to equilibrium, rises with energy. Check the two limits. For the Maxwellian, φ/M is constant and q = 0. Far above kT, φ = 1/y gives q → 1: one neutron per second slowing down through a 1/E flux, Fermi's q = ξΣ\_s Eφ of Day 7. This is also why absorption hardens the spectrum: to carry the flow down to where the neutrons are absorbed, φ/M must rise with energy.

**G: how hard the moderator pulls the spectrum back towards the Maxwellian.** A real moderator moves neutrons in energy more or less efficiently than the heavy gas, so Cadilhac puts a factor in front:

$$q = \frac{1}{G(y)}\,y\,M\,\frac{d}{dy}\!\left(\frac{\phi}{M}\right).$$

A small G means that a small tilt of φ/M already carries a large flow: the moderator pulls the spectrum strongly back towards the Maxwellian. At high energy q = (ξΣ\_s/G)Eφ, so ξΣ\_s/G is the effective slowing-down power, and G → 1 gives Fermi's 1/E flux.

**H: how far a neutron can jump in one collision.** In the heavy gas the energy changes continuously, so every neutron must pass through every energy. That is wrong for hydrogen, where one collision can drop a neutron anywhere below its energy (Day 7). It matters at an absorption resonance: a neutron that jumps over the resonance is not absorbed in it. Cadilhac adds a second function, H(y), by putting a new quantity φ̃ in place of φ in the flow law:

$$\tilde\phi = \phi + H(y)\,q' = \big(1 + H(y)\,\sigma_a(y)\big)\,\phi,\qquad q = \frac{1}{G(y)}\,y\,M\,\frac{d}{dy}\!\left(\frac{\tilde\phi}{M}\right).$$

φ̃ is the flux that the neutrons arriving at y would build if nothing were absorbed at y. The real flux is smaller, φ = φ̃/(1 + Hσ\_a): it dips where the absorption is strong, and H sets how deep. Far above kT the flow law becomes simply (1 + Hσ\_a)φ = Gq/y, and the two ends show what H means:

- **H = 0 is continuous slowing down** (G = 1: Fermi). Then yφ = q, the flux does not dip in a resonance at all, and every neutron has to drift through it.
- **H = 1 is hydrogen** (G = 1: Wigner). Then (1 + σ\_a)yφ = q, which is the narrow-resonance flux of Day 5: neutrons fall into the resonance from far above in one collision, and the flux there dips as 1/σ\_t. A smaller flux in the resonance means fewer neutrons absorbed in it: the others hop over.

H is what lets neutrons hop over an absorption resonance.

**The form we integrate.** Divide φ̃ by y and call it u = (1 + Hσ\_a)φ/y. Then the model is three short lines:

$$u' = \frac{G(y)\,q}{y^2} - u,\qquad q' = \frac{\sigma_a(y)\,y\,u}{1 + H(y)\,\sigma_a(y)},\qquad \phi = \frac{y\,u}{1 + H(y)\,\sigma_a(y)}.$$

- **u′:** u relaxes, at the rate 1 per kT, towards Gq/y²: the flux needed to carry the flow q (Fermi's φ = q/y). Without flow, u ∝ e^(−y), so φ ∝ y e^(−y): the Maxwellian. This is the same unit-rate relaxation as Day 9's F, and for the same reason it makes the march upwards stable.
- **q′:** the flow loses what is absorbed (q′ = σ\_aφ).
- **φ:** the dip of the flux where the absorption is strong.

With G = 1 and H = 0 this is the heavy gas again.

### Step 2: The free proton gas, exactly

For the free proton gas, there are a G and an H that make the model **exact**. It then gives Day 9's spectrum, so it solves Eq. (1) with the Wigner–Wilkins kernel. With Day 9's s(y) = σ\_s/σ\_free = (1 + 1/(2y))erf√y + e^(−y)/√(πy):

$$H = \frac{1}{s(y)},\qquad G = \frac{1}{s(y)}\left[1 - \frac{\operatorname{erf}\sqrt y}{2y\,s(y)}\right].$$

H = σ\_free/σ\_s(y) is the ratio of the free-atom to the actual cross section. Far above kT, H = 1: the protons are as good as at rest, and a collision can land anywhere below (Day 7). At low energy σ\_s grows as 1/v, collisions are frequent, and each one moves the neutron less far: H ≈ (√π/2)√y → 0. G ≈ H/2 there: the thermal motion of the gas holds the spectrum close to the Maxwellian. Both go to 1 at high energy.

There is a neat link to Day 9. With H = 1/s, (s + σ\_a)φ = sφ̃. The left side is the left side of Eq. (1), so sφ̃ = s·y·u is Day 9's collision density F, all the neutrons that arrive at y.

```python
def proton_gas_gh(y):
    """G and H of the free proton gas.

    Parameters
    ----------
    y : numpy.ndarray
        Neutron energies in units of kT.

    Returns
    -------
    G : numpy.ndarray
        G(y), one value per energy.
    H : numpy.ndarray
        H(y), one value per energy.
    """
    y = np.asarray(y, dtype=float)
    r = np.sqrt(y)
    e = erf(r)
    N = (y + 0.5) * e + r / math.sqrt(math.pi) * np.exp(-y)   # N = y s(y)
    dN = e + np.exp(-y) / np.sqrt(math.pi * y)
    return y * y * dN / N ** 2, y / N
```

### Step 3: The model as two ODEs

Write the form we integrate for z = \[u, q\]. With a = `sigma_a(y)` and h = `H(y)`, return u′ = G(y)q/y² − u and q′ = a·y·u/(1 + h·a).

```python
def cadilhac_derivatives(y, z, G, H, sigma_a):
    """Right-hand side of Cadilhac's equations.

    Parameters
    ----------
    y : float
        Neutron energy in units of kT.
    z : numpy.ndarray
        The two values [u, q] at y.
    G, H : callable
        The functions G(y) and H(y) of the moderator.
    sigma_a : callable
        The absorption sigma_a(y), in units of sigma_free.

    Returns
    -------
    numpy.ndarray
        The two derivatives [u', q'] at y.
    """
    pass
```

### Step 4: March up in energy

Integrating and normalising works as on Day 9, so this function is given. It starts at a tiny y\_min with u = 1 and q = 0: a Maxwellian, φ = y, with nothing absorbed yet. It marches up with `rk4`, computes φ = yu/(1 + Hσ\_a), and normalises to q(y\_max) = 1: one neutron slowing down from above. Without absorption it normalises to ∫φ dy = 1. y\_max = 80 is 4 eV at 580 K, the thermal cut-off of the cell.

```python
def cadilhac(G, H, sigma_a, y_max=80.0, n=4000, y_min=1e-5):
    """Spectrum of Cadilhac's model.

    Parameters
    ----------
    G, H : callable
        The functions G(y) and H(y) of the moderator.
    sigma_a : callable
        The absorption sigma_a(y), in units of sigma_free.
    y_max : float, optional
        Highest energy in units of kT. Default 80 (4 eV at 580 K).
    n : int, optional
        Number of points of the grid. Default 4000.
    y_min : float, optional
        Lowest energy in units of kT. Default 1e-5.

    Returns
    -------
    y : numpy.ndarray
        The n energies in units of kT, logarithmically spaced.
    phi : numpy.ndarray
        The flux on that grid: q(y_max) = 1, or int phi dy = 1
        without absorption.
    """
    y = np.geomspace(y_min, y_max, n)
    z = rk4(lambda t, v: cadilhac_derivatives(t, v, G, H, sigma_a), np.array([1.0, 0.0]), y)
    u, q = z[:, 0], z[:, 1]
    a = np.array([sigma_a(t) for t in y])
    h = np.array([H(t) for t in y])
    phi = y * u / (1.0 + h * a)
    if q[-1] > 0:
        return y, phi / q[-1]
    return y, phi / np.sum(0.5 * (phi[1:] + phi[:-1]) * np.diff(y))
```

### What you should see

Without absorption, every G and H give the Maxwellian. With the proton-gas G and H, you get Day 9's spectrum back. With the G and H of water, you stay within about 1 % of Nelkin for the three 1/v absorbers of the fit.

The real test is an absorber that was **not** in the fit: a Pu-239-like resonance at 0.3 eV. The model still follows Nelkin within 1.4 %. Switch H off, and the spectrum around the resonance goes wrong by tens of percent. The heavy gas does worse still. From the figures, which function controls what?

k∞ = **1.3752**, 2 pcm below Day 9's free gas on the same route. Our uranium cell does not care which model we use. A plutonium fuel would.
