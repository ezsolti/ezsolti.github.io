A fission neutron is born near 2 MeV (Day 6). U-235 fission cross sections are highest below 1 eV. While slowing down, the neutron loses energy one collision at a time, in our cell, mostly on hydrogen. Today we describe this as a library stores it: as a **group-to-group transfer matrix** for elastic scattering. Then we send the fission source of Day 6 through it.

The starter code already imports what you need:

```python
import math
import numpy as np
from advent.pointwise import fine_grid, pointwise
from advent.reference.day04 import _trapz, weight_function

alpha = lambda A: ((A - 1) / (A + 1)) ** 2   # Step 1
```

`_trapz(y, x)` is the trapezoidal rule of Day 4, and alpha(A) is the one-line formula of Step 1.

### Step 1: How much energy can one collision take?

A neutron with energy E hits a nucleus at rest. The mass of the nucleus is A neutron masses. We assume that the scattering is isotropic in the centre-of-mass frame (which is a good assumption below MeV energies). Then the energy after the collision is uniformly distributed between αE and E, with

$$\alpha = \left(\frac{A-1}{A+1}\right)^2.$$

What does α ≈ 0 mean for hydrogen, and α = 0.983 for U-238?

### Step 2: The average lethargy gain ξ

On average, a collision takes away the same fraction of the energy, not the same amount. For hydrogen this is half: from 2 MeV a collision takes about 1 MeV, from 2 eV only about 1 eV. On an energy axis the steps get shorter and shorter. On a lethargy axis, u = ln(E₀/E) (Day 4), every step has the same length. So we count in lethargy. The average gain in lethargy per collision is

$$\xi = \langle\ln(E/E')\rangle = 1 + \frac{\alpha\ln\alpha}{1-\alpha}.$$

It does not depend on E. For A = 1, α = 0 and the formula gives 0 · ln 0. The limit is 1.

```python
def xi(A):
    """Average lethargy gain per elastic collision.

    Parameters
    ----------
    A : float
        Mass of the nucleus divided by the neutron mass.

    Returns
    -------
    float
        xi = 1 + alpha ln(alpha)/(1 - alpha); exactly 1 when alpha = 0.
    """
    pass
```

### Step 3: Where does the neutron land?

The energy after the collision is uniform on \[αE, E\]. So the probability that it lands in group h is the part of \[αE, E\] that lies inside the group, divided by the length of \[αE, E\]:

$$P(E\to h) = \frac{\max\big(0,\ \min(E, E_h^\text{hi}) - \max(\alpha E, E_h^\text{lo})\big)}{(1-\alpha)E}.$$

```python
def landing(E, a, lo, hi):
    """Probability that an elastic collision sends the neutron into [lo, hi].

    Parameters
    ----------
    E : numpy.ndarray
        Energies of the neutron before the collision in eV.
    a : float
        alpha of the nucleus.
    lo, hi : float
        Lower and upper boundary of the destination group in eV.

    Returns
    -------
    numpy.ndarray
        P(E -> [lo, hi]), one value per energy.
    """
    pass
```

### Step 4: The transfer matrix

The transfer cross section from group g to group h is σ\_s(E) P(E→h), averaged over group g with the weight w(E), as on Day 4:

$$\sigma_{g\to h} = \frac{\int_g \sigma_s(E)\,w(E)\,P(E\to h)\,dE}{\int_g w(E)\,dE}.$$

A nucleus at rest never gives energy to the neutron. So σ\_g→h is zero for h < g. Each row adds up to the group's scattering cross section σ\_s,g. Only the last row adds up to less, because some neutrons land below the lowest boundary.

```python
def elastic_matrix(E, sigma_s, weight, bounds, A):
    """Elastic transfer cross sections of one nuclide.

    Parameters
    ----------
    E : numpy.ndarray
        Ascending energy grid in eV that contains every group boundary.
    sigma_s : numpy.ndarray
        Elastic cross section in b, on E.
    weight : numpy.ndarray
        The weight w(E) on E.
    bounds : numpy.ndarray
        The G+1 group boundaries in eV, descending.
    A : float
        Mass of the nucleus divided by the neutron mass.

    Returns
    -------
    numpy.ndarray
        G x G array in b. Row g is the group before the collision,
        column h the group after it, fastest group first.
    """
    pass
```

### Step 5: Slowing down in an infinite medium

Take an infinite homogeneous mixture with a source Q\_g in each group. In each group, the neutrons that leave by a collision balance the neutrons that come in, from the source and from faster groups:

$$\Sigma_{t,g}\,\phi_g = Q_g + \sum_{g'\le g}\Sigma_{g'\to g}\,\phi_{g'}.$$

There is no upscattering, so group g needs only the fluxes of the faster groups. Start with the fastest group and go down. Move the scattering inside the group (g′ = g) to the left side:

$$\phi_g = \frac{Q_g + \sum_{g'<g}\Sigma_{g'\to g}\,\phi_{g'}}{\Sigma_{t,g} - \Sigma_{g\to g}}.$$

```python
def slowing_down(scatter, total, source):
    """Group fluxes in an infinite medium, with downscattering only.

    Parameters
    ----------
    scatter : numpy.ndarray
        G x G macroscopic transfer matrix in 1/cm, row = from,
        column = to.
    total : numpy.ndarray
        The G macroscopic total cross sections in 1/cm.
    source : numpy.ndarray
        The G group sources, for example chi_g of Day 6.

    Returns
    -------
    numpy.ndarray
        The G group fluxes, fastest group first.
    """
    pass
```

### What you should see

ξ is **1.0000** for hydrogen, **0.1210** for O-16 and **0.00845** for U-238. From 2 MeV to 1 eV this is about 15, 120 and 1 700 collisions. In the matrix plots, hydrogen fills everything to the right of the diagonal. Oxygen fills a band one or two groups wide. U-238 hardly leaves the diagonal.

Send the fission source through the smeared cell, and you get the classic shape: a fission peak, a flat 1/E plateau with dips at the U-238 resonances, and below 1 eV a spectrum that only falls. Why is there no thermal Maxwellian? The k-meter changes by **+2 pcm** (k∞ = 1.376), only through ξ of oxygen in p. The matrices enter k from Day 8 on.
