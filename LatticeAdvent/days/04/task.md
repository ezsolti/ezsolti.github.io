Applying linearization for the reconstruction of cross sections leads to pointwise format with many data points: about 11 000 for our fine grid, and more than 150 000 for U-238 capture in ENDF/B-VIII.0. This is however too extensive for a deterministic lattice code (just think: 10000 energy points would require 10000x10000 scattering transfer matrices). Monte Carlo codes do not need such matrices, because they sample the scattering distributions directly. But for deterministic methods, we split the energy range into a smaller number of groups and keep one number per group and reaction: the group cross section. Today we make group cross sections from the pointwise cross sections of Days 2 and 3. For a library, this is the job of NJOY's GROUPR module.

Our calendar has 38 groups. Their 39 boundaries are in `data["groups"]`, in eV and in descending order, so group 0 is the fastest. Two helpers are given:

- `pointwise(nuc, E, T)` gives every reaction of a nuclide at any energy and temperature. Below the energy nuc\["smooth\_from"\] it uses your Days 2 and 3: resonances plus the 1/v background. Above that energy it interpolates in a smooth table that comes with the data. For U-238 the switch is at 200 eV, the end of its resolved resonances; for U-235 at 25 eV.
- `fine_grid(data, T)` is an ascending energy grid. It resolves every resonance and contains every group boundary exactly, so the points of a group are `(E >= lo) & (E <= hi)`.

### Step 1: A weight inside each group

A group cross section must give the right reaction rate in the group. So it is an average of σ(E), weighted with the flux:

$$\sigma_g = \frac{\int_g \sigma(E)\,\phi(E)\,dE}{\int_g \phi(E)\,dE} = \frac{\int_g \sigma(E)\,\phi(E)\,dE}{\Phi_g}.$$

With the group flux Φ\_g, the reaction rate in the group is σ\_g Φ\_g, the same as with the pointwise data. But the flux is what we want to calculate in the end. So inside each group we use a typical smooth spectrum w(E) instead. We trust that the shape of the flux inside a group matters less than its level from group to group. In a thermal reactor, w(E) is a Maxwellian at low energies and 1/E in the slowing-down range. We join the two at E\_j = 5k\_BT:

$$w(E) = \begin{cases} C\,E\,e^{-E/k_BT}, & E < E_j\\ 1/E, & E \ge E_j\end{cases}\qquad C = \frac{e^5}{E_j^2}.$$

The constant C makes the two pieces meet at E\_j. T is the temperature of the water, because the thermal neutrons are in equilibrium with the water.

```python
def weight_function(E, T):
    """Weighting spectrum: a Maxwellian below 5 kT, 1/E above.

    Parameters
    ----------
    E : numpy.ndarray
        Neutron energies in eV.
    T : float
        Temperature of the moderator in K.

    Returns
    -------
    numpy.ndarray
        w(E), continuous at E = 5 kT, one value per energy.
    """
    pass
```

### Step 2: Group averages

For each group, calculate the ratio of the two integrals above with the trapezoidal rule.

```python
def group_average(E, sigma, bounds, weight):
    """Weighted average of a cross section in each group.

    Parameters
    ----------
    E : numpy.ndarray
        Ascending energy grid in eV that contains every group boundary.
    sigma : numpy.ndarray
        Cross section in b on E.
    bounds : numpy.ndarray
        The G+1 group boundaries in eV, descending.
    weight : numpy.ndarray
        The weight w(E) on E.

    Returns
    -------
    numpy.ndarray
        The G group cross sections in b, fastest group first.
    """
    pass
```

A constant cross section must come out unchanged in every group. This is a good first check.

### Step 3: The resonance integral

On Day 1 we took a resonance integral from Hellstrand. Its infinitely dilute version is the capture cross section integrated over lethargy, from the cadmium cut-off up:

$$I = \int_{0.5\ \text{eV}}^{\infty} \sigma(E)\,\frac{dE}{E}.$$

```python
def resonance_integral(E, sigma, e_low=0.5):
    """Infinitely dilute resonance integral.

    Parameters
    ----------
    E : numpy.ndarray
        Ascending energy grid in eV.
    sigma : numpy.ndarray
        Cross section in b on E.
    e_low : float, optional
        Lower limit in eV. Default 0.5 (the cadmium cut-off).

    Returns
    -------
    float
        The integral of sigma dE/E from e_low to the end of the grid, in b.
    """
    pass
```

### Step 4: A library at infinite dilution

Now put the steps together for every nuclide and reaction. The cross sections are at the fuel temperature, and the weight function is evaluated at the water temperature.

```python
def infinite_dilution(data, T, t_spectrum):
    """Infinitely dilute group cross sections of all nuclides.

    Parameters
    ----------
    data : dict
        The nuclear data.
    T : float
        Temperature of the cross sections in K (the fuel).
    t_spectrum : float
        Temperature of the weight function in K (the water).

    Returns
    -------
    dict
        {"energy": E, name: {reaction: numpy.ndarray of G values}},
        where E is fine_grid(data, T).
    """
    pass
```

### What you should see

The dilute resonance integral of U-238 capture at 0 K is **269.5 b**. Textbooks give about 275 b. At 900 K, U-238 capture in the 5–9.5 eV group, which contains the 6.67 eV resonance, is **201.8 b**. If you plot the group cross sections against the group index on a log scale, the resonance groups stand out.

The k-meter does not change today. Why not? These are infinite-dilution values. They assume that the flux is the smooth w(E) even inside a resonance. What does the flux in the fuel do at 6.67 eV, and what would these numbers do to p?
