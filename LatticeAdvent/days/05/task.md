On Day 4 we assumed a smooth flux inside each group. Inside a strong resonance this is badly wrong. Where U-238 captures 20 000 b, few neutrons survive, so the flux has a dip exactly where the cross section is large. The resonance **shields** itself, and the reaction rate is far below what the dilute group cross section suggests. Today we put this flux dip into the group cross sections. We follow Duderstadt and Hamilton, Chapter 8.

How deep the dip is depends on what else is in the mixture. U-238 diluted in a lot of scattering material sees a shallow dip; pure U-238 sees a deep one. Bondarenko described "everything else" with one number, the **background cross section per absorber atom** σ₀ (in b), also called the dilution. He tabulated group cross sections against σ₀ once for each nuclide. A lattice code then only has to find σ₀ for its geometry (Days 14–17) and interpolate in the table. For σ₀ → ∞ we get back the values of Day 4.

The starter code already imports everything you need from earlier days:

```python
import numpy as np
from advent.pointwise import fine_grid, pointwise
from advent.reference.day04 import group_average, weight_function
```

### Step 1: The narrow-resonance flux

Take an infinite homogeneous mixture of an absorber (U-238) and a moderator that only scatters, with a constant cross section at the resonance energies. Assume that the resonance is narrow compared with the energy that a neutron loses in a collision, with the moderator and with the absorber. This is the **narrow-resonance (NR) approximation**. Neutrons then arrive at each energy in the resonance from far above, where the flux is the smooth w(E). The flux is

$$\phi(E) = w(E)\,\frac{\sigma_0}{\sigma_t(E) + \sigma_0},$$

where σ\_t is the total cross section of the absorber. Between resonances σ\_t ≪ σ₀ and the flux is w(E). At a peak, the flux drops by the factor σ₀/σ\_t.

```python
def nr_flux(E, total, sigma0, weight):
    """Narrow-resonance flux in an infinite homogeneous mixture.

    Parameters
    ----------
    E : numpy.ndarray
        Neutron energies in eV.
    total : numpy.ndarray
        Total cross section of the absorber in b, on E.
    sigma0 : float
        Background cross section per absorber atom in b.
    weight : numpy.ndarray
        The smooth weight w(E) on E.

    Returns
    -------
    numpy.ndarray
        The flux w(E) sigma0 / (total + sigma0) on E.
    """
    pass
```

### Step 2: Self-shielded group cross sections

Average the cross sections over each group as on Day 4, but now with the NR flux as the weight. These are the self-shielded group cross sections. `group_average` from Day 4 is already imported.

```python
def bondarenko(E, xs, bounds, sigma0, weight):
    """Self-shielded group cross sections at one background cross section.

    Parameters
    ----------
    E : numpy.ndarray
        Ascending energy grid in eV.
    xs : dict
        Pointwise cross sections of the absorber, as pointwise() returns
        them. xs["total"] goes into the flux.
    bounds : numpy.ndarray
        The G+1 group boundaries in eV, descending.
    sigma0 : float
        Background cross section per absorber atom in b.
    weight : numpy.ndarray
        The smooth weight w(E) on E.

    Returns
    -------
    dict
        {reaction: numpy.ndarray of G values in b}, one entry per
        reaction in xs.
    """
    pass
```

### Step 3: The Bondarenko table

A library stores these values on a grid of dilutions: `SIGMA0_GRID` = 1, 10, 30, 100, 300, 10³, 10⁴ and 10¹⁰ b. The last value stands for infinite dilution.

```python
def bondarenko_table(E, xs, bounds, t_spectrum, sigma0_grid=SIGMA0_GRID):
    """Self-shielded group cross sections on a grid of dilutions.

    Parameters
    ----------
    E : numpy.ndarray
        Ascending energy grid in eV.
    xs : dict
        Pointwise cross sections of the absorber.
    bounds : numpy.ndarray
        The G+1 group boundaries in eV, descending.
    t_spectrum : float
        Temperature of the weight function in K (the water).
    sigma0_grid : list of float, optional
        The background cross sections in b. Default SIGMA0_GRID.

    Returns
    -------
    dict
        {reaction: numpy.ndarray of shape (len(sigma0_grid), G)},
        one row per dilution.
    """
    pass
```

The weight w(E) is `weight_function(E, t_spectrum)`, already imported.

### Step 4: Self-shielding factors

Libraries often store the ratio to infinite dilution instead. This is the **self-shielding factor**:

$$f_g(\sigma_0) = \frac{\sigma_g(\sigma_0)}{\sigma_g(\infty)}.$$

```python
def shielding_factors(table):
    """Self-shielding factors of a Bondarenko table.

    Parameters
    ----------
    table : dict
        {reaction: array of shape (n_sigma0, G)}, as bondarenko_table
        returns it. The last row is infinite dilution.

    Returns
    -------
    dict
        {reaction: array of the same shape}, each row divided by the
        last row. Where the last row is 0, the factor is 1.
    """
    pass
```

### What you should see

For U-238 at 900 K, capture in the 5–9.5 eV group (index 21) is **7.7 b** at σ₀ = 10 b, 17.8 b at σ₀ = 100 b and 201.8 b at infinite dilution. That is a factor of 26, and all of it comes from the flux dip.

Compare 300 K with 900 K at σ₀ = 10 b. Which is higher, and how does this answer the question of Day 3? The k-meter now takes p from your tables, with σ₀ = 63 b for our pin (Wigner's rational approximation, see Day 2). It gives I\_eff = 22.3 b and **k∞ = 1.376**.
