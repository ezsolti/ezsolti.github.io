Today we calculate k∞, the multiplication factor of an infinite lattice of fuel pins. We use the four-factor formula and one cross section per reaction. The result is rough on purpose. Each later day replaces one of today's simplifications, so we can see how much each one matters.

The geometry, enrichment, densities and temperatures of the cell are in `cell`. The nuclear data are in `data["nuclides"][name]`. Each nuclide has its atomic mass `mass` (in u), its cross sections at 2200 m/s under `thermal`, and its average cross sections above 1 MeV under `fast`.

### Step 1: Number densities

Cross sections are given per atom, so first we need the number of atoms per cm³. For a material with density ρ and molar mass M,

$$N = \frac{\rho N_A}{M}.$$

The constant `AVOGADRO` is N\_A × 10⁻²⁴. With it, N comes out in atoms/(b·cm). In this unit, N times a cross section in barns gives a result in cm⁻¹.

The enrichment w is the weight fraction of U-235 in the uranium. From w we get the molar mass of the uranium, M\_U, and the atom fraction of U-235, a₅:

$$\frac{1}{M_U} = \frac{w}{M_5} + \frac{1-w}{M_8},\qquad a_5 = \frac{w\,M_U}{M_5}.$$

One UO₂ molecule has one uranium atom and two oxygen atoms, and its molar mass is M\_U + 2M\_O. One H₂O molecule has two hydrogen atoms and one oxygen atom.

```python
def number_densities(cell, data):
    """Number densities of the nuclides in the fuel and in the water.

    Parameters
    ----------
    cell : dict
        The cell. Uses "enrichment" (weight fraction of U-235 in the
        uranium), "rho_fuel" and "rho_water" (both in g/cm3).
    data : dict
        The nuclear data. Uses data["nuclides"][name]["mass"] (in u).

    Returns
    -------
    dict
        {"fuel": {"U235": N, "U238": N, "O16": N},
         "water": {"H1": N, "O16": N}}, with N in atoms/(b cm).
    """
    pass
```

### Step 2: The areas of the fuel and the water

We calculate everything for 1 cm of pin height, so a volume is simply an area. The fuel is a circle with radius `cell["r_fuel"]`. The water fills the rest of the cell. A square cell with pitch p has the area p², and a hexagonal cell has the area (√3/2)p².

Later days replace the square cell with a circle of the same area, called the Wigner–Seitz cell. Its radius r\_cell follows from

$$\pi r_\text{cell}^2 = \text{area of the cell}.$$

```python
def cell_volumes(cell):
    """Areas of the fuel and the water, and the Wigner-Seitz radius.

    Parameters
    ----------
    cell : dict
        The cell. Uses "pitch" (cm), "r_fuel" (cm) and "lattice"
        ("square" or "hex").

    Returns
    -------
    dict
        {"r_cell": radius in cm, "fuel": area in cm2, "water": area in cm2}.
    """
    pass
```

### Step 3: Macroscopic cross sections

The macroscopic cross section Σ is the probability per cm of path that a neutron has a given reaction. In a mixture we add the contributions of all nuclides:

$$\Sigma = \sum_i N_i\,\sigma_i.$$

Two quantities are not stored in the data, so you build them from the stored cross sections: the absorption cross section `"absorption"`, which is capture plus fission, and `"nu_fission"`, which is ν times the fission cross section, νσ\_f.

```python
def macroscopic(composition, data, reaction, group="thermal"):
    """Macroscopic cross section of one region.

    Parameters
    ----------
    composition : dict
        {nuclide: N} in atoms/(b cm), for example N["fuel"].
    data : dict
        The nuclear data.
    reaction : str
        A key of the stored cross sections ("capture", "fission",
        "scatter", ...), or "absorption" or "nu_fission".
    group : str, optional
        "thermal" (2200 m/s values) or "fast". Default "thermal".

    Returns
    -------
    float
        Sigma in 1/cm.
    """
    pass
```

### Step 4: The fast fission factor ε

About 70 % of the fission neutrons are born above 1 MeV, roughly the fission threshold of U-238. This fraction x is the integral of the Watt fission spectrum above 1 MeV (0.699; Day 6 builds the spectrum), and it is stored in `data["fast_fraction"]`. A few of these fast neutrons cause a fission before they slow down. Most of these fissions are in U-238. U-235 has fewer atoms but a larger fast fission cross section (1.23 b against 0.47 b), so it gives about 8 % of them. The factor ε counts the extra neutrons from these fissions.

We estimate ε with one fast group, and only inside the fuel. A neutron born in the pin collides in the pin with the probability

$$P = \frac{\Sigma_t\bar\ell}{1+\Sigma_t\bar\ell},\qquad \bar\ell = 2r_\text{fuel}.$$

This is Wigner's rational approximation (see the Theory). When the neutron collides, one of three things happens:

- With probability Σ\_f/Σ\_t it causes a fission.
- With probability Σ\_el/Σ\_t it scatters elastically. It loses little energy, so it is still fast and still in the fuel, and it can collide again.
- Otherwise it is captured or scatters inelastically. After an inelastic collision it is below the fission threshold.

Adding up the chances at the first, second, third collision and so on gives F, the number of fast fissions per fast neutron. Each fast fission uses one neutron and gives ν new ones. A fraction x of these is fast again and starts the same process. Adding up all generations gives ε:

$$F = \frac{P\,\Sigma_f/\Sigma_t}{1 - P\,\Sigma_{el}/\Sigma_t},\qquad \varepsilon = 1 + \frac{xF(\nu-1)}{1 - xF\nu}.$$

```python
def fast_fission_factor(cell, N, data):
    """Fast fission factor from a one-group estimate in the fuel.

    Parameters
    ----------
    cell : dict
        The cell. Uses "r_fuel" (cm).
    N : dict
        Number densities, as returned by number_densities.
    data : dict
        The nuclear data. Uses the "fast" cross sections of the fuel
        nuclides and data["fast_fraction"].

    Returns
    -------
    float
        The fast fission factor epsilon. Take nu as the fuel's
        nu-fission divided by its fission cross section.
    """
    pass
```

### Step 5: k∞ from the four factors

$$k_\infty = \varepsilon\,p\,f\,\eta$$

The other three factors use the 2200 m/s cross sections.

- **η** is the number of new neutrons per thermal neutron absorbed in the fuel.
- **f** is the fraction of thermal absorptions that happen in the fuel. We assume the same flux in the fuel and in the water, so each region is weighted by its area.
- **p** is the probability that a neutron slows down past the resonances of U-238 without being captured. It depends on the effective resonance integral I of the fuel and on how well the water slows neutrons down. Historically, the resonance integral was taken from correlations fitted to measurements for various pitches and pin radii; here we provide such a correlation, Hellstrand's. The slowing down is measured by the slowing-down power, ξΣ\_s.

$$\eta = \frac{\nu\Sigma_{f,F}}{\Sigma_{a,F}},\qquad f = \frac{\Sigma_{a,F}V_F}{\Sigma_{a,F}V_F + \Sigma_{a,M}V_M},\qquad p = \exp\left(-\frac{N_8V_F\,I}{\xi\Sigma_{s,M}V_M}\right)$$

F stands for the fuel and M for the water (the moderator). The slowing-down power of the water is ξΣ\_s,M = Σ\_i ξ\_i N\_i σ\_s,i, summed over the water nuclides; the values ξ\_i are in `XI`.

```python
def k_inf_four_factor(cell, N, V, data, ri=None):
    """k-infinity of the lattice from the four-factor formula.

    Parameters
    ----------
    cell : dict
        The cell.
    N : dict
        Number densities, as returned by number_densities.
    V : dict
        Areas, as returned by cell_volumes.
    data : dict
        The nuclear data.
    ri : float, optional
        Effective resonance integral of U-238 in barns. If None, use
        Hellstrand's measured value, hellstrand_ri(cell).

    Returns
    -------
    dict
        {"eta": ..., "f": ..., "p": ..., "epsilon": ..., "k": ...}.
    """
    pass
```

### What you should see

N(U-235) = 7.281 × 10⁻⁴, N(U-238) = 2.247 × 10⁻² and N(H) = 4.748 × 10⁻² atoms/(b·cm). The Wigner–Seitz radius is 0.7109 cm, ε = 1.0110, and **k∞ = 1.370**.

Look at the four factors. Which assumption behind them do you trust least? In the coming days we replace the 2200 m/s cross sections with values considering a real neutron spectrum, the measured resonance integral with one we calculate from resonance data, and the equal flux in fuel and water with a transport calculation.
