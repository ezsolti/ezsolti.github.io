Every neutron in the cell is born fast, in a fission. Today we describe at which energies fission neutrons are born, and how many are born per fission in each group. This is the source that the slowing-down calculation of Day 7 starts from.

`data["watt"]` holds the parameters `a` (in eV) and `b` (in 1/eV) of the Watt spectrum for thermal fission of U-235. `data["nuclides"][name]["nu"]` holds `nu0` and `slope` for U-235 and U-238. These are not ν itself but the two numbers of the straight line ν(E) in Step 4: ν₀ is ν for an incident neutron with E = 0 (in practice, a thermal one), and slope is how much ν grows per eV. The starter code already imports what you need from earlier days:

```python
import numpy as np
from advent.pointwise import fine_grid, pointwise
from advent.reference.day04 import group_average, weight_function
```

### Step 1: The Watt spectrum

The two fission fragments are hot, and they emit (evaporate) neutrons. In the frame of a fragment, the energies of these neutrons follow roughly a Maxwellian. The fragments move fast, so in the laboratory this Maxwellian is shifted and spread out. Watt's formula describes the result. It is normalised to one neutron:

$$\chi(E) = C\,e^{-E/a}\sinh\sqrt{bE},\qquad C = \frac{2\,e^{-ab/4}}{\sqrt{\pi a^3 b}},\qquad \int_0^\infty\chi(E)\,dE = 1.$$

```python
def watt(E, a, b):
    """Normalised Watt fission spectrum.

    Parameters
    ----------
    E : numpy.ndarray
        Neutron energies in eV.
    a : float
        Watt parameter a in eV.
    b : float
        Watt parameter b in 1/eV.

    Returns
    -------
    numpy.ndarray
        chi(E) in 1/eV, one value per energy.
    """
    pass
```

Where is the peak of χ(E) on a log energy axis?

### Step 2: The fission spectrum in groups

The fraction of fission neutrons born in group g needs no weight function, because χ is itself a distribution:

$$\chi_g = \int_g \chi(E)\,dE.$$

A group can cover a factor of ten in energy. So integrate each group on its own grid, `np.geomspace(lo, hi, 400)`, with the trapezoidal rule.

```python
def chi_groups(bounds, a, b):
    """Fraction of fission neutrons born in each group.

    Parameters
    ----------
    bounds : numpy.ndarray
        The G+1 group boundaries in eV, descending.
    a : float
        Watt parameter a in eV.
    b : float
        Watt parameter b in 1/eV.

    Returns
    -------
    numpy.ndarray
        chi_g for the G groups, fastest group first. They add up to 1.
    """
    pass
```

### Step 3: The mean energy

For the Watt spectrum, the mean energy is

$$\bar E = \frac{3a}{2} + \frac{a^2 b}{4}.$$

```python
def mean_energy(a, b):
    """Mean energy of the Watt spectrum.

    Parameters
    ----------
    a : float
        Watt parameter a in eV.
    b : float
        Watt parameter b in 1/eV.

    Returns
    -------
    float
        The mean energy in eV.
    """
    pass
```

Check your `watt` against it: integrate E χ(E) numerically and compare.

### Step 4: Neutrons per fission

The number of neutrons per fission, ν, grows slowly with the energy of the neutron that causes the fission. Here a straight line is enough:

$$\nu(E) = \nu_0 + \text{slope}\cdot E.$$

```python
def nu_bar(nuc, E):
    """Average number of neutrons per fission.

    Parameters
    ----------
    nuc : dict
        One fissile nuclide. Uses nuc["nu"]["nu0"] and nuc["nu"]["slope"]
        (per eV).
    E : numpy.ndarray
        Energies of the incident neutron in eV.

    Returns
    -------
    numpy.ndarray
        nu(E), one value per energy.
    """
    pass
```

### Step 5: The production cross section in groups

The transport equation needs the production cross section νσ\_f. Like any reaction rate, it is averaged with the weight function:

$$(\nu\sigma_f)_g = \frac{\int_g \nu(E)\,\sigma_f(E)\,w(E)\,dE}{\int_g w(E)\,dE}.$$

`group_average` of the product ν σ\_f does this. You did this kind of weighting on Day 4, so the function is given in the starter:

```python
def nu_fission_groups(E, fission, nuc, bounds, weight):
    """Group production cross section nu sigma_f (given).

    Parameters
    ----------
    E : numpy.ndarray
        Ascending energy grid in eV.
    fission : numpy.ndarray
        Pointwise fission cross section in b, on E.
    nuc : dict
        The fissile nuclide, for nu.
    bounds : numpy.ndarray
        The G+1 group boundaries in eV, descending.
    weight : numpy.ndarray
        The weight w(E) on E.

    Returns
    -------
    numpy.ndarray
        (nu sigma_f)_g for the G groups in b, fastest group first.
    """
    return group_average(E, nu_bar(nuc, E) * fission, bounds, weight)
```

### What you should see

χ(E) has its peak near 0.7 MeV, but the mean energy is **2.03 MeV**, because of the long tail at high energies. **69.9 %** of fission neutrons are born above 1 MeV. This is the fraction x that the fast fission factor of Day 1 took from the data file. The k-meter now takes it from your χ\_g: **k∞ = 1.376**, the same to the fourth decimal, as it should be. Why does a correct source change nothing yet? And what will change once the neutrons have to slow down from it?
