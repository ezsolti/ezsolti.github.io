On Day 1, the resonance escape probability p came from a measured resonance integral. Today we calculate the cross sections behind it. An evaluation does not list the capture cross section of U-238 at a million energies. It lists a few numbers for each resonance: its energy, its spin and its widths. A formula turns these numbers into cross sections at any energy. We use the simplest formula, single-level Breit–Wigner (SLBW), for s-wave neutrons at 0 K. Then we build a table of cross sections on an energy grid. Every later day interpolates in this table.

Each nuclide in `data["nuclides"][name]` has:

- `awr`, the mass of the nucleus divided by the neutron mass;
- `spin`, the spin of the target nucleus;
- `ap`, the scattering radius, in 10⁻¹² cm;
- `resonances`, one row `[E0, J, Gn, Gg, Gf]` per resonance: its energy, its spin, and its neutron, capture and fission widths, all in eV;
- `background`, a smooth 1/v capture and fission cross section (in b at 0.0253 eV) for the part that the listed resonances do not cover.

### Step 1: The wavenumber of the neutron

Near a resonance, cross sections scale with π/k², where k is the wavenumber of the neutron in the centre-of-mass frame:

$$k = 2.196771\times10^{-3}\,\frac{A}{A+1}\sqrt{E}.$$

Here A is `awr`. With E in eV, k comes out in 10¹² cm⁻¹, and π/k² comes out in barns.

```python
def wavenumber(E, awr):
    """Wavenumber of the neutron in the centre-of-mass frame.

    Parameters
    ----------
    E : numpy.ndarray
        Neutron energies in eV (laboratory frame).
    awr : float
        Mass of the target nucleus divided by the neutron mass.

    Returns
    -------
    numpy.ndarray
        k in 1e12 1/cm, one value per energy.
    """
    pass
```

### Step 2: Capture and fission

A resonance is an energy level of the compound nucleus, which forms when the target absorbs the neutron. The level can decay in three ways: by emitting a gamma ray (width Γ\_γ), by fission (Γ\_f), or by sending the neutron out again (Γ\_n). The neutron width grows with the speed of the neutron. The other two widths are constant. The statistical factor g is the chance that the spins of the neutron and the target add up to the spin J of the level. I is the target spin, `spin`:

$$g = \frac{2J+1}{2(2I+1)},\qquad \Gamma_n(E) = \Gamma_n\sqrt{E/E_0},\qquad \Gamma = \Gamma_n(E) + \Gamma_\gamma + \Gamma_f.$$

Each resonance adds a peak to capture and to fission:

$$\sigma_x \mathrel{+}= \frac{\pi}{k^2}\,g\,\frac{\Gamma_n(E)\,\Gamma_x}{(E-E_0)^2 + \Gamma^2/4},\qquad x = \gamma, f.$$

### Step 3: Elastic scattering

A neutron can scatter in two ways: off the surface of the nucleus (potential scattering), or by forming the compound nucleus and coming out again (resonance scattering). We cannot tell the two apart, so their amplitudes interfere. With the scattering radius a (`ap`) and the phase shift φ = ka,

$$\sigma_\text{pot} = \frac{4\pi}{k^2}\sin^2\phi,\qquad \sigma_n \mathrel{+}= \frac{\pi}{k^2}\,g\,\frac{\Gamma_n(E)^2 - 2\Gamma\,\Gamma_n(E)\sin^2\phi + 2(E-E_0)\,\Gamma_n(E)\sin 2\phi}{(E-E_0)^2 + \Gamma^2/4}.$$

The last term changes sign at E₀. Below the resonance the two amplitudes cancel, and above it they add up.

### Step 4: All reactions of one nuclide

Add the smooth background to capture and to fission:

$$\sigma_\text{bg}(E) = \sigma_\text{bg}(0.0253\ \text{eV})\sqrt{0.0253/E}.$$

The total cross section is capture + fission + elastic.

```python
def slbw(E, nuc):
    """Cross sections at 0 K from single-level Breit-Wigner, s-waves only.

    Parameters
    ----------
    E : numpy.ndarray
        Neutron energies in eV.
    nuc : dict
        One nuclide, for example data["nuclides"]["U238"]. Uses "awr",
        "spin", "ap", "resonances" and "background".

    Returns
    -------
    dict
        {"capture": ..., "fission": ..., "elastic": ..., "total": ...},
        each a numpy.ndarray in b, one value per energy.
    """
    pass
```

To see the peaks, call it on `resonance_grid(nuc, e_min, e_max)` and plot on log axes.

### Step 5: A grid for linear interpolation

A processed library does not store the formula. It stores σ at a list of energies, and every code that uses the library interpolates linearly between them. So the grid must be fine enough that a straight line between two neighbouring points is as good as the formula. `resonance_grid` puts many points on each peak. Far from the peak its points are sparse, but the curve still bends there, and a straight line can miss U-238 capture by up to 100 %.

The helper `linearize` adds points until straight lines are good enough. You do not write it; the Theory explains how it works. Give it a function of energy and a starting grid that already contains every peak:

```python
from advent.helpers import linearize, resonance_grid

u8 = data["nuclides"]["U238"]
grid = resonance_grid(u8, 1.0, 200.0)
fine = linearize(lambda E: slbw(E, u8)["capture"], grid)
```

It returns the refined grid, sorted, with all the starting points kept. The default tolerance is 0.1 % (`tol=1e-3`). The function may also return several reactions, one row each; an interval is then split when any of them needs it.

### What you should see

At the first U-238 peak (6.674 eV), capture is 22 520 b and elastic scattering is 1 469 b. At 6.2 eV, just below the peak, elastic scattering drops to 2.7 b. This is far below the 11.3 b of potential scattering alone. Linearizing U-238 capture on `resonance_grid(u8, 1, 200)` increases the grid from 2 270 to 4 716 points.

The k-meter now calculates p from your capture cross section on your grid: **k∞ = 1.497**. Why is this so much higher than on Day 1? Compare the resonance integral (14.9 b) with Hellstrand's 22.7 b, and check where our list of resonances ends. Also: what should 0 K mean for nuclei in a hot fuel pellet?
