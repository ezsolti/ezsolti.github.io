The neutron transport problem is now completely solved in the unit cell. Day 20 gave the flux φ\_i,g in every ring i and group g. Everything that a lattice code passes on to a core simulator is computed from these fluxes. Today we use them in three ways: for the exact four factors, for the ratio of the thermal fluxes in the water and in the fuel, and for the group constants that a core simulator needs. We first compute the group constants of the whole cell in all 38 groups, and then in two groups.

The starter code already imports what you need. `cell(dataset)` returns Day 20's converged solution for either data set, `"ours"` or `"endf"`: `(regions, volumes, phi, chi, k)`, with `phi[i, g]` for 3 fuel and 3 water rings. The flux has an arbitrary normalisation. Everything today is a ratio of fluxes or of reaction rates, so the normalisation does not matter. The one-line formulas are given, and so is the collapse of Step 4, which repeats the weighting of Step 3:

```python
import numpy as np
from advent.checks.day21 import cell

thermal = lambda bounds, cut=0.625: np.asarray(bounds, dtype=float)[:-1] <= cut * 1.0001   # Steps 1, 2
two_group_k = lambda c: float(np.asarray(c["nu_fission"]) @ np.linalg.solve(
    np.diag(c["total"]) - np.asarray(c["scatter"]).T, c["chi"]))   # Step 5
```

`thermal(bounds)` is True for the thermal groups, whose upper bound is at most 0.625 eV. The factor 1.0001 allows for rounding in the stored bounds.

### Step 1: Four factors from reaction rates

Since Day 1, the four factors have come from models. Now they can be computed from reaction rates. Write A for the absorption rate in the whole cell and νF for the production rate. The label "th" means a sum over the thermal groups only, and "fuel" a sum over the fuel rings only. Define the factors from these rates:

$$A = \sum_{i,g} V_i\,\Sigma_{a,i,g}\,\phi_{i,g},\qquad \nu F = \sum_{i,g} V_i\,\nu\Sigma_{f,i,g}\,\phi_{i,g},$$

$$\varepsilon = \frac{\nu F}{\nu F_\text{th}},\qquad p = \frac{A_\text{th}}{A},\qquad f = \frac{A_\text{th,fuel}}{A_\text{th}},\qquad \eta = \frac{\nu F_\text{th}}{A_\text{th,fuel}}.$$

Their product is νF/A. As on Day 20, no neutron leaks out of the cell, so this product is exactly k∞.

```python
def rate_factors(regions, volumes, phi, bounds, fuel, cut=0.625):
    """Four factors of the cell from its reaction rates.

    Parameters
    ----------
    regions : list of dict
        Group data of each ring, with "absorption" and "nu_fission" in 1/cm.
    volumes : numpy.ndarray
        Ring areas V_i in cm^2.
    phi : numpy.ndarray
        Flux phi[i, g] of each ring and group.
    bounds : numpy.ndarray
        Group bounds in eV, from high to low.
    fuel : sequence of bool
        True for the fuel rings.
    cut : float, optional
        Thermal cut in eV.

    Returns
    -------
    dict
        {"epsilon": ..., "p": ..., "f": ..., "eta": ...}.
    """
    pass
```

### Step 2: The disadvantage factor

Most neutrons slow down to thermal energies in the water, and most thermal neutrons are absorbed in the fuel. So the thermal flux in the fuel is lower than in the water. The **disadvantage factor** is the ratio of the volume-averaged thermal fluxes:

$$\zeta = \frac{\bar\phi_\text{th,water}}{\bar\phi_\text{th,fuel}}.$$

Here φ\_th of a ring is its flux summed over the thermal groups. The classical formula for the thermal utilisation is f = Σ\_a,F V\_F / (Σ\_a,F V\_F + ζ Σ\_a,M V\_M), with Σ\_a and V the thermal absorption cross section and the volume of the fuel (F) and of the moderator (M). In this formula, ζ is the only difference between the real cell and a homogeneous mixture of the same materials. So ζ plays the same role for the thermal group as the escape cross section Σ\_e played for the resonances on Days 14–16: with it, a formula for a homogeneous mixture gives the result of the real cell. There is one difference. Σ\_e came from the geometry alone and could be computed before the flux was known. Here ζ comes from Day 20's flux, so it describes the cell but does not predict it. Older methods (for example the Amouyal–Benoist–Horowitz, or ABH, method) estimated ζ from the geometry and the cross sections, with collision probabilities in the same spirit as Day 14.

```python
def disadvantage_factor(phi, volumes, fuel, bounds, cut=0.625):
    """Thermal flux of the water over that of the fuel.

    Parameters
    ----------
    phi : numpy.ndarray
        Flux phi[i, g] of each ring and group.
    volumes : numpy.ndarray
        Ring areas V_i in cm^2.
    fuel : sequence of bool
        True for the fuel rings.
    bounds : numpy.ndarray
        Group bounds in eV.
    cut : float, optional
        Thermal cut in eV.

    Returns
    -------
    float
        The disadvantage factor zeta.
    """
    pass
```

### Step 3: Homogenise

A core simulator does not model the rings of a cell. In each group, it needs one set of cross sections for the whole cell, chosen so that they give the same reaction rates as the rings. So weight the data of each ring with its flux and volume. The scattering matrix Σ\_s(g→h) is weighted with the flux of the group g that the neutrons scatter from:

$$\bar\Sigma_{x,g} = \frac{\sum_i V_i\,\phi_{i,g}\,\Sigma_{x,i,g}}{\sum_i V_i\,\phi_{i,g}},\qquad \bar\Sigma_s(g\to h) = \frac{\sum_i V_i\,\phi_{i,g}\,\Sigma_{s,i}(g\to h)}{\sum_i V_i\,\phi_{i,g}},\qquad \bar\phi_g = \frac{\sum_i V_i\phi_{i,g}}{\sum_i V_i}.$$

```python
def homogenize(regions, volumes, phi):
    """Flux-volume weighted group data of the whole cell.

    Parameters
    ----------
    regions : list of dict
        Group data of each ring: "total", "absorption", "nu_fission",
        "dtr" (one value per group) and "scatter" (G x G, from g to h).
    volumes : numpy.ndarray
        Ring areas V_i in cm^2.
    phi : numpy.ndarray
        Flux phi[i, g] of each ring and group.

    Returns
    -------
    dict
        The same keys for the cell, plus "phi", the cell-averaged flux
        of each group.
    """
    pass
```

### Step 4: Collapse to two groups

Light-water core simulators use two groups: fast (above 0.625 eV) and thermal. The collapse weights Step 3's cell data with the cell's own spectrum φ̄\_g, the same weighting again, now over the groups:

$$\Sigma_{x,G} = \frac{\sum_{g\in G}\bar\Sigma_{x,g}\,\bar\phi_g}{\sum_{g\in G}\bar\phi_g},\quad \Sigma_s(G\to H) = \frac{\sum_{g\in G}\sum_{h\in H}\bar\Sigma_s(g\to h)\,\bar\phi_g}{\sum_{g\in G}\bar\phi_g},\quad \chi_G = \sum_{g\in G}\chi_g,\quad D_G = \frac{1}{3\,\Sigma_{\text{tr},G}}.$$

The regions already carry the transport-corrected total cross section Σ\_tr (Day 18) as "total". So Σ\_tr,G is the collapsed "total", and it gives the group diffusion coefficient D\_G directly. The key "dtr" in `homogenize` is Day 18's transport correction Δ\_tr, and it is averaged like the other cross sections.

```python
def collapse(cell, bounds, chi, cut=0.625):
    """Two-group constants (fast, thermal) of a homogenised cell (given).

    Parameters
    ----------
    cell : dict
        The output of homogenize.
    bounds : numpy.ndarray
        Group bounds in eV.
    chi : numpy.ndarray
        Fission spectrum per group.
    cut : float, optional
        Thermal cut in eV.

    Returns
    -------
    dict
        Two values each for "total", "absorption", "nu_fission", "chi",
        "D" and "phi", and the 2 x 2 "scatter".
    """
    th = thermal(bounds, cut)
    groups = [~th, th]
    phi = np.asarray(cell["phi"], dtype=float)
    out = {"phi": np.array([phi[m].sum() for m in groups])}
    for key in ("total", "absorption", "nu_fission"):
        x = np.asarray(cell[key], dtype=float)
        out[key] = np.array([(x[m] * phi[m]).sum() / phi[m].sum() for m in groups])
    S = np.asarray(cell["scatter"], dtype=float)
    out["scatter"] = np.array([[(S[np.ix_(a, c)] * phi[a][:, None]).sum() / phi[a].sum()
                                for c in groups] for a in groups])
    out["chi"] = np.array([np.asarray(chi)[m].sum() for m in groups])
    out["D"] = 1.0 / (3.0 * out["total"])
    return out
```

### Step 5: k from two groups

Take one fission neutron, born with the spectrum χ, in an infinite medium made of the homogenised cell. Its flux φ in the two groups solves the balance (diag Σ\_t − Σ\_sᵀ)φ = χ: in each group, the collisions equal the fission source plus the neutrons scattered into the group. This one neutron produces k = νΣ\_f·φ neutrons in the next generation, and this is k∞. It is the one-line `two_group_k(c)` in the starter code. Its argument c is the dict of two-group constants that collapse returns. Flux-volume weighting keeps every reaction rate, so the two-group k is exactly the 38-group k∞. Check it.

### What you should see

Your four factors multiply to **k∞ = 1.4041**, and the two-group k of Step 5 is the same number. This shows that the homogenisation and the collapse preserved the reaction rates. The disadvantage factor is 1.122. Day 24 compares the factors one by one with a Monte Carlo reference.
