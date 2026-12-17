Until yesterday, every improvement went into a four-factor formula. A lattice code works differently. It describes each region of the cell by a set of group data, and then solves the neutron balance with them. Up to now, a region meant a material, such as the fuel or the water. From now on we use the word more generally: a region is a part of the cell in which we take the flux and the neutron source to be constant (flat). A material can therefore be split into several regions of the same composition, so that the calculation can follow how the flux changes across the cell. From Day 19 on, for example, the fuel and the water are each split into three rings. Today we build these group data for the fuel and for the water, correct the treatment of inelastic scattering, prepare the transport correction that the next days need, and compute the first multigroup k∞ of the cell, still smeared.

From today on there are **two data sets**. Our own evaluation stays the main workhorse. Next to it, `micro_endf()` holds the same quantities from ENDF/B-VIII.0: a SHEM-281 library made with FRENDY, shielded with the methods of Days 12–17, and collapsed to our 38 groups. The k-meter runs your functions on both. The difference between them shows the effect of our simplified data on k. Our evaluation has only a few resolved resonances: 9 of U-238, up to 189.6 eV, and 11 of U-235, up to 19.3 eV. Above 200 eV, it describes U-238's unresolved resonances by four averages that do not depend on energy (Day 13).

The starter code already imports what you need. It also gives the one-line mean cosine of Step 2:

```python
import math
import numpy as np
from advent.library import micro_ours, micro_endf, chi_ours
from advent.library import cell_geometry, library_weight
from advent.helpers import group_transfer

mean_cosine = lambda A, mu_c: 2 / (3 * A) + np.asarray(mu_c, dtype=float) * (1 - 0.6 / A ** 2)   # Step 2
```

### Step 1: Inelastic scattering

So far, an inelastic collision with U-238 was treated like an elastic one. In an elastic collision with U-238, the neutron loses at most 1.7 % of its energy. In an inelastic collision, the neutron leaves the nucleus in an excited state, and the energy of this excitation is taken from the neutron. So the neutron can lose up to almost 100 % of its energy. To describe how much, we use Weisskopf's evaporation model. It treats the excited nucleus like a hot drop of liquid that emits the neutron, in the same way as a hot drop emits molecules when it evaporates. The energy E′ of the emitted neutron then follows a spectrum f(E′) that depends on a nuclear "temperature" θ, given in energy units:

$$\theta = \sqrt{E/a},\quad a = \frac{A}{10}\ \text{MeV}^{-1},\qquad f(E') = \frac{E'}{\theta^2}\,e^{-E'/\theta},\quad 0 \le E' \le E.$$

Here E is the energy of the incoming neutron, and a is the level density parameter of the nucleus. A faster neutron heats the nucleus more, so θ grows with E. For a group matrix, we need the share of the emitted neutrons that lands in each group. The share emitted below E′ is the cumulative distribution of f, 1 − (1 + x)e^(−x), with x = E′/θ. We divide it by its value at x = E/θ, so that every neutron comes out below E. Then F\_h(E), the share that lands in group h, is the difference of this cumulative distribution between the two boundaries of h. The group matrix averages F\_h over the incoming energies in group g, weighted with the inelastic cross section and the weight function w(E):

$$M_{gh} = \frac{\int_g \sigma_\text{in}(E)\,F_h(E)\,w(E)\,dE}{\int_g w(E)\,dE}.$$

```python
def evaporation_matrix(energy, sigma_in, weight, bounds, A, a_per_mev=0.1):
    """Group matrix of inelastic scattering with an evaporation spectrum.

    Parameters
    ----------
    energy : numpy.ndarray
        Ascending energy grid in eV that contains every group boundary.
    sigma_in : numpy.ndarray
        Inelastic cross section in b, on energy.
    weight : numpy.ndarray
        The weight w(E), on energy.
    bounds : numpy.ndarray
        The G+1 group boundaries in eV, descending.
    A : float
        Mass of the nucleus divided by the neutron mass.
    a_per_mev : float, optional
        Level density parameter per unit of A, in 1/MeV. Default 0.1.

    Returns
    -------
    numpy.ndarray
        G x G array in b, row = from, column = to.
    """
    pass
```

As an example, take a neutron of 3 MeV that scatters inelastically on U-238. With a = 23.8 MeV⁻¹, the temperature is θ = √(3/23.8) MeV ≈ 0.35 MeV, and the neutron comes out with a mean energy of 2θ ≈ 0.7 MeV. So most of these neutrons come out below the fission threshold of U-238, which is about 1 MeV.

### Step 2: The mean cosine

The transport correction of Step 4 needs the mean cosine μ̄ of the scattering angle in the laboratory frame. The textbook value is μ̄ = 2/(3A). It assumes that the target nucleus is at rest, and that neutrons scatter isotropically from it in the centre-of-mass frame. This holds in the slowing-down range. It does not hold for fast neutrons, and it does not hold for thermal neutrons.

**Fast neutrons.** Above about 100 keV, heavy nuclei scatter mostly forward, even in the centre-of-mass frame. The data of each nuclide give the mean cosine in the centre-of-mass frame, μ̄\_c, in `nuc["mu_cm"]`. These values are the first Legendre coefficient of elastic scattering in ENDF/B-VIII.0, and inelastic scattering is treated as isotropic. If the angular distribution in the centre-of-mass frame is linear in the cosine, the mean cosine in the lab follows exactly (Szatmáry, eq. 42.14):

$$\bar\mu = \frac{2}{3A} + \bar\mu_c\left(1 - \frac{3}{5A^2}\right).$$

This formula is the one-line `mean_cosine(A, mu_c)` in the starter code. For μ̄\_c = 0 it gives back 2/(3A).

**Thermal neutrons.** Below a few eV, the hydrogen atom is bound in a water molecule, so it is not a free target at rest. Day 10's scattering law gives the change of energy, and it also gives the scattering angle: for a given E and E′, the momentum transfer α fixes the cosine, μ = (E + E′ − AkTα)/(2√(EE′)). Weighting the kernel with this μ gives its first Legendre moment σ₁(E→E′). Day 10's function `law_kernel` returns the kernel itself as a Python function, `kernel(E, Ep)`, which gives σ(E→E′) in b/eV. The first Legendre moment is a second function, attached to the first one: `kernel.p1(E, Ep)` gives σ₁(E→E′). The mean cosine of group g is then μ̄\_g = Σ\_h σ₁(g→h) / Σ\_h σ₀(g→h). Both matrices come from Day 8's `group_transfer`, on the same points. This is bookkeeping, so the function is given. For oxygen we keep 2/(3A).

```python
def thermal_mean_cosine(kernel, kernel_p1, bounds, weight):
    """Group mean cosines in the thermal range from a kernel (given).

    Parameters
    ----------
    kernel, kernel_p1 : callable
        sigma(E -> E') and its first Legendre moment, in b/eV.
    bounds : numpy.ndarray
        Thermal group boundaries in eV, descending.
    weight : callable
        The weight w(E) inside each group.

    Returns
    -------
    numpy.ndarray
        The mean cosine of each group.
    """
    s0, s1 = group_transfer(kernel, bounds, weight, also=kernel_p1)
    return s1.sum(axis=1) / s0.sum(axis=1)
```

### Step 3: The group data of a region

With the cross sections and the mean cosines of each nuclide, we can now build the group data of a region. For each nuclide, the micro data hold `capture`, `fission`, `nu_fission`, `scatter` and `mu`. `scatter` is a matrix from group g to group h. It contains elastic and inelastic scattering, and in the thermal groups the scattering of bound hydrogen. A region with the number densities N\_m of its nuclides m gets the macroscopic data

$$\Sigma_{a,g} = \sum_m N_m(\sigma_{c} + \sigma_{f})_{m,g},\quad \nu\Sigma_{f,g} = \sum_m N_m\,\nu\sigma_{f,m,g},\quad \Sigma_{s}(g\to h) = \sum_m N_m\,\sigma_{s,m}(g\to h),$$

$$\Sigma_{t,g} = \Sigma_{a,g} + \sum_h \Sigma_s(g\to h),\qquad \Delta_{\text{tr},g} = \sum_m N_m\,\bar\mu_{m,g}\,\sigma_{s,m,g}.$$

Here σ\_s,m,g = Σ\_h σ\_s,m(g→h) is the row sum of the scattering matrix, the total scattering cross section of group g. Δ\_tr is the forward part of the scattering, which Step 4 needs. These sums only multiply and add the data, so `region_library` is given.

```python
def region_library(N, micro):
    """Macroscopic group data of one region (given).

    Parameters
    ----------
    N : dict
        Number densities of the region, {nuclide: 1/(b cm)}.
    micro : dict
        Micro data per nuclide, {nuclide: {"capture", "fission",
        "nu_fission", "scatter", "mu"}}.

    Returns
    -------
    dict
        {"absorption", "nu_fission", "scatter", "total", "dtr"}
        in 1/cm; "scatter" is the G x G matrix.
    """
    out = {"absorption": 0.0, "nu_fission": 0.0, "scatter": 0.0, "dtr": 0.0}
    for nuclide, n in N.items():
        m = micro[nuclide]
        S = np.asarray(m["scatter"], dtype=float)
        out["absorption"] = out["absorption"] + n * (np.asarray(m["capture"])
                                                     + np.asarray(m["fission"]))
        out["nu_fission"] = out["nu_fission"] + n * np.asarray(m["nu_fission"])
        out["scatter"] = out["scatter"] + n * S
        out["dtr"] = out["dtr"] + n * np.asarray(m["mu"]) * S.sum(axis=1)
    out["total"] = out["absorption"] + out["scatter"].sum(axis=1)
    return out
```

### Step 4: The transport correction

From Day 19 on, the transport calculation treats scattering as isotropic in the lab frame. The lab frame is the one that matters here, because the neutron travels through the fuel and the water of the lab. But real scattering is partly forward in the lab, with the lab mean cosine μ̄ of Step 2. A neutron that scatters forward keeps almost its direction, so on its way from the fuel to the water it travels almost as if it had not scattered.

The transport correction describes this with a simple picture. Of the scattering in group g, a fraction μ̄\_g is taken as exactly forward: these neutrons go on in the same direction, as if there had been no collision. The rest, a fraction 1 − μ̄\_g, is taken as isotropic. This split has the same mean cosine as the real scattering. The forward part is the cross section Δ\_tr,g = Σ\_m N\_m μ̄\_m,g σ\_s,m,g of Step 3, which `region_library` already returns as `"dtr"`. A collision that changes nothing can be left out of the calculation. So we subtract Δ\_tr,g from the total cross section, and also from the self-scatter Σ\_s(g→g), because a neutron scattered exactly forward stays in its group. The absorption and the scattering into other groups do not change:

$$\Sigma_{\text{tr},g} = \Sigma_{t,g} - \Delta_{\text{tr},g},\qquad \Sigma_s(g\to g) \to \Sigma_s(g\to g) - \Delta_{\text{tr},g}.$$

```python
def transport_corrected(lib):
    """Group data with the transport correction.

    Parameters
    ----------
    lib : dict
        Group data of a region, from region_library.

    Returns
    -------
    dict
        A copy with "total" replaced by Sigma_tr and the diagonal of
        "scatter" reduced by dtr.
    """
    pass
```

### Step 5: The infinite-medium k

Before Day 19 separates the regions, we can already compute k∞ with the new group data. Smear the regions into one mixture, weighted by their volumes (in our two-dimensional cell, their areas). Then solve the group balance for one fission neutron, born with the fission spectrum χ:

$$\Sigma_{t,g}\,\phi_g = \sum_h \Sigma_s(h\to g)\,\phi_h + \chi_g,\qquad k_\infty = \sum_g \nu\Sigma_{f,g}\,\phi_g.$$

In matrix form the balance is (diag Σ\_t − Sᵀ)φ = χ, with S the scattering matrix, so it is one call of `np.linalg.solve`. Since the source is one fission neutron, the fission neutrons that this flux produces are k∞.

```python
def k_homogeneous(regions, volumes, chi):
    """k-infinity of the regions smeared into one mixture.

    Parameters
    ----------
    regions : dict
        {region: group data from region_library}.
    volumes : dict
        {region: volume (area) in cm2}.
    chi : numpy.ndarray
        Fission spectrum per group.

    Returns
    -------
    k : float
        k-infinity.
    phi : numpy.ndarray
        Group fluxes for one fission neutron.
    """
    pass
```

### What you should see

With inelastic scattering described by the evaporation model, **k∞ = 1.3978**. This is 1209 pcm above Day 17's four-factor k∞. If inelastic scattering is treated as elastic, as before today, k∞ is 1.4109.

With ENDF/B-VIII.0 data, the same method gives **k∞ = 1.3579**, 2105 pcm lower. Most of this difference comes from the 11 hand-typed U-235 resonances of our evaluation. The mean cosines do not change k∞ today, because the transport correction cancels in an infinite medium (Theory). They matter from Day 19 on, when the fuel and the water are separate regions.
