Days 15 and 16 gave us two pieces. Day 15 wrote the escape probability of an isolated rod as two rational terms (Carlvik). Each term acts like a homogeneous mixture with a constant extra background, so a lattice code can read the rod's cross sections from tables that were made once for homogeneous mixtures. Day 16 added the neighbouring rods with the Dancoff correction C, and used it in a pointwise flux calculation between 200 and 3 eV. Day 16's formula for the escape into the lattice works for any P, also for Carlvik's. But it gives the escape probability as a number for each Σ\_t, not in the form of Day 15's two terms. To read the tables, we need that form: the α\_n give the backgrounds at which we read, and the β\_n give the weights of the two readings.

Today we put the two pieces together. Step 1 shows that Carlvik's escape probability with the Dancoff correction is again a sum of two rational terms, with new coefficients that depend on C. Steps 2 and 3 then build a self-shielding table and read it in every group, with the two backgrounds of the rod in its lattice. This recipe, Carlvik's two terms with a Dancoff correction and a table lookup, is known as **Stamm'ler's method** (Stamm'ler and Abbate, 1983). Its physics is the same as the previous two days. What it adds is the algebra of Step 1, which turns those days into one procedure that a lattice code can run in every group. Legacy versions of codes like WIMS and CASMO self-shield in this way.

Everything stays per U-238 atom at 900 K, with λ = 0.2. The starter code already imports what you need. `ir_group` is Day 12's group average with the IR flux. The table of Step 2 is given.

```python
import math
import numpy as np
from advent.reference.day12 import ir_group, sigma_p
```

### Step 1: Two rational terms for the rod in its lattice

We start from Carlvik's escape probability of the isolated rod (Day 15), with Σ\_e = 1/ℓ̄ the escape cross section of the rod:

$$P = \frac{4\Sigma_e}{\Sigma_t + 2\Sigma_e} - \frac{3\Sigma_e}{\Sigma_t + 3\Sigma_e} = \frac{\Sigma_e\,(\Sigma_t + 6\Sigma_e)}{(\Sigma_t + 2\Sigma_e)(\Sigma_t + 3\Sigma_e)}.$$

The second form puts the two terms over a common denominator: 4(Σ\_t + 3Σ\_e) − 3(Σ\_t + 2Σ\_e) = Σ\_t + 6Σ\_e. Day 16 corrected P for the neighbouring rods:

$$P_\text{FM} = \frac{P\,(1 - C)}{1 - C\,\big(1 - \Sigma_t P/\Sigma_e\big)}.$$

Here Σ\_tP/Σ\_e is Day 16's Σℓ̄P. We put Carlvik's P into this formula. First, we bring the bracket in the denominator onto the common denominator of P:

$$1 - \frac{\Sigma_t P}{\Sigma_e} = \frac{(\Sigma_t + 2\Sigma_e)(\Sigma_t + 3\Sigma_e) - \Sigma_t(\Sigma_t + 6\Sigma_e)}{(\Sigma_t + 2\Sigma_e)(\Sigma_t + 3\Sigma_e)} = \frac{\Sigma_e\,(6\Sigma_e - \Sigma_t)}{(\Sigma_t + 2\Sigma_e)(\Sigma_t + 3\Sigma_e)}.$$

In the numerator of this fraction, the products give Σ\_t² + 5Σ\_tΣ\_e + 6Σ\_e² − Σ\_t² − 6Σ\_tΣ\_e = 6Σ\_e² − Σ\_tΣ\_e. Now we multiply the numerator and the denominator of P\_FM by (Σ\_t + 2Σ\_e)(Σ\_t + 3Σ\_e). The result is a first-degree polynomial in Σ\_t over a second-degree one:

$$P_\text{FM} = \frac{(1 - C)\,\Sigma_e\,(\Sigma_t + 6\Sigma_e)}{\Sigma_t^2 + (5 + C)\,\Sigma_e\Sigma_t + 6\,(1 - C)\,\Sigma_e^2}.$$

For C = 0 the denominator is (Σ\_t + 2Σ\_e)(Σ\_t + 3Σ\_e) again. For any C, it can also be written as a product of two factors, (Σ\_t + α\_1Σ\_e)(Σ\_t + α\_2Σ\_e). Multiplying this out shows that α\_1 + α\_2 = 5 + C and α\_1α\_2 = 6(1 − C), so α\_1 and α\_2 are the two roots of

$$\alpha^2 - (5 + C)\,\alpha + 6\,(1 - C) = 0.$$

A fraction with a first-degree numerator and two different first-degree factors in the denominator can always be split into two fractions, one for each factor (partial fractions). This gives two terms of Day 15's n-term rational form:

$$P_\text{FM} = \sum_{n=1}^{2} \beta_n\,\frac{\alpha_n\Sigma_e}{\Sigma_t + \alpha_n\Sigma_e},\qquad \beta_n\alpha_n = \frac{(1 - C)(6 - \alpha_n)}{\alpha_m - \alpha_n},\quad m \ne n.$$

To find β\_nα\_n, multiply both forms of P\_FM by (Σ\_t + α\_nΣ\_e) and set Σ\_t = −α\_nΣ\_e. Only the n-th term is left on the right. So the rod in its lattice is again two homogeneous mixtures. Their backgrounds per U-238 atom are σ₀,n = σ\_b + α\_nΣ\_e/N\_r. For C = 0 the formulas give back Carlvik's α = (2, 3) and β = (2, −1).

Write `lattice_terms(C)`. It returns the α\_n and β\_n for a given Dancoff correction C. It does not compute C itself; C comes from Day 16.

```python
def lattice_terms(C):
    """Two rational terms of the escape probability of a rod in a lattice.

    Parameters
    ----------
    C : float
        Dancoff correction of the lattice, 0 <= C < 1 (Day 16).

    Returns
    -------
    alphas : tuple of float
        The two alpha_n, smallest first.
    betas : tuple of float
        The two beta_n.
    """
    pass
```

Check that C = 0 gives (2, 3) and (2, −1), and that the two β\_n always add up to 1.

### Step 2: The self-shielding table

Day 5's tables were made with the NR flux. Today the table is made with the same flux model that the lookup in Step 3 will use, the IR flux with λ = 0.2 (Day 12). For each σ₀ in a grid, the table holds Day 12's `ir_group` for capture, fission and total. The table depends only on U-238 and on the flux model, not on the rod or the lattice. Building it is a loop over earlier work, so it is given.

```python
def ir_table(energy, xs, bounds, sigma0_grid, lam, sigma_pot,
             reactions=("capture", "fission", "total")):
    """Self-shielding table with the IR flux (given).

    Parameters
    ----------
    energy, xs, bounds, lam, sigma_pot
        As in Day 12's ir_group.
    sigma0_grid : numpy.ndarray
        The backgrounds of the table in b.
    reactions : tuple of str, optional
        The reactions to tabulate.

    Returns
    -------
    dict
        {reaction: array of shape (len(sigma0_grid), number of groups)}.
    """
    return {r: np.array([ir_group(energy, xs, bounds, s0, lam, sigma_pot, r)
                         for s0 in sigma0_grid])
            for r in reactions}
```

### Step 3: The lookup

Day 15 showed that the flux in the rod is the β-weighted sum of the fluxes of the two homogeneous mixtures. So we read the table twice, once for each term, and combine the two results with the right weights.

For term n, interpolate the table at σ₀,n, linearly in ln σ₀. This gives the group cross sections σ\_n of that mixture. Its group flux per unit lethargy, relative to the moderator's flux, follows from the same values (Theory):

$$\phi_n = \frac{\lambda\sigma_p + \sigma_{0,n}}{\sigma_{a,n} + \lambda\sigma_{s,n} + \sigma_{0,n}},$$

with σ\_a = σ\_c + σ\_f and σ\_s = σ\_t − σ\_a. The flux in the rod is φ = Σβ\_nφ\_n. A reaction rate in the rod is the same weighted sum of the reaction rates of the two mixtures, Σβ\_nσ\_nφ\_n. The effective cross section is this rate divided by the flux:

$$\sigma_\text{eff} = \frac{\sum_n \beta_n\,\sigma_n\,\phi_n}{\sum_n \beta_n\,\phi_n}.$$

```python
def equivalence(table, sigma0_grid, sigma0s, betas, lam, sigma_pot):
    """Shielded group cross sections of a rod from a table.

    Parameters
    ----------
    table : dict
        The table from ir_table.
    sigma0_grid : numpy.ndarray
        Its backgrounds in b.
    sigma0s : sequence of float
        The backgrounds sigma_0,n of the rod's terms in b.
    betas : sequence of float
        Their weights beta_n.
    lam : float
        lambda of the absorber.
    sigma_pot : float
        Potential scattering of the absorber in b.

    Returns
    -------
    xs_eff : dict
        {reaction: shielded group values in b}.
    phi : numpy.ndarray
        Group flux per unit lethargy, relative to the moderator's.
    """
    pass
```

### What you should see

For C = 0.298, the rod's two backgrounds are 61 b and 243 b.

The k-meter now reads the table in every group above 0.625 eV. The resonance integral is 22.3 b, and **k∞ = 1.3746**, 136 pcm above Day 16.
