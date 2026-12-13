Yesterday, Wigner's rational approximation P = Σ\_e/(Σ\_t + Σ\_e) turned out to be up to 18 % too low for our rod. Here Σ\_e = 1/ℓ̄ is the escape cross section of the rod (Day 14). The exact escape probability of a cylinder is also a function of Σ\_t(E), so why not use it everywhere? On Day 14 we could, because we computed the flux in the rod pointwise. A lattice code does not do this for every rod. It reads group cross sections from tables that were made once, for homogeneous mixtures, with one row for each background cross section σ₀ (Day 5). The rod can use these tables only if escape changes the flux in the same way as a constant extra background. Wigner's P depends on energy, but the background it adds does not: it is σ\_e = Σ\_e/N\_r per U-238 atom at every energy. The exact P adds a background that changes with energy inside each group, from the peak of a resonance to its wings (Step 1). Every row of the table was made with one background for the whole group, so no row gives the cross sections of the rod. Today we look for an escape probability that is more accurate than Wigner's and still adds only constant backgrounds. Carlvik's answer is a sum of two Wigner-like terms. Each term adds its own constant background, so the cross section of the rod is a weighted sum of two rows of the table instead of one row.

The starter code already imports what you need. `ir_flux` is Day 12's IR flux of a homogeneous mixture. The one-line Bell factor of Step 1 is given.

```python
import numpy as np
from advent.helpers import cylinder_escape
from advent.reference.day12 import ir_flux

bell_factor = lambda x, p: np.asarray(x) * np.asarray(p) / (1 - np.asarray(p))   # Step 1
```

### Step 1: Bell's factor

The simplest correction to Wigner keeps one term and scales the escape cross section: P = aΣ\_e/(Σ\_t + aΣ\_e). This is still one rational term, so the rod still needs only one row of the table. The question is how to find the factor a, called the Bell factor. As for Goldstein and Cohen's λ on Day 12, we use the exact answer: put the exact P into the formula and solve for a:

$$a = \frac{\Sigma_t\,P}{(1 - P)\,\Sigma_e}.$$

This is the one-line `bell_factor(x, p)` in the starter code, with x = Σ\_t/Σ\_e = Σ\_tℓ̄. Evaluate it with the exact cylinder escape probability, as a function of Σ\_tℓ̄. If a were a constant, one term with that a would be exact. Is a constant? If it is not, one term cannot follow the exact P everywhere, and Step 2 adds a second term.

### Step 2: Two rational terms

Write the escape probability as a sum of several Wigner-like terms:

$$P(E) = \sum_n \beta_n\,\frac{\alpha_n\Sigma_e}{\Sigma_t(E) + \alpha_n\Sigma_e},\qquad \sum_n\beta_n = 1,\qquad \sum_n\beta_n\alpha_n = 1.$$

The first condition gives P = 1 for Σ\_t = 0, the transparent limit. The second gives P → Σ\_e/Σ\_t = 1/(Σ\_tℓ̄) for large Σ\_t, the black limit (Day 14). Wigner's formula is one term, with α = β = 1. Carlvik's two terms for a cylinder are α = (2, 3) and β = (2, −1):

$$P_\text{C}(E) = 2\,\frac{2\Sigma_e}{\Sigma_t(E) + 2\Sigma_e} - \frac{3\Sigma_e}{\Sigma_t(E) + 3\Sigma_e}.$$

Carlvik chose these numbers so that P\_C also has the right slope near the transparent limit: for a cylinder, the exact P is close to 1 − (2/3)Σ\_tℓ̄ when Σ\_tℓ̄ is small, while Wigner's P is close to 1 − Σ\_tℓ̄ (Theory).

```python
def rational_escape(sigma_t, lbar, alphas, betas):
    """Rational escape probability with any number of terms.

    Parameters
    ----------
    sigma_t : numpy.ndarray
        Macroscopic total cross sections of the body in 1/cm.
    lbar : float
        Mean chord of the body in cm.
    alphas, betas : sequence of float
        The coefficients alpha_n and beta_n, e.g. (2, 3) and (2, -1).

    Returns
    -------
    numpy.ndarray
        P, one value per sigma_t.
    """
    pass
```

Compare it with `cylinder_escape`, for Wigner and for Carlvik.

### Step 3: Equivalence

Put a rational P into Day 14's rod flux. Then each term gives the IR flux of a homogeneous mixture, with its own constant background (Theory shows why):

$$\varphi(E) = \sum_n \beta_n\,\varphi_\text{IR}(E;\ \sigma_{0,n}),\qquad \sigma_{0,n} = \sigma_b + \frac{\alpha_n\Sigma_e}{N_r}.$$

```python
def equivalent_flux(energy, xs, N_r, sigma_b, lam, sigma_p, lbar, alphas, betas):
    """Flux in the rod as a sum of homogeneous IR fluxes.

    Parameters
    ----------
    energy : numpy.ndarray
        Energies in eV.
    xs : dict
        Pointwise cross sections of U-238 in b, on energy.
    N_r : float
        Number density of U-238 in the fuel in 1/(b cm).
    sigma_b : float
        Background of the other fuel nuclides per U-238 atom in b.
    lam : float
        lambda of U-238.
    sigma_p : float
        Potential scattering of U-238 in b.
    lbar : float
        Mean chord of the rod in cm.
    alphas, betas : sequence of float
        The coefficients of the rational escape probability.

    Returns
    -------
    numpy.ndarray
        phi(E), one value per energy.
    """
    pass
```

The check compares it with Day 14's `rod_flux` for the same rational P. It is the same flux, computed the other way.

### What you should see

Wigner is up to 18 % low, Carlvik is within 3.4 %. Our rod's two backgrounds are about 117 b and 171 b. Each is one lookup in a Bondarenko table (Day 17).

The k-meter uses your `equivalent_flux` between 200 and 3 eV, and **k∞ = 1.3227**, 69 pcm below Day 14.
