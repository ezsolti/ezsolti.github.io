Every k so far belongs to an infinite lattice. A real core is finite, its neutrons leak out, and it runs at k = 1, not 1.40. A lattice code does not model the whole core. But it can compute the spectrum that the lattice would have in a core that is exactly critical. For this it uses the **fundamental mode**. Far from the edges of a large, uniform reactor, the flux has the same shape in space in every group, and only its size differs from group to group. With r the position, E the energy and **B** a constant vector, this shape is

$$\phi(\mathbf r, E) = \psi(E)\,e^{i\mathbf B\cdot\mathbf r}.$$

The **buckling** B² measures the curvature of that shape, and the net current flows along **B**. A bare cylinder of radius R and height H has B² = (2.405/R)² + (π/H)², where 2.405 is the first zero of the Bessel function J₀. Today we find the B² at which the lattice is critical, and its spectrum there, by the P1 and B1 methods.

The starter code already imports what you need. `b1_cell(dataset)` returns Day 20's cell, homogenised with Day 21's weights: `(total, S0, S1, nu_fission, chi)`. These data are **not** transport corrected. The anisotropy is now in S₁, the first Legendre moment of the scattering matrix. The exact S₁(g→h) is the mean cosine of the scatterings from group g to group h, times S₀(g→h). Our library does not store it, so we approximate it as S₁(g→h) = μ̄\_g S₀(g→h), with μ̄\_g the mean cosine of all scatterings in group g (Day 18). This gives the right total over h, μ̄\_g Σ\_s,g, but spreads it over the groups h in the same way as S₀. In reality the scatterings with a small energy loss are the forward ones: for hydrogen, cos θ = √(E′/E) in the lab. So the exact S₁ is larger for g→g and the nearby groups, and smaller for large energy losses. The B1 factor of Step 2 is given, because most of its code handles numerical limits:

```python
import math
import numpy as np
from advent.checks.day23 import b1_cell


def b1_alpha(B2, sigma):
    """B1 factor alpha(B^2, Sigma) of each group (given).

    Parameters
    ----------
    B2 : float
        Buckling in 1/cm^2, positive or negative.
    sigma : numpy.ndarray
        Total cross section of each group in 1/cm.

    Returns
    -------
    numpy.ndarray
        alpha, one value per group.
    """
    s = np.asarray(sigma, dtype=float)
    x2 = B2 / s ** 2
    out = np.empty_like(s)
    small = np.abs(x2) < 1e-4
    out[small] = 1 + 4 / 15 * x2[small] - 12 / 175 * x2[small] ** 2
    big = ~small
    if B2 > 0:
        x = np.sqrt(x2[big])
        a = np.arctan(x)
        out[big] = x * x * a / (3 * (x - a))
    elif B2 < 0:
        y = np.sqrt(-x2[big])
        a = np.arctanh(np.minimum(y, 1 - 1e-12))
        out[big] = y * y * a / (3 * (a - y))
    return out
```

### Step 1: The P1 equations

Put the mode into the transport equation, and expand the angular flux in the direction of flight. Keep only the constant and the linear term: this is the P1 approximation. What remains in each group is a scalar flux ψ\_g and a current J\_g, per fission neutron born:

$$\Sigma_g\psi_g - \sum_h S_0(h\to g)\,\psi_h + iB\,J_g = \chi_g,\qquad 3\,\alpha_g\Sigma_g\,J_g - 3\sum_h S_1(h\to g)\,J_h = -iB\,\psi_g,$$

with α\_g = 1 for P1. The second equation is Fick's law in matrix form, J = −iBDψ. Put it into the first, and the imaginary units cancel. B²Dψ is the leakage:

$$D = \big(3\,\mathrm{diag}(\alpha\Sigma) - 3\,S_1^\mathsf{T}\big)^{-1},\qquad \big(\mathrm{diag}(\Sigma) - S_0^\mathsf{T} + B^2 D\big)\,\psi = \chi,\qquad k = \nu\Sigma_f\cdot\psi.$$

### Step 2: The B1 factor

P1 keeps only the constant and the linear term of the angular flux. For the exponential mode in a medium that scatters isotropically, the transport equation can also be solved exactly. The exact solution has the same form as the P1 equations of Step 1, with

$$\alpha(B, \Sigma) = \frac{x^2\arctan x}{3\,(x - \arctan x)},\qquad x = \frac{B}{\Sigma}.$$

The P1 equations with this α are called the B1 equations. For small x, the numerator and the denominator both go to 0, and the code uses the series α ≈ 1 + (4/15)x² − (12/175)x⁴. It follows from arctan x = x − x³/3 + x⁵/5 − x⁷/7 + …: then x² arctan x = x³(1 − x²/3 + x⁴/5) and 3(x − arctan x) = x³(1 − 3x²/5 + 3x⁴/7), and the ratio of the two brackets is 1 + (4/15)x² − (12/175)x⁴ + … . For B² < 0 (x = iy), the arctangent becomes artanh: α = y² artanh y / (3(artanh y − y)). This is implemented as `b1_alpha(B2, sigma)` in the starter code.

### Step 3: The spectrum at a given buckling

Take α from `b1_alpha` (or α = 1 for P1, when `b1` is False), and solve Step 1 for D, ψ and k. Also return D\_g = (Dψ)\_g/ψ\_g. This is the diffusion coefficient of group g defined by the current of the mode itself: J\_g = −iB D\_g ψ\_g.

```python
def b1_spectrum(total, S0, S1, nu_fission, chi, B2, b1=True):
    """Fundamental-mode spectrum at a given buckling.

    Parameters
    ----------
    total : numpy.ndarray
        Total cross section of each group in 1/cm (not transport corrected).
    S0, S1 : numpy.ndarray
        G x G scattering matrices, P0 and P1, [g, h] from g to h.
    nu_fission : numpy.ndarray
        nuSigma_f of each group in 1/cm.
    chi : numpy.ndarray
        Fission spectrum.
    B2 : float
        Buckling in 1/cm^2.
    b1 : bool, optional
        True for B1, False for P1 (alpha = 1).

    Returns
    -------
    k : float
        Multiplication factor at this buckling.
    psi : numpy.ndarray
        Spectrum per fission neutron.
    D : numpy.ndarray
        Diffusion coefficient of each group in cm.
    """
    pass
```

In one group, P1 gives the textbook k = νΣ\_f/(Σ\_a + B²D), with D = 1/(3(Σ − Σ\_s1)).

### Step 4: The critical buckling

k falls as B² grows. Find the B² with k = 1 by the secant method. It needs two starting points. The first is B²₀ = 0, where k = k∞. The second is B²₁ = +10⁻³ cm⁻² if k∞ > 1, because then leakage must lower k, and −10⁻³ cm⁻² if k∞ < 1. Each new point is where the straight line through the last two points (B², k) reaches k = 1, with k\_n the k at B²\_n:

$$B^2_{n+1} = B^2_n + (1 - k_n)\,\frac{B^2_n - B^2_{n-1}}{k_n - k_{n-1}}.$$

Stop when |k − 1| < `tol`.

```python
def critical_buckling(total, S0, S1, nu_fission, chi, b1=True, tol=1e-7,
                      max_it=50):
    """Buckling at which the lattice is critical.

    Parameters
    ----------
    total, S0, S1, nu_fission, chi
        As in b1_spectrum.
    b1 : bool, optional
        True for B1, False for P1.
    tol : float, optional
        Stop when |k - 1| is below this.
    max_it : int, optional
        Largest number of secant steps.

    Returns
    -------
    B2 : float
        Critical buckling in 1/cm^2.
    k_inf : float
        k at B2 = 0.
    history : list of tuple
        (B2, k) of every step, the two starting points included.
    """
    pass
```

A medium with k∞ < 1 has a negative critical buckling: it can only have a steady flux when a source outside it sends neutrons in.

### What you should see

The k-meter still shows k∞ = 1.4041. Behind it, the critical buckling is **7.72 × 10⁻³ cm⁻²** with B1. To see what this means in a power reactor, take a bare cylindrical core of the size of a three-loop PWR, 3.4 m wide and 3.66 m tall (B² = 2.7 × 10⁻⁴ cm⁻²). Made of this lattice with fresh fuel and with no boron or control rods, it has k\_eff = 1.3854. So leakage costs only about 960 pcm, because the core is large compared with the distance a neutron travels (Theory). Boron and control rods hold down the rest of the excess reactivity. Most of the neutrons that leak are fast, so the spectrum at the critical buckling is harder than in the infinite lattice.
