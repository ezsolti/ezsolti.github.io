Every k so far belongs to an infinite lattice. A real core is finite, its neutrons leak out, and it runs at k = 1, not 1.40. The lattice code cannot model the core, but it can ask what spectrum the lattice would have in a core that is exactly critical. The answer is the **fundamental mode**: far from the edges of a large, uniform reactor the flux has one shape in space, the same in every group, with a current along **B**:

$$\phi(\mathbf r, E) = \psi(E)\,e^{i\mathbf B\cdot\mathbf r}.$$

The **buckling** B² measures how fast that shape bends; a bare cylinder of radius R and height H has B² = (2.405/R)² + (π/H)². Today we find the B² at which the lattice is critical, and its spectrum there, by the P1 and B1 methods.

`b1_cell(track)` returns Day 20's cell homogenised with Day 21's weights: `(total, S0, S1, nu_fission, chi)`. The data are **not** transport corrected: the anisotropy is now in S₁, the first Legendre moment of the scattering matrix, S₁(g→h) = μ̄\_g S₀(g→h).

### Step 1: The P1 equations

Put the mode into the transport equation and keep the angular flux to first order in direction: a scalar flux ψ\_g and a current J\_g per group.

$$\Sigma_g\psi_g - \sum_h S_0(h\to g)\,\psi_h + iB\,J_g = \chi_g,\qquad 3\,\alpha_g\Sigma_g\,J_g - 3\sum_h S_1(h\to g)\,J_h = -iB\,\psi_g,$$

with α\_g = 1 for P1. The second equation is Fick's law in matrix form, J = −iBDψ. Put it into the first and the imaginary units cancel; B²Dψ is the leakage:

$$D = \big(3\,\mathrm{diag}(\alpha\Sigma) - 3\,S_1^\mathsf{T}\big)^{-1},\qquad \big(\mathrm{diag}(\Sigma) - S_0^\mathsf{T} + B^2 D\big)\,\psi = \chi,\qquad k = \nu\Sigma_f\cdot\psi.$$

### Step 2: The B1 factor

P1 truncates the angular flux after the linear term. For an exponential mode in an isotropically scattering medium the exact transport answer has the same form with

$$\alpha(B, \Sigma) = \frac{x^2\arctan x}{3\,(x - \arctan x)},\qquad x = \frac{B}{\Sigma}.$$

That is **B1**. For small x the formula cancels to nothing and needs its series, α ≈ 1 + (4/15)x² − (12/175)x⁴. For B² < 0 (x = iy) the arctangent becomes artanh: α = y² artanh y / (3(artanh y − y)). Write `b1_alpha(B2, sigma)`, elementwise in `sigma`.

### Step 3: The spectrum at a given buckling

Write `b1_spectrum(total, S0, S1, nu_fission, chi, B2, b1=True)`: α (or 1 if not `b1`), D, ψ and k as in Step 1. Return `(k, psi, D_g)`, with D\_g = (Dψ)\_g/ψ\_g the diffusion coefficient that the mode's own current defines in each group. In one group P1 gives the textbook k = νΣ\_f/(Σ\_a + B²D), D = 1/(3(Σ − Σ\_s1)).

### Step 4: The critical buckling

k falls as B² grows. Find k = 1 by the secant method, from B² = 0 (k∞) and B² = ±10⁻³ cm⁻² (the sign of k∞ − 1):

$$B^2_{n+1} = B^2_n + (1 - k_n)\,\frac{B^2_n - B^2_{n-1}}{k_n - k_{n-1}}.$$

Write `critical_buckling(total, S0, S1, nu_fission, chi, b1=True, tol, max_it)`, returning `(B2, k_inf, history)`. A medium with k∞ < 1 has a negative critical buckling: it can only be critical when fed from outside.

### What you should see

The k-meter still shows k∞ = 1.4041. Behind it the critical buckling is **7.70 × 10⁻³ cm⁻²** with B1 and 7.41 × 10⁻³ with P1 (ENDF/B-VIII.0: 6.95 × 10⁻³). A bare core 3.4 m wide and 3.66 m tall of this fresh lattice has B² = 2.7 × 10⁻⁴ cm⁻² and k\_eff = 1.3854: about 960 pcm of leakage. At the critical buckling 28 % of the neutrons leak, 69 % of them above 0.1 MeV. The thermal flux per fission neutron falls to 70 % of the infinite lattice's, the fast only to 79 %. What does leakage do to the spectrum, and why?
