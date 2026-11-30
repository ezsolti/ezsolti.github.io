Day 16 put the rod in its lattice, but only between 200 and 3 eV, and only with a pointwise flux. A lattice code does not solve for a pointwise flux in every rod: it looks group cross sections up in a table made once, at a few dilutions, for a homogeneous mixture. Day 15 showed why that works: with a rational escape probability the rod is a weighted sum of homogeneous mixtures. Today we make the Dancoff-corrected escape rational again, build the table, and do the lookup in every group, Day 13's probability tables included. This is how WIMS- and CASMO-type codes self-shield, and it completes the resonance treatment.

Everything stays per U-238 atom at 900 K, with λ = 0.2.

### Step 1: Carlvik in the lattice

Insert Carlvik's P into Day 16's escape into the lattice. Since (x+2)(x+3) − x(x+6) = 6 − x, the result is again a linear over a quadratic polynomial, which splits into two rational terms:

$$P_\text{FM}(x) = \frac{(1 - C)(x + 6)}{x^2 + (5 + C)\,x + 6\,(1 - C)} = \sum_n \frac{\beta_n\alpha_n}{x + \alpha_n},$$

$$\alpha_n:\ \alpha^2 - (5 + C)\,\alpha + 6\,(1 - C) = 0,\qquad \beta_n\alpha_n = \frac{(1 - C)(6 - \alpha_n)}{\alpha_m - \alpha_n},\ m \ne n.$$

This is **Stamm'ler's method** (Stamm'ler and Abbate, 1983): a two-term rational approximation of the rod's collision probability, whose terms say at which dilutions to read the tables. Write `dancoff_coefficients(C)`, returning `(alphas, betas)`. C = 0 must give back Carlvik's (2, 3) and (2, −1), and the betas always sum to 1.

### Step 2: The self-shielding table

The table must be made with the same flux that the lookup will assume, here the IR flux with λ = 0.2. Write `ir_table(energy, xs, bounds, sigma0_grid, lam, sigma_pot)`: for each σ₀ in the grid, Day 12's `ir_group` for capture, fission and total, as `{reaction: array[sigma0, group]}`. The table knows nothing about the rod or the lattice; it is a property of U-238 alone.

### Step 3: The lookup

Each term is a homogeneous mixture with background σ₀,n = σ\_b + α\_n/(N\_r l̄). For each, interpolate the table in ln σ₀ and take the group's IR flux per unit lethargy (exact for IR-weighted averages, Day 12). Every reaction is then a flux-weighted combination of the two lookups:

$$\phi_n = \frac{\lambda\sigma_p + \sigma_{0,n}}{\sigma_{a,n} + \lambda\sigma_{s,n} + \sigma_{0,n}},\qquad \sigma_\text{eff} = \frac{\sum_n \beta_n\,\sigma_n\,\phi_n}{\sum_n \beta_n\,\phi_n},\qquad \phi = \sum_n\beta_n\phi_n.$$

Write `equivalence(table, sigma0_grid, sigma0s, betas, lam, sigma_pot)`, returning `(xs_eff, phi)`.

### Step 4: The generalized Stamm'ler method

Step 1 got its terms from two formulas in a row, Carlvik's P and Dancoff's. In a rod cluster or an assembly with water holes no formula gives the rod's escape. Hébert and Marleau (1991) kept the form and found its coefficients by **collocation** on escape probabilities computed in the real geometry. Keep the shape of Step 1 with both exact limits built in, P\_FM(0) = 1 and P\_FM → (1 − C)/x:

$$P_\text{FM}(x) = \frac{(1 - C)\,x + d_0}{x^2 + d_1 x + d_0},\qquad d_0\,(p_i - 1) + d_1\,p_i x_i = (1 - C)\,x_i - p_i x_i^2.$$

Two points give a 2×2 linear system for d₀ and d₁. The α\_n are the roots of α² − d₁α + d₀ = 0, and β\_nα\_n = (d₀ − (1 − C)α\_n)/(α\_m − α\_n). Write `collocation_coefficients(x_points, p_points, C)`. Collocating on Step 1's own P\_FM must return Step 1's terms. For our rod the real geometry is Day 16's exact cylinder in the Dancoff formula, collocated at x = 0.5 and 4, where the roots stay real.

### What you should see

For C = 0.298: α = (0.973, 4.325), β = (1.081, −0.081), backgrounds 61 b and 243 b. The second term is small: the lattice is close to one Wigner term with α ≈ 1 − C. In the 5–9.5 eV group U-238 capture is now 12.2 b (Day 5's table at Wigner's σ₀: 15 b).

With the lookup in every group above 0.625 eV, the resonance integral is 22.3 b and **k∞ = 1.3746**, 136 pcm above Day 16. Between 200 and 3 eV the lookup captures 15.48 b against the pointwise 15.40 b: that 0.5 % is all the library costs.

The generalized terms are α = (1.135, 2.439), β = (1.333, −0.333): 15.40 b in the window, k∞ = 1.3758. Move the collocation points to 0.3 and 3, or 1 and 4, and the window gives 15.49 or 15.53 b. What does the generalization buy in a single pin, and where would it earn its keep?
