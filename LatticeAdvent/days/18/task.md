Until yesterday every improvement went into a four-factor formula. A lattice code works differently: it describes each region of the cell by a set of group data, a **library**, and then solves the neutron balance with it. Today we build that library for the fuel and the water, fix inelastic scattering, prepare the transport correction the next days need, and compute the first multigroup k∞ of the cell, still smeared.

From today there are **two data sets**. Our own evaluation stays the main line. Next to it, `micro_endf()` holds the same quantities from ENDF/B-VIII.0 (a SHEM-281 library made with FRENDY, shielded with exactly the method of Days 12–17, collapsed to our 38 groups). The k-meter runs your functions on both: the difference between them is the price of our data.

### Step 1: Inelastic scattering

So far an inelastic collision with U-238 was treated like an elastic one, which takes at most 1.7 % of the energy. In reality it excites the nucleus. Weisskopf's evaporation model treats the excited nucleus as a hot drop that boils off the neutron:

$$\theta = \sqrt{E/a},\quad a = \frac{A}{10}\ \text{MeV}^{-1},\qquad f(E') = \frac{E'}{\theta^2}\,e^{-E'/\theta},\quad 0 \le E' \le E.$$

Its cumulative distribution is 1 − (1 + x)e^(−x), x = E′/θ; divide by its value at x = E/θ so the neutron lands below E. Write `evaporation_matrix(energy, sigma_in, weight, bounds, A)`, the weight-averaged matrix

$$M_{gh} = \frac{\int_g \sigma_\text{in}(E)\,F_h(E)\,w(E)\,dE}{\int_g w(E)\,dE},$$

with F\_h(E) the share of the spectrum in group h. For U-238 at 3 MeV θ ≈ 0.35 MeV: most neutrons land below the fission threshold.

### Step 2: The mean cosine, beyond 2/(3A)

The transport correction needs the lab mean scattering cosine μ̄. The textbook 2/(3A) assumes a target at rest scattering isotropically in the centre of mass. That holds in the slowing-down range and fails at both ends.

**Fast neutrons.** Above about 100 keV heavy nuclei scatter forward in the centre of mass; `nuc["mu_cm"]` tabulates μ̄\_c. For a linear CM distribution the lab average is exact (Szatmáry, eq. 42.14):

$$\bar\mu = \frac{2}{3A} + \bar\mu_c\left(1 - \frac{3}{5A^2}\right).$$

Write `mean_cosine(A, mu_c)` for arrays of μ̄\_c.

**Thermal neutrons.** Below a few eV the proton is bound in water. Day 10's scattering law knows the angle, since α fixes it for given E and E′, μ = (E + E′ − AkTα)/(2√(EE′)). That gives the first Legendre moment σ₁(E→E′), which `law_kernel` returns as `kernel.p1`. In groups μ̄\_g = Σ\_hσ₁(g→h)/Σ\_hσ₀(g→h). Write `thermal_mean_cosine(kernel, kernel_p1, bounds, weight)` with `group_transfer(kernel, bounds, weight, also=kernel_p1)`. Oxygen keeps 2/(3A).

### Step 3: The library of a region

The micro data per nuclide are `capture`, `fission`, `nu_fission`, `scatter` (a g→h matrix, elastic plus inelastic, bound hydrogen in the thermal groups) and `mu`. Write `region_library(N, micro)`:

$$\Sigma_{a,g} = \sum_m N_m(\sigma_{c} + \sigma_{f})_{m,g},\quad \nu\Sigma_{f,g} = \sum_m N_m\,\nu\sigma_{f,m,g},\quad \Sigma_{s}(g\to h) = \sum_m N_m\,\sigma_{s,m}(g\to h),$$

$$\Sigma_{t,g} = \Sigma_{a,g} + \sum_h \Sigma_s(g\to h),\qquad \Delta_{\text{tr},g} = \sum_m N_m\,\bar\mu_{m,g}\,\sigma_{s,m,g}.$$

### Step 4: The transport correction

The next days treat scattering as isotropic. A neutron scattered forward has, for getting from fuel to water, barely scattered. The transport correction removes that forward part from the total and from the self-scatter alike, so absorption and removal stay the same:

$$\Sigma_{\text{tr},g} = \Sigma_{t,g} - \Delta_{\text{tr},g},\qquad \Sigma_s(g\to g) \to \Sigma_s(g\to g) - \Delta_{\text{tr},g}.$$

Write `transport_corrected(lib)`.

### Step 5: The infinite-medium k

Smear the regions by area and solve the group balance for one fission neutron, (diag Σ\_t − Sᵀ)φ = χ:

$$\Sigma_{t,g}\,\phi_g = \sum_h \Sigma_s(h\to g)\,\phi_h + \chi_g,\qquad k_\infty = \sum_g \nu\Sigma_{f,g}\,\phi_g.$$

Write `k_homogeneous(regions, volumes, chi)`, returning `(k, phi)`.

### What you should see

With inelastic lumped with elastic, k∞ would be 1.4109; with your evaporation **k∞ = 1.3978**, 1209 pcm above Day 17's four factors. The factors now come from reaction rates with the 0.625 eV cut: ε 1.276, p 0.625, f 0.948, η 1.850.

On ENDF/B-VIII.0 the same method gives **1.3579**. Our data are 2105 pcm above that: η 1.4 % high, ε 2.7 % high, p 1.7 % low, mostly from U-235's 11 hand-typed resonances. f is high with both data sets: that is the smeared cell. Your mean cosines do not change today's k at all. Why not, and when will they?
