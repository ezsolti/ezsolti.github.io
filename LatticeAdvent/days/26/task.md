A bonus day, outside the calendar's k. On Day 13 we made probability tables of U-238 by binning: twenty bands evenly spaced in ln σ\_t. Today we make a table from the same ladders the other way round: we fix what the table must reproduce, a set of **moments** of the cross sections, and let the bands follow. This is the method of Ribon and Maillard (CEA, 1986) behind the code CALENDF.

`group_points(vars(day13), e1, e2)` gives the total and capture cross sections at every sampled point of a group and their lethargy weights w\_i = 1/E\_i.

### Step 1: Moments

The shielded capture of a group with the NR flux of one background term is a ratio of averages over the points:

$$\sigma_{c,\text{eff}}(\sigma_0) = \frac{\left\langle \sigma_c/(\sigma_t + \sigma_0)\right\rangle}{\left\langle 1/(\sigma_t + \sigma_0)\right\rangle}.$$

For a large background, 1/(σ\_t + σ₀) expands in powers of σ\_t/σ₀ and needs the positive moments ⟨σ\_tⁿ⟩; for a small one, in powers of σ₀/σ\_t, and needs the negative moments. Write `moments(sigma_t, weight, orders, sigma_x=None)`, returning for every n in `orders`

$$M_n = \frac{\sum_i w_i\,\sigma_{x,i}\,\sigma_{t,i}^n}{\sum_i w_i},$$

with σ\_x = 1 when not given, so M₀ = 1.

### Step 2: A table from 2N moments

A table of N bands has 2N numbers, p\_b and σ\_b. Ribon makes it keep 2N moments, from I = 1 − N up to N:

$$\sum_{b=1}^{N} p_b\,\sigma_b^{\,n} = M_n,\qquad n = I, \dots, I + 2N - 1.$$

With c\_k = M\_(I+k) and w\_b = p\_bσ\_b^I this says Σ\_b w\_bσ\_b^k = c\_k for k = 0 … 2N−1: the bands are the nodes and weights of an N-point Gauss quadrature for the weight σ^I p(σ). The nodes are the roots of x^N + a\_(N−1)x^(N−1) + … + a₀, whose coefficients solve the Hankel system

$$\sum_{j=0}^{N-1} a_j\,c_{k+j} = -c_{k+N},\qquad k = 0 \dots N-1.$$

The first N equations then give the weights, and p\_b = w\_bσ\_b^(−I). The moments span many decades (M₈/M₋₇ ≈ 3 × 10³¹ in the 200–450 eV group), so work in x = σ/s with s = (c\_(2N−1)/c₀)^(1/(2N−1)). Write `moment_table(m, n_bands, first)`, returning `(p, sigma)` ascending, with `np.linalg.solve` and `np.roots` (highest power first).

### Step 3: Partial cross sections

The band captures come from N mixed moments, again centred on m = 0. This is a Vandermonde system for p\_bσ\_c,b, scaled with s = √(σ\_minσ\_max):

$$\sum_{b} p_b\,\sigma_{c,b}\,\sigma_b^{\,m} = \left\langle\sigma_c\,\sigma_t^{\,m}\right\rangle,\qquad m = -\lfloor N/2\rfloor, \dots, N - 1 - \lfloor N/2\rfloor.$$

Write `partial_table(p, sigma, mx, first=None)`.

### Step 4: Compare

Day 13's `table_shielding` takes your table as it is. The checks build tables of 1 to 8 bands in the 200–450 eV group: every table must keep its moments, have positive probabilities and band captures, and lie inside the data. A 4-band table must be exact at σ₀ → 0 and σ₀ → ∞; an 8-band table within 0.1 % in between.

### What you should see

Three bands find three cross section values again from their six moments. In the 200–450 eV group Day 13's twenty bins are 2.4 % off at σ₀ = 0.1 b and 0.23 % at the rod's 61 b; eight moment bands stay below 0.11 % everywhere. Two bands miss the rod's capture by up to 39 %. Over the six statistical groups the points give 5.623 b of resonance integral, Day 13's bins 5.633 b, and 4, 6 and 8 moment bands 5.531, 5.615 and 5.623 b. Swapping would move k∞ by under 10 pcm, less than the ladders' own sampling noise, so the calendar keeps Day 13's tables. Where would the moment tables pay off?
