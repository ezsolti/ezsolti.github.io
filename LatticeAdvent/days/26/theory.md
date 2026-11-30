# Bonus: Moment tables (Ribon)

## Two ways to make a table

A binned table keeps M₀, the average total and the average capture exactly, so it is right at infinite dilution; everything else depends on how fine the bins are. Ribon and Maillard (CEA-N-2485, 1986) asked what a table should keep. Since the shielded cross section expands in positive powers of σ\_t for large σ₀ and in negative ones for small σ₀, a table that keeps the moments from 1 − N to N is exact in both limits to that order, and a rational function of σ₀ in between whose error falls quickly with N.

## Gauss quadrature and Padé

The table is the Padé approximant \[N−1/N\] of the moment series F(z) = ⟨σ^I/(1 − zσ)⟩, with poles at z = 1/σ\_b. The same numbers are the nodes and weights of the Gauss quadrature, from which three properties follow: the nodes are real and inside the range of the data; the weights are positive whenever p(σ) is; and N nodes integrate polynomials of degree 2N − 1 exactly. 1/(σ\_t + σ₀) is not a polynomial, so the error falls geometrically with N, slowest where the pole at −σ₀ is close to the data (around 100 b in the 200–450 eV group).

## Conditioning

The Hankel matrix of moments spanning a factor 300 in σ\_t is close to singular, and its condition number grows by orders of magnitude per band. In double precision with the scaling of Step 2, eight bands keep their moments to 10⁻⁴; from ten bands on the tables go wrong in some groups.

## Where it is used

CALENDF makes the probability tables of the CEA's codes: in the unresolved range for Monte Carlo, and over the whole resonance range for the subgroup method of deterministic codes. There the table replaces the equivalence of Days 14–17: the transport equation is solved once per band in the real geometry. Accuracy per band counts where every band costs a transport solve.
