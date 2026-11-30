# Day 21: What the cell says

## Factors as rates

The four-factor formula was invented to estimate k before computers, each factor a model. A transport solution turns them into bookkeeping. The definitions are a convention: where the thermal cut sits, and whether fast fission counts in ε. Day 1's ε and p were the textbook split (fast fission of U-238, resonance escape), so only their product compares with today's.

## The disadvantage factor

The flux depression in the fuel was one of the first heterogeneity effects computed: diffusion theory in the Wigner–Seitz cell, then Amouyal, Benoist and Horowitz (1957) with transport corrections in the fuel. CP gives it directly. Ours says the fuel sees 11 % fewer thermal neutrons than the water; a smeared cell sets ζ = 1 and overestimates f.

## Flux-volume weighting

Homogenisation keeps every reaction rate of the cell in every group. It does not keep leakage, because a smeared cell has no inside to leak through. In an infinite lattice that costs nothing. In a core the remaining error is corrected by discontinuity factors (Smith's equivalence theory), one per face and group, which a 2D lattice code computes alongside.

## The diffusion coefficient

D is not a cross section. Fick's law J = −D∇φ holds where the angular flux is nearly isotropic, and the P₁ equations give D = 1/(3Σ\_tr). Which Σ\_tr, and whether to average Σ\_tr or 1/Σ\_tr over groups, is a choice, most of all for hydrogen. Bound hydrogen scatters almost isotropically in the lab at thermal energies; with μ̄ = 2/3 water would look too transparent to thermal currents. In an infinite lattice there are no net currents, so k∞ does not feel it. Day 23 computes D from the current itself.
