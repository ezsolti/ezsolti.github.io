# Day 17: Stamm'ler equivalence

## From a rod to a table

A table is made once, for one nuclide in a homogeneous mixture with background σ₀. A rod receives its neutrons through its surface, from the moderator. Equivalence theory looks for homogeneous mixtures whose flux has the same shape as the flux in the rod. With rational terms this is exact (Day 15). So the method is as accurate as the rational approximation of the escape probability: Carlvik's two terms are within 3.4 % of the exact escape probability, and within 0.6 % in the captures between 200 and 3 eV.

## The Dancoff correction keeps the escape rational

The quadratic of Step 1 has the discriminant (5 + C)² − 24(1 − C) = C² + 34C + 1. It is positive, so for 0 ≤ C < 1 both α\_n are real and positive, and both terms are homogeneous mixtures with positive backgrounds. As C → 1, one root goes to 0 with β → 1, and the other goes to 6 with β → 0. Then every neutron that leaves the rod enters another rod, and the rod's escape term disappears. With one Wigner term instead of Carlvik's two, the same algebra gives α = 1 − C, which is Day 16's result.

## Why the table needs the IR flux

Integrate the IR balance of a homogeneous mixture over one group. If the group cross sections are averages weighted with the same IR flux, this gives the group flux φ\_n of Step 3 exactly. A table made with the NR flux and read with the IR flux would mix two models. This is why `ir_table` and `equivalence` use the same λ.

## The numbers of our rod

For C = 0.298, Step 1 gives α = (0.973, 4.325) and β = (1.081, −0.081). The second term has a small weight, so the rod in its lattice is close to one rational term with α ≈ 0.97. One plain Wigner term with the Dancoff correction would have α = 1 − C = 0.702 (Day 16). The first α is larger because Carlvik's terms also correct the shape of Wigner's P, which is what a Bell factor does for one term (Day 15). In the 5–9.5 eV group, U-238 capture is now 12.2 b. Day 5's table at Wigner's σ₀ for an isolated rod gave 15 b. Between 200 and 3 eV, the lookup gives 15.48 b and Day 16's pointwise flux 15.40 b, a difference of 0.5 %.

## Other geometries

Carlvik's two terms and the Dancoff formula assume a regular lattice of identical cylinders. Hébert and Marleau (1991) generalized Stamm'ler's method to other geometries, such as clusters of rods or assemblies with water holes. They kept the two-term form and fitted its coefficients to collision probabilities computed in the real geometry. We do not need this for one rod in a square lattice.

## Where the method stands

Every group of U-238 is now shielded with the two backgrounds of the rod in its lattice. What is left is the cell itself: fuel and water are still one mixture for the thermal flux, and Days 18–20 separate them.
