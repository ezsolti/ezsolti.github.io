# Day 17: Stamm'ler equivalence

## From a rod to a table

A table is made once, for one nuclide in a homogeneous mixture with background σ₀. A real rod is fed through its surface by the moderator. Equivalence theory asks for the homogeneous mixtures whose flux has the rod's shape. With rational terms the answer is exact, so the equivalence is exactly as good as the rational approximation of P: Carlvik's 3.4 %, or 0.6 % in the captures between 200 and 3 eV.

## The Dancoff correction keeps it rational

P\_FM is rational whenever P is. The discriminant of the denominator, C² + 34C + 1, is positive, so for 0 ≤ C < 1 both terms are homogeneous mixtures with positive backgrounds. As C → 1 one root goes to 0 with β → 1, the other to 6 with β → 0: the rod sees only rods and its escape term vanishes. For one Wigner term the same algebra gives α = 1 − C.

## Why the table needs the IR flux

The group flux per unit lethargy of a homogeneous IR mixture is exact if the group values are weighted with that same IR flux (integrate the IR balance over the group). A table made with NR and looked up with IR would mix two models, so `ir_table` and `equivalence` share λ.

## Stamm'ler and its generalization

WIMS-CRNL and CASMO used Stamm'ler's form (Hébert and Marleau, 1990). Its weak spot is where the coefficients come from: Carlvik's form and Dancoff's formula assume a regular lattice of identical cylinders with a flat moderator flux. In a CANDU cluster, a BWR assembly with a water channel or a PWR assembly with guide tubes, neither holds. Hébert and Marleau fitted the coefficients to collision probabilities of the real 2D or 3D geometry (DRAGON's SHI: module), and also carried the complex roots that the fit can produce. In our pin both two-term forms miss the exact escape by 1–3 %; collocation only moves the error around.

## Where the method stands

Every group of U-238 is now shielded with the rod's two backgrounds and its neighbours' shadow. What is left is the cell: fuel and water are still one mixture, which Days 18–20 undo.
