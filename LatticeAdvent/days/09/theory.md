# Day 9: Wigner–Wilkins

## The problem

Take an infinite medium of hydrogen gas at temperature T, with a 1/v absorber, fed by neutrons that slow down from high energy. Without absorption, the answer is the Maxwellian at T: detailed balance makes it solve (1) (Day 8). With absorption, neutrons are removed before they have fully come into equilibrium with the gas, and the neutrons absorbed at low energy must be fed by a net flow from above. A net flow exists only where the spectrum is tilted away from the Maxwellian (Day 11 makes this precise). The slowest ones go first, so the spectrum is **hardened**.

## Two things called Wigner–Wilkins

The name stands for two different things. The **Wigner–Wilkins kernel** is the free-proton-gas kernel of Day 8: how a neutron scatters off hydrogen atoms in thermal motion. The **Wigner–Wilkins equation** is the trick of today, which turns the balance (1) built from that kernel into differential equations. The kernel is the model; the equation is a way to solve (1) with it, exactly, for A = 1 only.

## Why the integral turns into ODEs

Detailed balance makes the kernel symmetric once the flux is divided by √M. For hydrogen the symmetric kernel is then a product u(y\_<)v(y\_>): a function of the smaller energy times a function of the larger one. That is exactly the shape of the Green's function of a second-order differential operator. Applying that operator to (1) removes the integrals, which is how Wigner and Wilkins did it. Steps 1 and 2 do the same by hand: P and R are the two halves of the product.

This works only for A = 1. For heavier nuclei the kernel is not such a product, and the spectrum needs a numerical solution, for example in groups as on Day 8, or a model such as Day 11's.

## Why we integrate upwards

A second-order equation has two solutions, but (1) has only one. The physical one grows as y at y = 0 and joins the 1/E tail at the top. The other one dies off like e^(−y) when we march upwards: that is the −F in F′. So errors made early are forgotten, and the march is stable. This is what made the method practical in 1944. About 60 mesh points cover 0 to 1 eV, with no matrix, no iteration and almost no memory, and the SOFOCATE-type spectrum codes of the 1950s and 1960s ran on it.

## The textbook form

Textbooks such as Duderstadt and Hamilton (§9-II-A) write the same physics as one second-order equation, the **Wigner–Wilkins equation**. It follows from ours in two steps. First, Step 1 gives R = σφ − erf√y P, with σ = s + γ/√y. Put this into R′ and use P′ = −φ/y:

$$P = \frac{(\sigma\phi)' + \sigma\phi}{(\operatorname{erf}\sqrt y)' + \operatorname{erf}\sqrt y}.$$

Second, differentiate once more and use P′ = −φ/y again. This leaves one second-order equation in φ alone. Duderstadt and Hamilton then change the variables to make it tidy, and our spectrum satisfies their (9-31) to 4 × 10⁻⁶. Many books also call Day 8's free-gas kernel for hydrogen the "Wigner–Wilkins kernel". The kernel is the model; the equation is a way to solve (1) with it, exactly, for A = 1 only.

| ours | Duderstadt & Hamilton | note |
| --- | --- | --- |
| y = E/kT | x² (their x = √y, a speed) |  |
| γ = σ\_a(kT)/σ\_free | Γ = Σ\_a(kT)/Σ\_fr | the same number |
| s(y) = σ\_s/σ\_free | V(E)/v, from (9-24)–(9-25) | the same cross section |
| φ(y) per unit y | φ(E) |  |
| — | ψ = φ/(E M(E))^(1/2) | holds with M ∝ e^(−E/kT), without the √E |
| P(y), R(y): the arrivals | — | their P(x) = e^(−x²) + √π x erf x is another function |

For the numbers, they turn the second-order equation into a first-order but nonlinear (Riccati) equation, (9-33), for a logarithmic derivative J. It starts from a power series at E = 0 and is also stable upwards. Our equations are already first order and linear, so a plain RK4 is enough. One misprint to watch for: in (9-35) the last term of Q(E) must read √(πE/kT)·(Σ\_a + DB²)/Σ\_fr. As printed, with √(π/kT), it is not even dimensionally consistent, and it agrees only at E = kT. D&H also allow absorption that is not 1/v, and leakage DB². Both enter only through Σ\_t, so Step 2 works unchanged for any σ\_a(y), and leakage hardens the spectrum just like absorption.

## Normalisation

The thermal range has no source of its own. The neutrons come in from above, through the tail, so the scale is set by how many come in: q(y\_max) = 1. Nothing leaks, so all of them are absorbed below y\_max, and the tail is close to the yφ = 1 of Day 7.

## Far above kT

Even well above kT, φ lies a little below 1/y. Wigner and Wilkins stress that this comes from the absorption, not from the temperature of the gas: it is the resonance escape of slowing down on hydrogen. The warm gas is felt surprisingly far up too. Wigner's slowing-down law q = EΣ\_tφ for hydrogen at rest is still off by about (1/2 + 1/Σ\_t)·kT/E, roughly 2 % at E = 80 kT (4 eV at 580 K).

## How much hardening

The mean energy grows with γ, which is roughly the absorption per moderating collision. A common shortcut keeps the shape of a Maxwellian, but at a higher neutron temperature, T\_n ≈ T(1 + CΣ\_a(kT)/ξΣ\_s), with C of order 1. Wigner–Wilkins gives the actual shape, including the join to 1/E that a hot Maxwellian misses.

## Why the two routes agree

Both solve the same problem: an infinite medium, free-gas hydrogen, the same slowing-down source. The ODE is exact in energy. The groups assume a shape of the spectrum inside each group, so their agreement tests that shape. With the library weight (Maxwellian below 5kT, 1/E above), the groups match to 1–2 %, except where the physics differs: the U-235 resonances at 0.3 and 1.1 eV. With a Maxwellian in every group, the 1–4 eV groups put their weight at the lower edge (Day 8). Their neutrons look slower than they are, and the thermal range ends up about 25 % too high compared with the 1/E range.

k∞ hardly notices. Absorption in the fuel and in the water both go nearly as 1/v, so their ratio, and with it f, barely depends on the spectrum.

## What is still wrong

Oxygen is left out of the moderator, though it scatters about 20 % as often as hydrogen. The absorber is 1/v, which U-235 is not quite. The hydrogen is free, while in water it is bound (Days 10 and 11). And the real cell is not smeared: the thermal flux dips inside the fuel, where the spectrum is harder than in the water (Days 19–21).
