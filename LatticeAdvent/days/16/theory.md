# Day 16: Dancoff

## Shadows

Dancoff and Ginsburg (1944) asked how much of a rod's surface still sees the moderator when other rods stand around it. Take a point on the surface and the neutrons that arrive there from a flat, isotropic source in the water. Without neighbours all come from the water. With neighbours, directions that point at another rod bring fewer, because along them the water is only as thick as the gap. The relative loss of current is C; for black rods it is also the probability that a neutron leaving the rod reaches another rod before colliding.

## Carlvik's direct method

For a neutron leaving the surface with impact parameter y and in-plane angle a, the line crosses a length t(y, a) of moderator before it meets another rod. With the polar angle folded in as on Day 14,

$$C = \frac{4}{\pi}\,\big\langle \mathrm{Ki}_3\big(\Sigma_m t(y, a)\big)\big\rangle_{y,\ a}$$

(Carlvik, AE-257). `lattice_dancoff` finds for each line the first rod hit among all rods within 25 mean free paths, on 128 × 128 Gauss points, and reproduces Carlvik's tables to about 2 × 10⁻⁴.

## Sauer

Carlvik tabulated Sauer's error: up to 0.025 for very open square lattices, below 0.01 at light-water pitches. Ours is 0.003 low.

## The escape into the lattice

A neutron entering a neighbour has the same chance T of crossing it as any neutron entering a rod with a cosine current. Only the uncollided path counts: a collision in a neighbour is treated like one in the own rod, which is right in an infinite lattice of identical rods. For a black rod P\_FM → (1 − C)/(Σl̄): the effective surface shrinks by 1 − C. For a thin rod P\_FM → 1.

## What is left

Above 200 eV Day 13's tables still see an isolated rod, and below 3 eV the groups are Day 12's; Day 17 puts the whole range on one footing. fη comes out too high because in the real cell the fuel's thermal flux is below the water's, which a smeared cell cannot show.
