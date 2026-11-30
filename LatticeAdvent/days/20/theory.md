# Day 20: Closing the cell

## Why white

A square cell with reflecting faces is exact for an infinite lattice: whatever leaves through a face, the neighbour returns mirrored. The Wigner–Seitz cylinder has no faces to mirror, and a specular reflection on a circle would send neutrons along chords that keep missing the fuel. The white boundary forgets the direction and returns neutrons isotropically and uniformly. For a tight lattice this is closer to the truth, and it costs one vector per group.

## Reciprocity at the surface

For an isotropic inward flux through a convex surface, first collision in i and escape from i are linked as for two volumes:

$$\frac{S}{4}\,P_{s,i} = V_i\,\Sigma_i\,P_{i,\text{esc}}.$$

S/4 is the inward current of a unit isotropic flux. The white boundary therefore needs only Day 19's P\_ij and P\_i,esc.

## Inner and outer iterations

Lattice codes split the eigenvalue problem: inner iterations converge the scattering source for a given fission source, outer iterations update the fission source and k. With 228 unknowns we solve the inner problem exactly; a 2D code with 10⁵ regions uses Gauss–Seidel sweeps over the groups (Day 22). The outer iteration is the power method, with error falling as (k₂/k₁)ⁿ. In one cell the second mode tilts the fission source between inner and outer fuel rings, and the water rethermalises it away at once: dominance ratio about 2 × 10⁻³. A core is large compared with a migration length, its dominance ratio is 0.99 or more, and acceleration (Chebyshev, CMFD) becomes essential.

## What the iteration conserves

With a white boundary nothing leaks: every neutron born is absorbed in the cell, so k = production/absorption. That is also why Day 21's four factors multiply to k exactly.
