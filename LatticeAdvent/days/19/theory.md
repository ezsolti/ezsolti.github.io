# Day 19: Collision probabilities

## The integral transport equation

In regions with flat, isotropic sources Q\_i per unit volume, the collision rate in region j is

$$\Sigma_j V_j \phi_j = \sum_i Q_i V_i P_{ij}.$$

P\_ij depends only on geometry and total cross sections, so it is computed once per group; with Q the scattering and fission sources this is a small linear system per group. This collision-probability (CP) method was the workhorse of lattice codes from the 1960s (Carlvik's AE-279 treats exactly our annular cells) until characteristics methods took over in 2D.

## From 3D to chords

In an infinite cylinder a neutron at polar angle θ to the axis travels s/sin θ for a distance s in the plane. Averaging the attenuation over solid angle gives Ki₂ per unit chord; integrating the source along one segment and the collisions along another raises the order twice, hence Ki₃ (Ki₃′ = −Ki₂, Ki₂(0) = 1). For a thin segment the self kernel tends to 0; for a thick one to t − π/4.

## Reciprocity

The pair kernel is symmetric in t\_a and t\_b, hence V\_iΣ\_iP\_ij = V\_jΣ\_jP\_ji. Codes use this to compute half the matrix; the checks use it to catch errors.

## Why the rings matter

With rings, the thermal flux, born in the water, sags in the fuel where U-235 absorbs it, and f falls. In the resonance groups the fuel's flux dips where U-238 absorbs: spatial self-shielding between groups, on top of Day 17's equivalence, which raises p. Three fuel and three water rings converge k∞ to about 10 pcm.

## How good is 1D CP?

Flat sources in a few rings, a transport correction for anisotropic scattering and a white boundary are the method's three assumptions. Day 24 tests each one against a Monte Carlo code run on exactly our group data.
