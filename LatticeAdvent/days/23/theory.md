# Day 23: Leakage

## Motivation using a critical spectrum

Lattice codes compute assemblies with reflective boundaries, at a k∞ far from 1. The core simulator uses their cross sections in a critical core. There, fast neutrons leak most, and a neutron that leaks while it is fast never becomes thermal: the critical spectrum is harder. In our lattice at the critical buckling, 28 % of the neutrons leak, and 69 % of those leak above 0.1 MeV. The thermal flux per fission neutron falls to 70 % of the infinite lattice's, and the fast flux only to 79 %. Group constants collapsed with the infinite-medium spectrum use the wrong weights. The fundamental-mode calculation collapses with the spectrum at the critical buckling instead.

Whether that is worth it is debated (K. Smith, 2017): in a core, each assembly's leakage depends on its neighbours, not on its own buckling. Most lattice codes therefore let the user choose whether the spectrum is corrected with P1, with B1, or not at all. Whichever is chosen, the D that the lattice code computes is the one that the core simulator receives.

## P1 and B1

The P1 equations are diffusion theory with a group-to-group D. For a mode e^(iBz) in a homogeneous medium, the transport equation can be solved without cutting the expansion in angle. With isotropic scattering, the exact relation between current and flux is P1's, with Σ multiplied by α(B/Σ). B1 keeps the exact streaming with linearly anisotropic scattering. The difference matters where B/Σ is not small, in the fast groups. For our lattice, B1's critical buckling is 3.9 % above P1's 7.43 × 10⁻³ cm⁻² (2.9 % with ENDF/B-VIII.0, whose B1 critical buckling is 6.95 × 10⁻³ cm⁻²).

## The diffusion coefficient

Through S₁, scattering from the other groups adds to each group's current: a fast neutron scattered by hydrogen loses energy and keeps moving mostly forward. Day 18's transport correction (the out-scatter approximation) takes the forward part out of the group that the neutron leaves. B1 puts it into the group where it arrives. Per group, the two differ by tens of percent either way. Collapsed to two groups, the choice matters: averaging Σ\_tr (Day 21's D) gives a two-group critical buckling of 10.3 × 10⁻³ cm⁻², and averaging the mean free path 1/(3Σ\_tr) gives 7.3 × 10⁻³ cm⁻². The B1 D is the one consistent with the critical spectrum.

## Migration area and core size

In one group, k = k∞/(1 + M²B²). M² is the migration area, one sixth of the mean square distance from the birth of a neutron to its absorption. With k = 1 at B²\_c, M² = (k∞ − 1)/B²\_c = 52 cm², so a neutron travels about √(6M²) ≈ 18 cm. The smallest critical bare core of this lattice, a cube with a side of π√3/B\_c = 62 cm, is only a few such distances across, so many of the neutrons leak out of it. A power reactor core is several metres across, so it loses only about 960 pcm. It is built that large because it must stay critical for one to two years while the fuel burns; at the start of the cycle, boron and control rods hold down the excess reactivity.
