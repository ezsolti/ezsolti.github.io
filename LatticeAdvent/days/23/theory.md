# Day 23: Leakage

## Why a critical spectrum

Lattice codes compute assemblies with reflective boundaries, at k∞ far from 1. The core simulator uses their cross sections in a critical core, where fast neutrons leak most and a neutron that leaks while fast never becomes thermal: the critical spectrum is harder. Group constants collapsed with the infinite-medium spectrum use the wrong weights; the fundamental-mode calculation collapses with the spectrum at critical buckling instead. Whether that is worth it is debated (K. Smith, 2017): in a core each assembly's leakage depends on its neighbours, not on its own buckling. But almost every lattice code does it, and its D is the one the core simulator receives.

## P1 and B1

The P1 equations are diffusion theory with a group-to-group D. For a mode e^(iBz) in a homogeneous medium the transport equation can be solved without the cut: with isotropic scattering the exact current–flux relation is P1's with Σ multiplied by α(B/Σ). B1 keeps exact streaming with linearly anisotropic scattering. The difference matters where B/Σ is not small, in the fast groups. For our lattice B1's critical buckling is 3.9 % above P1's (2.9 % with ENDF/B-VIII.0).

## The diffusion coefficient, once more

Each group's current is fed through S₁ by scattering from every other group: hydrogen sends a fast neutron down in energy and forward in direction. Day 21's out-scatter approximation takes the forward part out of the group the neutron leaves; B1 puts it into the group it arrives in. Per group they differ by tens of percent either way. Collapsed to two groups, averaging Σ\_tr or the mean free path moves the critical buckling by a third. The B1 D is the one consistent with the critical spectrum.

## Migration area and core size

In one group k = k∞/(1 + M²B²), so M² = (k∞ − 1)/B²\_c = 52 cm². The two-group L₁² + L₂², 39 cm² from Day 21, is smaller, because at k∞ = 1.4 the product (1 + L₁²B²)(1 + L₂²B²) is not 1 + M²B². A bare cube of side π√3/B\_c = 62 cm of this lattice would be critical. A power reactor is much larger; its excess reactivity is held down by boron and control rods and burnt off over the cycle.
