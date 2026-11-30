# Day 8: Free-gas hydrogen

## Moving targets

At 580 K, kT = 0.05 eV. A neutron near this energy meets targets that are as fast as itself, so it can also **gain** energy in a collision. This is what lets the neutrons come into equilibrium with the water, instead of falling in energy until they are absorbed. If we average the collision of Day 7 over a Maxwellian gas of targets, we get a kernel in closed form. Wigner and Wilkins (1944) did it for hydrogen, and Bell and Glasstone (1970, §7.2) give it for any mass A. Today we only take this kernel and put it into groups. Tomorrow uses the second result of Wigner and Wilkins: for hydrogen, the kernel is simple enough that the whole spectrum follows from a differential equation, with no groups at all. That exact spectrum is the reference against which we test today's group matrices.

## Reading the kernel

Take the hydrogen kernel. It has two parts: the downscattering part (E′ < E) and the upscattering part (E′ > E). Far above kT, erf √y′ is 1 for almost every E′ < E, so the downscattering part is the flat σ\_free/E of Day 7: the nuclei might as well be at rest. The upscattering part is there, but it dies off as e^(−(E′−E)/kT), so it reaches only about kT above E and holds a fraction kT/E of the collisions. Near kT both change. For E′ below a few kT, erf √y′ < 1, so the downscattering part falls under the flat σ\_free/E of Day 7: a neutron rarely loses almost all its energy to an atom that moves itself. And the upscattering part now holds a large share of the collisions. The integral over E′ gives σ\_s(E). A slow neutron is hit at a rate set by the speed of the atoms, not by its own speed. This is why σ\_s rises as 1/v.

## Detailed balance

In equilibrium, as many neutrons go from E to E′ as come back from E′ to E. Every physical kernel obeys this. It is the reason why a medium without absorption ends in a Maxwellian at the temperature of the water.

## The group integral

`group_transfer` works on one set of points that serves as both E and E′. It starts with 16 points per group. That is not enough: the kernel has a kink at E′ = E, and for oxygen it is a peak only about 20 % of E wide. So the points are refined with Day 2's `linearize`, each row σ(E\_i → E′) treated as one reaction, until straight lines follow every row to 1 %. Then it uses the trapezoidal rule in E and E′. Because the same points are used for E and E′, the sums keep the symmetry M(E\_i)σ(E\_i→E\_j) = M(E\_j)σ(E\_j→E\_i). NJOY's THERMR module builds its grid of outgoing energies in the same way.

## Which weight in the groups

With the Maxwellian as weight, group detailed balance holds exactly: M\_g σ\_g→h = M\_h σ\_h→g. That is right deep in the thermal range, and wrong at the top. At 580 K a Maxwellian falls by a factor e^18 across the 2.1–3 eV group, while the real spectrum there is still 1/E. So a library uses its Maxwellian-plus-1/E weight for the thermal matrices too. Group detailed balance then holds only approximately above 5kT, where upscattering hardly matters. With the Maxwellian everywhere, the flux in the 1–4 eV groups comes out about 20 % too low. Day 9 shows this against an exact solution.

With upscattering, the matrix has entries on both sides of the diagonal. So the single sweep of Day 7 is no longer exact: the thermal groups must be iterated.

## Where it is used

Below a thermal cut-off E\* (here 4 eV), the rows of hydrogen and oxygen are replaced by free-gas rows. Above it, the nuclei at rest of Day 7 are good enough. Uranium moves too, but with A ≈ 236 its kernel is so narrow that it hardly changes the spectrum. It matters for Doppler broadening (Day 3).

## What is still wrong

Hydrogen in water is bound in a molecule that rotates and vibrates. Below about 0.1 eV, a neutron cannot excite the vibrations (0.2 and 0.48 eV), so it sees the proton as part of a heavy molecule. The free gas therefore slows neutrons down too well at low energy. Days 10 and 11 add the binding.
