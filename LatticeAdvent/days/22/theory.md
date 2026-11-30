# Day 22: A real lattice

## Interface currents

CP over a whole assembly would need P\_ij between every pair of regions, from chords that cross many cells. Interface-current methods cut the problem at the cell boundaries: CP inside each cell, and between cells only the face currents, described by a few angular moments. Cell responses are computed once per group and cell type, and the assembly becomes a sparse system in the currents. That is the idea behind APOLLO2's multicell approximation and CASMO-3's transmission probabilities.

## What DP0 assumes

DP0 keeps one number per face and assumes it enters the neighbour isotropically and uniformly. Direction is lost: a neutron heading for a corner enters the face neighbour, not the diagonal cell. Position is lost: the square face is not our cylinder's circle. Corner cells learn about the hole only through their face neighbours. DP1 restores part of the anisotropy; methods of characteristics drop cell boundaries altogether.

## Why the water helps

Our cell has a water-to-fuel ratio of 2.0, typical of a PWR, and is undermoderated: more water raises p (neutrons slow down past the resonances faster) more than it lowers f. Replacing one pin in nine by water gains about 1400 pcm. In a real core the guide tubes hold water, and inserting a control rod into them turns that gain into a large negative worth.

## What is still missing

The pins next to the hole use the cross sections of the infinite lattice. A pin next to water is less shadowed, shields less and captures more in U-238's resonances. A production code re-shields each pin with its own Dancoff factor before solving.
