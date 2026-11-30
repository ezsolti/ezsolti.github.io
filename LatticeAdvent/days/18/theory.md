# Day 18: The cell library

## From four factors to groups

A multigroup calculation tracks the neutron through 38 groups: born with χ, scattered down (and up in the thermal groups), absorbed group by group. The four factors are still there, as ratios of reaction rates, and their product is k∞ exactly. With the 0.625 eV cut they can be compared one to one with a Monte Carlo tally, which Day 24 does.

## The library weight

Above 0.82 MeV the weight is now a Watt spectrum, joined continuously, as in NJOY's standard weight. Without it U-238's fission in the 5–20 MeV groups was averaged with too much weight at their low ends.

## Inelastic scattering

Above U-238's first level (45 keV) a neutron can leave the nucleus excited. Above about 1 MeV the levels form a continuum and Weisskopf's model applies: E\* = aθ², emission spectrum E′e^(−E′/θ) with mean 2θ. A 2 MeV neutron on U-238 comes out at about 0.6 MeV. Lumped with elastic it stayed at 2 MeV, above the fission threshold, and overestimated fast fission by about 660 pcm. ENDF describes the low levels one by one and the continuum by an evaporation spectrum.

## The transport correction

In the P₁ approximation the forward part μ̄Σ\_s acts like no collision at all for the current, and Σ\_tr = Σ\_t − μ̄Σ\_s sets the mean free path for streaming. Subtracting the same amount from the self-scatter keeps every rate balance, which is why the correction drops out of k in an infinite medium.

## Where 2/(3A) holds

At high energy an evaluation stores the angular distribution in the centre of mass, where the physics is simplest; lab moments are kinematics. For a heavy nucleus the bracket in Szatmáry's formula is 1 and the lab sees the CM anisotropy unchanged; for hydrogen it is 0.4. At low energy the proton recoils against a molecule of mass 18 that rotates and vibrates. Bound hydrogen's μ̄ falls from 0.6 at 4 eV to about 0.2 at 0.025 eV and towards 0 at the lowest energies (free hydrogen: 0.28 at 0.025 eV). Oxygen's 0.042 hardly moves.

## Two data sets

Our evaluation was made to teach the processing: it reproduces U-238's low resonances well and U-235 poorly. Running the same functions on ENDF/B-VIII.0 shows what each part costs. Both tracks shield U-235 the same way as U-238, each on its own, leaving out the interference between their resonances: you wrote the shielding once, for U-238, and the k-meter applies it to U-235. Our track shields only above 4 eV, because its tables carry a 1/E weight that is wrong in the thermal range; U-235's resonances at 0.3, 1.1 and 2 eV would shield by less than 1 %. Without Day 13's statistical resonances the gap would be 3400 pcm and p would look right: U-238's missing capture above 200 eV would hide U-235's excess epithermal absorption.
