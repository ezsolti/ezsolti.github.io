# Day 6: Fission source

## Born fast

A nucleus that fissions splits into two hot fragments, and these evaporate neutrons. In the frame of each fragment, the spectrum is roughly a Maxwellian with temperature a. The fragments fly apart, so in the laboratory the spectrum is shifted and spread out. Watt (1952) wrote this as the formula of Step 1. For thermal fission of U-235, a ≈ 0.988 MeV and b ≈ 2.249 MeV⁻¹. The peak is near 0.7 MeV and the mean near 2 MeV. ENDF stores such spectra as parameters (Watt, Madland–Nix) or as tables, and they change a little with the energy of the incident neutron. Watt fits one fragment temperature to the measured spectrum, while Madland and Nix (1982) start from the physics: they treat the light and the heavy fragment separately and let the fragment temperature vary from zero to a maximum.

## In groups

χ\_g is the probability that a fission neutron is born in group g, and Σ\_g χ\_g = 1. In a multigroup calculation, the fission source in group g is

$$S_g = \frac{\chi_g}{k}\sum_{g'}\nu\Sigma_{f,g'}\,\phi_{g'}.$$

## Neutrons per fission, ν

For U-235, ν grows by about 0.11 per MeV of incident energy. Group constants store the product νσ\_f, averaged like any reaction rate. Where a code needs ν in a group, it takes the ratio νσ\_f,g/σ\_f,g.

## Fast fission, again

U-238 fissions only above about 1 MeV, where 70 % of the fission neutrons are born. Day 1 took this fraction from the data; today you calculated it.
