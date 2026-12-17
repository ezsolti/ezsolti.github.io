# Day 18: Group data for each region

## From four factors to groups

A multigroup calculation follows the neutron through 38 groups. The neutron is born with the spectrum χ, scatters down in energy (and also up, in the thermal groups), and is absorbed group by group. The four factors are still there, as ratios of reaction rates, and their product is exactly k∞. With the thermal cut at 0.625 eV, each factor can be compared with a Monte Carlo tally, which Day 24 does. Today they are ε = 1.276, p = 0.625, f = 0.948 and η = 1.850.

## The library weight

The weight function w(E) averages the cross sections within each group. Above 0.82 MeV, the weight is now a fission (Watt) spectrum, joined continuously to the weight below, as in NJOY's standard weight. Before, U-238's fission in the 5–20 MeV groups was averaged with too much weight at the low end of each group.

## Inelastic scattering

Above U-238's first excited level at 45 keV, a neutron can leave the nucleus in an excited state. Above about 1 MeV, the levels are so close together that they form a continuum, and Weisskopf's model applies. The excitation energy is E\* = aθ², the emission spectrum is E′e^(−E′/θ), and its mean energy is 2θ. A neutron of 2 MeV comes out of U-238 at about 0.6 MeV. When inelastic scattering was treated as elastic, this neutron stayed at about 2 MeV, above the fission threshold, and fast fission was overestimated by about 660 pcm. ENDF describes the low levels one by one, and the continuum by an evaporation spectrum.

## The transport correction

Let Σ\_s(μ) be the scattering cross section per unit cosine μ of the scattering angle in the lab, so that its integral over μ from −1 to 1 is Σ\_s. In the P₁ approximation, Σ\_s(μ) enters only through two numbers: its integral Σ\_s, and its first moment, the integral of μΣ\_s(μ), which is μ̄Σ\_s. So we may replace Σ\_s(μ) by any other distribution with the same two numbers. A simple choice is

$$\Sigma_s(\mu) \;\to\; \bar\mu\,\Sigma_s\,\delta(\mu - 1) + (1 - \bar\mu)\,\frac{\Sigma_s}{2},\qquad -1 \le \mu \le 1.$$

The first term, with the Dirac delta function δ(μ − 1), scatters a fraction μ̄ of the neutrons exactly forward (μ = 1). The second scatters the rest isotropically, with the same density 1/2 for every μ. Integrating both terms gives back Σ\_s and μ̄Σ\_s, since the isotropic term has no first moment. An exactly forward collision changes neither the direction nor the group of the neutron, so it can be left out. What remains is isotropic scattering, (1 − μ̄)Σ\_s, with the total cross section Σ\_tr = Σ\_t − μ̄Σ\_s, which sets the mean free path for streaming. Every reaction rate balance stays the same, so the correction drops out of k∞ in an infinite medium, where there is no streaming.

## Where 2/(3A) holds

At high energy, an evaluation stores the angular distribution in the centre-of-mass frame, where the physics is simplest. The mean cosine in the lab then follows from the kinematics alone. For a heavy nucleus, the factor 1 − 3/(5A²) in Step 2's formula is almost 1, and 2/(3A) is small, so the mean cosine in the lab is almost the same as in the centre-of-mass frame. For hydrogen (A = 1), the factor is 0.4. At low energy, the proton recoils against a whole water molecule of mass 18, which can rotate and vibrate. The μ̄ of bound hydrogen falls from 0.6 at 4 eV to about 0.2 at 0.025 eV, and towards 0 at the lowest energies. For free hydrogen it would be 0.28 at 0.025 eV. Oxygen's value, 2/(3A) = 0.042, changes little.

## Two data sets

Our evaluation was made to teach the processing. It reproduces U-238's low resonances well, and U-235 poorly. Running the same functions on ENDF/B-VIII.0 shows the effect of each part of the data. Compared with ENDF/B-VIII.0, our η is 1.4 % high, ε 2.7 % high and p 1.7 % low. f is too high with both data sets, because the cell is still smeared.

Both data sets shield U-235 in the same way as U-238, each nuclide on its own. They leave out the interference between the resonances of U-235 and U-238. You wrote the shielding once, for U-238, and the k-meter applies it to U-235 as well. With our data, U-235 is shielded only above 4 eV, because our tables use a 1/E weight, which is wrong in the thermal range. U-235's resonances at 0.3, 1.1 and 2 eV would be shielded by less than 1 %, so this costs little. Without Day 13's statistical resonances, the gap between the two data sets would be 3400 pcm, and p would look right by chance: the capture of U-238 that is missing above 200 eV would compensate the excess epithermal absorption of U-235.
