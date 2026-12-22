In twenty-three days we built a lattice calculation from a small set of hand-typed numbers. Today we take a moment to relax: no new physics, and no code to write. We simply compare the result with OpenMC, a continuous-energy Monte Carlo code, and ask which approximation costs how much. Until today the k-meter showed only our own numbers, on purpose. Looking at a reference too early can mislead, because a k close to the answer can hide wrong physics. k∞ and k\_eff are integral parameters. In the best of worlds we would compute them to within a few pcm. In practice, in the verification and validation (V&V) of a reactor physics code, we care more about how stable the error is over the depletion, and over the operating conditions, such as the fuel and moderator temperatures, the void fraction, or the boron concentration in the coolant. A single pin cell at a single set of conditions therefore cannot tell us much. It can still give us a feeling for the size of each approximation.

### Three kinds of reference

A Monte Carlo code follows neutrons one by one, through pointwise cross sections and the real geometry. It makes almost no approximation in energy, angle or space. However, its accuracy still depends on the nuclear data used by the code. So we ran our cell (pitch 1.26 cm, fuel radius 0.4096 cm, fuel at 900 K, water at 580 K) with OpenMC in four ways:

- **Continuous energy on ENDF/B-VIII.0.** The real evaluation, with hydrogen bound in water, in a square cell with reflective sides. 25 million histories give k∞ = 1.36161 ± 0.00019. This is the reference for the whole calendar.
- **Continuous energy on our own evaluation.** A continuous library with the data from Days 2–13 and 18: our limited number of resonances, smooth tables, U-238's probability tables and Nelkin's water scattering kernel. Compared with the first run, this isolates the impact of our data.
- **Multigroup on our 38-group ENDF/B-VIII.0 library.** OpenMC in multigroup mode, on the 38-group library that our processing made from ENDF/B-VIII.0. This is the library that our k-meter used for the ENDF calculation. Compared with our own k on the same library, this isolates our transport method. Compared with the continuous-energy run on ENDF/B-VIII.0, it isolates our processing.
- **Multigroup on our 38-group library of our own evaluation.** OpenMC in multigroup mode, on the 38-group library that our processing made from our own evaluation. Here the two comparisons are with our own k on this library, and with the continuous-energy run on our own evaluation.

Every case ran both on the square cell and on the Wigner–Seitz cylinder with a white boundary, so that the geometry effect can be separated too. How the libraries were made for OpenMC is in Theory.

### k∞ along the calendar

| Days | k∞ | against the reference (OpenMC, continuous energy, ENDF/B-VIII.0) |
| --- | --- | --- |
| 1 | 1.3699 | +444 pcm |
| 2–5 | 1.3758 | +757 pcm |
| 6–11 | 1.3752 | +726 pcm |
| 12 | 1.3679 | +338 pcm |
| 13 | 1.3410 | −1129 pcm |
| 14 | 1.3239 | −2092 pcm |
| 15 | 1.3227 | −2160 pcm |
| 16 | 1.3720 | +556 pcm |
| 17 | 1.3746 | +694 pcm |
| 18 | 1.3978 (ENDF 1.3579) | +1901 pcm (ENDF −201 pcm) |
| 19–20 | 1.4041 (ENDF 1.3642) | +2222 pcm (ENDF +139 pcm) |

With the real data, the column converges: from Day 18 on, the ENDF/B-VIII.0 values in brackets end 139 pcm above the reference. With our own data, k stays about 2.2 % high to the end. That gap comes from our evaluation, not from the method. Day 1 is within 450 pcm with a one-group formula, but the factors one by one show that this is rather a coincidence. Only the products εp and fη compare with today's factors, because Day 1 drew the line between ε and p at other energies (see "The four factors at the end"). εp is 2.2 % below the reference (0.780 against 0.798), and fη is 3.0 % above it (1.755 against 1.703). Two errors of about the same size cancel. fη is high because in a smeared cell the thermal flux is not lower in the fuel than in the water. That error stays until Day 19 separates fuel and water.

Each later day removes one error, and k moves away whenever the error it removes was cancelling another one. Day 13 adds U-238's capture above 200 eV, and k falls 1129 pcm below the reference. Days 14–15 put the rod alone in water. An isolated rod shields its resonances too little, so the capture is too high and k too low. Day 16 adds the neighbouring rods, and εp comes back to 2.0 % low. Day 17's lookup costs only 0.5 % in capture. From Day 18 on, the ENDF calculation shows what the method does on good data: 139 pcm above the reference at the end. Our own data stay about 2.2 % high.

So judge a day by its reaction rates, not by k. A k∞ within 450 pcm with fη 3 % off would give wrong pin powers, a wrong thermal flux and a wrong burn-up of U-235, and this is what we said at the beginning: matching one result for fresh fuel is not enough, because the accuracy must also stay consistent over depletion.

### Where the error comes from

At the end of the chain, each run takes one approximation away from the next. The OpenMC runs typically have a statistical uncertainty of about 15 pcm, which is written out only in the first row.

| Step | ENDF/B-VIII.0 | our evaluation | what it isolates |
| --- | --- | --- | --- |
| our k against OpenMC multigroup, same data, same cylinder | +2 ± 15 pcm | +4 ± 15 pcm | the transport method |
| multigroup, cylinder against square cell | −32 pcm | −38 pcm | the cell shape |
| continuous energy, cylinder against square cell | −152 pcm | −187 pcm | the cell shape, with its effect on the shielding |
| multigroup against continuous energy, square cell, same evaluation | +168 pcm | +160 pcm | the processing |
| our evaluation against ENDF/B-VIII.0, continuous energy, square cell |  | +2094 pcm | the data |
| **our k against the reference** | **+139 pcm** | **+2222 pcm** | everything |

**The transport method costs nothing measurable.** With flat sources in 3 + 3 rings and the transport correction, our k agrees with OpenMC's k on the same group data, within OpenMC's statistical uncertainty of about 15 pcm.

**The Wigner–Seitz geometry costs little only in multigroup.** With fixed group data, the square cell and the cylinder differ by 30–40 pcm. In continuous energy they differ by 152 pcm with ENDF/B-VIII.0 and 187 pcm with our evaluation, and p is 0.4 % lower in the cylinder. The white boundary changes how much the neighbouring rods shield the rod's resonances, that is, its Dancoff factor. Group data that were shielded once, with the square lattice's Dancoff factor, do not include that change. This is why we compare with the square cell.

**The processing costs about 160 pcm.** This covers the equivalence self-shielding, the fixed library weight and the 38 groups. On ENDF/B-VIII.0 it is almost all in ε (+0.33 %, while p, f and η agree to 0.03 %): the fast and epithermal fission production of the group data is slightly high, and the resonance absorption is right. On our evaluation, it is ε −0.2 % and p +0.4 %.

**The data cost 2.1 %.** In continuous energy, our evaluation is 2094 pcm above ENDF/B-VIII.0. Through our processing the gap is 2086 pcm. The processing treats both evaluations alike, so the gap between the two calculations is the data. Factor by factor, it is ε +3.2 %, p −2.1 %, f +0.6 % and η +1.5 %, mostly from U-235's 11 hand-typed resonances and its missing unresolved range.

### The four factors at the end

The factors use Day 21's cut at 0.625 eV, and count every nuclide.

|  | ε | p | f | η | k∞ |
| --- | --- | --- | --- | --- | --- |
| reference (continuous energy, ENDF/B-VIII.0, square) | 1.2356 | 0.6460 | 0.9345 | 1.8227 | 1.3616 |
| our cell calculation, ENDF/B-VIII.0 | 1.2397 (+0.3 %) | 0.6454 (−0.1 %) | 0.9351 (+0.1 %) | 1.8233 (+0.0 %) | 1.3642 |
| our cell calculation, our data | 1.2718 (+2.9 %) | 0.6345 (−1.8 %) | 0.9406 (+0.7 %) | 1.8496 (+1.5 %) | 1.4041 |

Read the small differences with care. OpenMC's own factors multiply to 1.3597, 140 pcm below its k. Most likely its absorption tally does not subtract the extra neutrons of (n,2n), while our data count (n,2n) as negative absorption. So our product is exactly our k.

**Day 1's ε and p are not these.** With the 0.625 eV cut, ε holds every fission above the cut, and p every absorption above it. So U-235's fission and capture in its resonances, between 0.625 eV and 1 MeV, are inside today's ε and p. Day 1's ε held only the fission above 1 MeV, and its p only U-238's capture below 1 MeV. Split at 1 MeV, the reaction rates of our cell calculation give Day 1's factors back:

| part of εp | Day 1 | our cell, our data | our cell, ENDF/B-VIII.0 |
| --- | --- | --- | --- |
| above 1 MeV: the neutrons gained by fast fission minus those lost by absorption there (Day 1's ε) | 1.011 | 1.045 | 1.041 |
| U-238 capture from 0.625 eV to 1 MeV (Day 1's p) | 0.772 | 0.781 | 0.787 |
| fission and absorption in U-235 and water from 0.625 eV to 1 MeV | 1 (left out) | 0.990 | 0.977 |
| εp | 0.780 | 0.807 | 0.800 |

The third row is two large factors that almost cancel. U-235's epithermal fission raises ε by 17 % (ENDF/B-VIII.0: 14 %), and the epithermal absorption, 96 % of it in U-235, lowers p by 15 %. That is why the textbook formula can leave both out, and why today's ε is 1.24 and not the 1.04–1.09 of the 1 MeV split.

On the same data, Day 1's p is 1 % low and its ε 3 % low. Day 1 lets a fast neutron collide only in the rod where it was born. A fast neutron often crosses the thin water layer without a collision, so in the lattice many fast neutrons reach the neighbouring rods before they slow down below 1 MeV.

### Group constants and reaction rates

- **U-238 resonance capture (Day 17).** In the 5–9.5 eV group, which holds the 6.67 eV resonance, our capture is 12.2 b against OpenMC's 11.8 b. The groups from 3 to 120 eV agree within 7 % (70–90 eV: −14 %), 120–200 eV are 16 % low, and above 200 eV they agree within 9 %.
- **Two-group constants (Day 21).** Thermal Σ\_a = 0.100 cm⁻¹ against 0.091; fast-to-thermal removal 0.0197 against 0.0194 cm⁻¹; D = 1.09 and 0.30 cm against 1.10 and 0.32 cm.
- **Migration (Day 23).** The two-group L₁² + L₂² is 38 cm² against 40 cm².

### Summary

Our method, on good data, is 139 pcm from a Monte Carlo reference, and almost all of that is due to data processing. Our own data, through the same method, are 2.2 % too reactive, and the reason is U-235. The one fix that would matter most is U-235's resonance data: our evaluation has 11 of its 3195 resolved resonances and no unresolved range. U-235's fission and capture above 0.625 eV carry most of the gap, so with the full ENDF/B-VIII.0 resonance data the factors that would move most are ε, now 3.2 % too high, and p, now 2.1 % too low.
