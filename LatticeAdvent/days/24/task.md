# Day 24: Checking against OpenMC

Twenty-three days built a lattice calculation from a handful of hand-typed numbers. Today there is no code to write. We compare the result with OpenMC, a continuous-energy Monte Carlo code, and ask which approximation costs how much. Until today the k-meter showed only our own numbers, on purpose: a reference read too early misleads, because a k close to the answer can hide wrong physics.

## Three kinds of reference

A Monte Carlo code follows neutrons one by one through pointwise cross sections and the real geometry. It makes almost no approximation in energy, angle or space. What it cannot fix is the data it is given. So OpenMC ran our cell (pitch 1.26 cm, fuel radius 0.4096 cm, fuel at 900 K, water at 580 K) in three ways.

- **Continuous energy on ENDF/B-VIII.0.** The real evaluation, hydrogen bound in water, a square cell with reflective sides. 25 million histories give k∞ = 1.36161 ± 0.00019. This is the reference for the whole calendar.
- **Continuous energy on our own evaluation.** The same code on the data typed in on Days 2–13 and 18: our resonances, smooth tables, U-238's probability tables and Nelkin's water. Against the first run, this isolates our data, with no processing in between.
- **Multigroup on our group data.** OpenMC in multigroup mode, on exactly the 38-group libraries the k-meter uses, for both data tracks. Against our own k, this isolates our transport method. Against continuous energy on the same evaluation, it isolates our processing.

Every case ran on the square cell and on the Wigner–Seitz cylinder with a white boundary, so that the geometry can be separated too.

## Making libraries for OpenMC

OpenMC reads its data from HDF5 files, and its Python API writes them.

**Multigroup.** An `openmc.XSdata` object per material holds the total, absorption, fission, ν-fission and χ per group and the g→h scattering matrix; `openmc.MGXSLibrary` collects them with the group structure. Day 18's region libraries go in as they are, before the transport correction. The anisotropy goes in as an angular histogram per matrix row, whose mean cosine is Day 18's μ̄. A transport-corrected P0 matrix cannot go in: its diagonal is negative in the water.

**Continuous energy.** An `openmc.data.IncidentNeutron` holds one nuclide: a cross section per reaction (MT 2 elastic, 18 fission, 91 inelastic, 102 capture) on an energy grid, and the energy and angle distributions of what comes out. Ours is written with the calendar's own functions: `pointwise` on a fine grid at each temperature, Day 13's probability tables from 200 eV to 100 keV, Day 18's evaporation spectrum for MT 91, and ν(E) with the Watt spectrum for fission. Bound hydrogen is an `openmc.data.ThermalScattering` table made from Nelkin's law on Day 10's (α, β) grid.

Collapsed back to our 38 groups, every cross section of that file agrees with the group data to 0.04 %. Without this check, a difference between two runs could be a bug in the conversion rather than physics.

## k∞ along the calendar

| Days | k∞ | against the reference |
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

The column does not converge, and it should not. Day 1 lands within 450 pcm with a one-group formula, but its factors tell why: εp is 2.2 % below the reference (0.780 against 0.798) and fη 3.0 % above it (1.755 against 1.703). Two errors of about the same size cancel. fη is high because a smeared cell has no thermal flux dip in the fuel; that error stays until Day 19 separates fuel and water.

Each later day removes one error, and k moves away whenever the error it removes was cancelling another. Day 13 adds U-238's capture above 200 eV and k falls 1129 pcm below the reference. Days 14–15 put the rod alone in water, which shields too little. Day 16 adds the neighbours' shadow and εp comes back to 2.0 % low. Day 17's lookup costs only 0.5 % in capture. From Day 18 on, the ENDF track shows what the method does on good data: 139 pcm above the reference at the end. Our own data stay about 2.2 % high.

So judge a day by its reaction rates, not by k. A k∞ within 450 pcm with fη 3 % off would give wrong pin powers, a wrong thermal flux and a wrong burn-up of U-235.

## Where the error comes from

At the end of the chain, each run takes one approximation away from the next.

| Step | ENDF/B-VIII.0 | our evaluation | what it isolates |
| --- | --- | --- | --- |
| our k vs OpenMC multigroup, same data, same cylinder | +2 pcm | +5 pcm | the transport method |
| multigroup, cylinder vs square cell | −32 pcm | −38 pcm | the cell shape |
| multigroup vs continuous energy, square cell, same evaluation | +168 pcm | +160 pcm | the processing |
| our evaluation vs ENDF/B-VIII.0, continuous energy, square cell |  | +2094 pcm | the data |
| **our k vs the reference** | **+139 pcm** | **+2222 pcm** | everything |

**The transport method costs nothing measurable.** Flat sources in 3 + 3 rings and the transport correction agree with OpenMC on the same group data to within its statistics, about 15 pcm.

**The cylinder is cheap only in multigroup.** With fixed group data the square cell and the cylinder differ by 30–40 pcm. In continuous energy they differ by 150–190 pcm, and p is 0.4 % lower in the cylinder: the white boundary changes how the neighbouring rods shadow the rod's resonances, its Dancoff factor. Group data shielded once, with the square lattice's Dancoff factor, cannot feel that. This is why we compare with the square cell.

**The processing costs about 160 pcm.** That covers equivalence self-shielding, the fixed library weight and the 38 groups. On ENDF/B-VIII.0 it sits almost all in ε (+0.33 %; p, f and η agree to 0.03 %): the fast and epithermal fission production of the group data is slightly high, and the resonance absorption is right. On our evaluation it is ε −0.2 % and p +0.4 %.

**The data cost 2.1 %.** In continuous energy our evaluation is 2094 pcm above ENDF/B-VIII.0; through our processing the gap is 2086 pcm. The processing treats both evaluations alike, so the gap between the two tracks is the data. Factor by factor it is ε +3.2 %, p −2.1 %, f +0.6 % and η +1.5 %, mostly from U-235's 11 hand-typed resonances and its missing unresolved range.

## The four factors at the end

The factors use the 0.625 eV cut of Day 21 and count every nuclide.

|  | ε | p | f | η | k∞ |
| --- | --- | --- | --- | --- | --- |
| reference (continuous energy, ENDF/B-VIII.0, square) | 1.2356 | 0.6460 | 0.9345 | 1.8227 | 1.3616 |
| our cell calculation, ENDF/B-VIII.0 | 1.2398 (+0.3 %) | 0.6452 (−0.1 %) | 0.9353 (+0.1 %) | 1.8232 (+0.0 %) | 1.3642 |
| our cell calculation, our data | 1.2721 (+3.0 %) | 0.6343 (−1.8 %) | 0.9408 (+0.7 %) | 1.8496 (+1.5 %) | 1.4041 |

Read the small differences with care. OpenMC's own factors multiply to 1.3597, 140 pcm below its k. Most likely its absorption tally does not subtract the extra neutrons of (n,2n), while our data count (n,2n) as negative absorption, so our product is our k exactly.

## Group constants and reaction rates

- **U-238 resonance capture (Day 17).** In the 5–9.5 eV group, which holds the 6.67 eV resonance, our capture is 12.2 b against OpenMC's 11.8 b. Groups from 3 to 120 eV agree within 7 % (70–90 eV: −14 %), 120–200 eV are 16 % low, and above 200 eV they agree within 9 %.
- **Two-group constants (Day 21).** Thermal Σ\_a = 0.100 cm⁻¹ against 0.091; fast-to-thermal removal 0.0197 against 0.0194 cm⁻¹; D = 1.10 / 0.30 cm against 1.10 / 0.32 cm.
- **Migration (Day 23).** The two-group L₁² + L₂² is 39 cm² against 40 cm².

### What you should see

Our method, on good data, lands 139 pcm from a Monte Carlo reference, and almost all of that is processing. Our own data, through the same method, are 2.2 % too reactive, and the reason is U-235. If you could fix one thing in our evaluation, what would it be, and which factor would move?
