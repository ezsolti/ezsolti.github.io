# Day 24: Checking against OpenMC

## Making libraries for OpenMC

OpenMC reads its data from HDF5 files, and its Python API writes them.

**Multigroup.** One `openmc.XSdata` object per material holds the total, absorption, fission, ν-fission and χ of each group, and the g→h scattering matrix. `openmc.MGXSLibrary` collects them with the group structure. Day 18's region libraries go in as they are, before the transport correction. The anisotropy goes in as an angular histogram per row of the matrix, whose mean cosine is Day 18's μ̄. A transport-corrected P0 matrix cannot be used: its diagonal is negative in the water.

**Continuous energy.** An `openmc.data.IncidentNeutron` holds one nuclide: a cross section per reaction (MT 2 elastic, 18 fission, 91 inelastic, 102 capture) on an energy grid, and the energy and angle distributions of what comes out. Ours is written with the calendar's own functions: `pointwise` on a fine grid at each temperature, Day 13's probability tables from 200 eV to 100 keV, Day 18's evaporation spectrum for MT 91, and ν(E) with the Watt spectrum for fission. Bound hydrogen is an `openmc.data.ThermalScattering` table made from Nelkin's law on Day 10's (α, β) grid.

Collapsed back to our 38 groups, every cross section of that file agrees with the group data to 0.04 %. Without this check, a difference between two runs could be a bug in the conversion rather than physics.
