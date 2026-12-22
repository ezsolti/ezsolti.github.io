**References:** OpenMC continuous energy on ENDF/B-VIII.0 (1.36161 ± 0.00019, the reference) and on our own evaluation; OpenMC multigroup on our 38-group data, processed from our evaluation and from ENDF/B-VIII.0.

**Libraries:** multigroup through `openmc.XSdata` and `openmc.MGXSLibrary`; continuous energy through `openmc.data.IncidentNeutron` and `ThermalScattering`, written with the calendar's own functions.

**Numbers:** our k on ENDF/B-VIII.0 is 139 pcm above the reference. The transport method costs under 5 pcm, the cylinder in group data about 35 pcm, the processing about 160 pcm. Our data add 2094 pcm.

**Lesson:** Day 1's 444 pcm is two 3 % errors that cancel. Judge by factors and reaction rates, not by k.
