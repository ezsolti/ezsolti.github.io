# Day 7: Elastic slowing down

## One collision

In the centre-of-mass frame, an elastic collision only turns the velocities. If every direction is equally likely there, the energy of the neutron in the laboratory is uniform on \[αE, E\]. Hydrogen can stop a neutron in one collision. Oxygen (α = 0.78) and U-238 (α = 0.983) slow it only a little.

## Lethargy

From 2 MeV to 1 eV is 14.5 units of lethargy, so a neutron needs about 14.5/ξ collisions. A Monte Carlo code finds the same number by sampling E′ uniformly on \[αE, E\] again and again; the matrix does it for all neutrons of a group at once. A mixture slows neutrons down with its slowing-down power ξΣ\_s = Σ\_i ξ\_i Σ\_s,i. Day 1 used it in p. Far from the source and with little absorption, the flux per unit lethargy is constant, φ(u) = q/(ξΣ\_s). Here q is the slowing-down density: the number of neutrons that pass an energy per cm³ and second. This is the 1/E spectrum that Day 4 used in its weight.

<!-- schematic:lethargy -->
<div class="figure">
<svg viewBox="0 0 600 290" width="600" height="290" role="img" aria-label="Four average collisions on hydrogen on an energy axis and on a lethargy axis">
<defs><marker id="lethargy-ink" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--ink)"/></marker><marker id="lethargy-acc" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--accent)"/></marker><marker id="lethargy-mut" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--muted)"/></marker></defs>
<line x1="150" y1="8" x2="150" y2="260" stroke="var(--ink)" stroke-width="1"/>
<line x1="110" y1="14" x2="190" y2="14" stroke="var(--muted)" stroke-width="0.8"/>
<text x="102" y="18" text-anchor="end" class="lbl">E<tspan baseline-shift="sub" font-size="0.75em">0</tspan></text>
<line x1="110" y1="134" x2="190" y2="134" stroke="var(--muted)" stroke-width="0.8"/>
<text x="102" y="138" text-anchor="end" class="lbl">E<tspan baseline-shift="sub" font-size="0.75em">1</tspan></text>
<line x1="110" y1="194" x2="190" y2="194" stroke="var(--muted)" stroke-width="0.8"/>
<text x="102" y="198" text-anchor="end" class="lbl">E<tspan baseline-shift="sub" font-size="0.75em">2</tspan></text>
<line x1="110" y1="224" x2="190" y2="224" stroke="var(--muted)" stroke-width="0.8"/>
<text x="102" y="228" text-anchor="end" class="lbl">E<tspan baseline-shift="sub" font-size="0.75em">3</tspan></text>
<line x1="110" y1="239" x2="190" y2="239" stroke="var(--muted)" stroke-width="0.8"/>
<text x="102" y="243" text-anchor="end" class="lbl">E<tspan baseline-shift="sub" font-size="0.75em">4</tspan></text>
<path d="M156,14 Q194,74 156,137" fill="none" stroke="var(--ink)" stroke-width="1.3" marker-end="url(#lethargy-ink)"/>
<path d="M156,134 Q185,164 156,197" fill="none" stroke="var(--ink)" stroke-width="1.3" marker-end="url(#lethargy-ink)"/>
<path d="M156,194 Q174.5,209 156,227" fill="none" stroke="var(--ink)" stroke-width="1.3" marker-end="url(#lethargy-ink)"/>
<path d="M156,224 Q169.25,231.5 156,242" fill="none" stroke="var(--ink)" stroke-width="1.3" marker-end="url(#lethargy-ink)"/>
<text x="150" y="280" text-anchor="middle" class="lbl">energy E</text>
<line x1="430" y1="8" x2="430" y2="260" stroke="var(--ink)" stroke-width="1"/>
<line x1="390" y1="14" x2="470" y2="14" stroke="var(--muted)" stroke-width="0.8"/>
<text x="382" y="18" text-anchor="end" class="lbl">u<tspan baseline-shift="sub" font-size="0.75em">0</tspan></text>
<line x1="390" y1="74" x2="470" y2="74" stroke="var(--muted)" stroke-width="0.8"/>
<text x="382" y="78" text-anchor="end" class="lbl">u<tspan baseline-shift="sub" font-size="0.75em">1</tspan></text>
<line x1="390" y1="134" x2="470" y2="134" stroke="var(--muted)" stroke-width="0.8"/>
<text x="382" y="138" text-anchor="end" class="lbl">u<tspan baseline-shift="sub" font-size="0.75em">2</tspan></text>
<line x1="390" y1="194" x2="470" y2="194" stroke="var(--muted)" stroke-width="0.8"/>
<text x="382" y="198" text-anchor="end" class="lbl">u<tspan baseline-shift="sub" font-size="0.75em">3</tspan></text>
<line x1="390" y1="254" x2="470" y2="254" stroke="var(--muted)" stroke-width="0.8"/>
<text x="382" y="258" text-anchor="end" class="lbl">u<tspan baseline-shift="sub" font-size="0.75em">4</tspan></text>
<path d="M436,14 Q465,44 436,77" fill="none" stroke="var(--ink)" stroke-width="1.3" marker-end="url(#lethargy-ink)"/>
<path d="M436,74 Q465,104 436,137" fill="none" stroke="var(--ink)" stroke-width="1.3" marker-end="url(#lethargy-ink)"/>
<path d="M436,134 Q465,164 436,197" fill="none" stroke="var(--ink)" stroke-width="1.3" marker-end="url(#lethargy-ink)"/>
<path d="M436,194 Q465,224 436,257" fill="none" stroke="var(--ink)" stroke-width="1.3" marker-end="url(#lethargy-ink)"/>
<text x="430" y="280" text-anchor="middle" class="lbl">lethargy u = ln(E<tspan baseline-shift="sub" font-size="0.75em">0</tspan>/E)</text>
</svg>
<p class="cap">The same four average collisions on hydrogen. On an energy axis (left) the steps shrink: each collision takes away half of what is left. On a lethargy axis (right) all steps have the same length. The figure shows the average step of many neutrons; a single neutron jumps a random amount each time, anywhere on [αE, E].</p>
</div>
<!-- /schematic -->

## The slowing-down equation in groups

Without upscattering, the balance of group g contains only faster groups. So one sweep from the top is the exact solution. The scattering inside the group goes to the left side. What is left there, Σ\_t,g − Σ\_g→g, is the removal cross section: the collisions that take a neutron out of the group.

<!-- schematic:matrixshape -->
<div class="figure">
<svg viewBox="0 0 600 194" width="600" height="194" role="img" aria-label="Which cells of a transfer matrix are filled">
<defs><marker id="matrixshape-ink" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--ink)"/></marker><marker id="matrixshape-acc" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--accent)"/></marker><marker id="matrixshape-mut" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--muted)"/></marker></defs>
<rect x="20" y="34" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="31" y="34" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="42" y="34" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="53" y="34" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="64" y="34" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="75" y="34" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="86" y="34" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="97" y="34" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="108" y="34" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="119" y="34" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="130" y="34" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="141" y="34" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="31" y="45" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="42" y="45" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="53" y="45" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="64" y="45" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="75" y="45" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="86" y="45" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="97" y="45" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="108" y="45" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="119" y="45" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="130" y="45" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="141" y="45" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="42" y="56" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="53" y="56" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="64" y="56" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="75" y="56" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="86" y="56" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="97" y="56" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="108" y="56" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="119" y="56" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="130" y="56" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="141" y="56" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="53" y="67" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="64" y="67" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="75" y="67" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="86" y="67" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="97" y="67" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="108" y="67" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="119" y="67" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="130" y="67" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="141" y="67" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="64" y="78" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="75" y="78" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="86" y="78" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="97" y="78" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="108" y="78" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="119" y="78" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="130" y="78" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="141" y="78" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="75" y="89" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="86" y="89" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="97" y="89" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="108" y="89" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="119" y="89" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="130" y="89" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="141" y="89" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="86" y="100" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="97" y="100" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="108" y="100" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="119" y="100" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="130" y="100" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="141" y="100" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="97" y="111" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="108" y="111" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="119" y="111" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="130" y="111" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="141" y="111" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="108" y="122" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="119" y="122" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="130" y="122" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="141" y="122" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="119" y="133" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="130" y="133" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="141" y="133" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="130" y="144" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="141" y="144" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="141" y="155" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="20" y="34" width="132" height="132" fill="none" stroke="var(--ink)" stroke-width="1"/>
<text x="86" y="24" text-anchor="middle" class="lbl" font-size="11">H-1 at rest</text>
<rect x="168" y="34" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="179" y="34" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="190" y="34" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="179" y="45" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="190" y="45" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="201" y="45" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="190" y="56" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="201" y="56" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="212" y="56" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="201" y="67" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="212" y="67" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="223" y="67" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="212" y="78" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="223" y="78" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="234" y="78" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="223" y="89" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="234" y="89" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="245" y="89" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="234" y="100" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="245" y="100" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="256" y="100" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="245" y="111" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="256" y="111" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="267" y="111" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="256" y="122" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="267" y="122" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="278" y="122" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="267" y="133" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="278" y="133" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="289" y="133" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="278" y="144" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="289" y="144" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="289" y="155" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="168" y="34" width="132" height="132" fill="none" stroke="var(--ink)" stroke-width="1"/>
<text x="234" y="24" text-anchor="middle" class="lbl" font-size="11">O-16 at rest</text>
<rect x="316" y="34" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="327" y="45" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="338" y="56" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="349" y="67" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="360" y="78" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="371" y="89" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="382" y="100" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="393" y="111" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="404" y="122" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="415" y="133" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="426" y="144" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="437" y="155" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="316" y="34" width="132" height="132" fill="none" stroke="var(--ink)" stroke-width="1"/>
<text x="382" y="24" text-anchor="middle" class="lbl" font-size="11">U-238 at rest</text>
<rect x="464" y="34" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="475" y="34" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="486" y="34" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="475" y="45" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="486" y="45" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="497" y="45" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="486" y="56" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="497" y="56" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="508" y="56" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="497" y="67" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="508" y="67" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="519" y="67" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="508" y="78" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="519" y="78" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="530" y="78" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="519" y="89" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="530" y="89" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="541" y="89" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="530" y="100" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="541" y="100" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="552" y="100" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="541" y="111" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="552" y="111" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="563" y="111" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="552" y="122" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="563" y="122" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="574" y="122" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="585" y="122" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="552" y="133" width="11" height="11" fill="var(--accent)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="563" y="133" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="574" y="133" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="585" y="133" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="552" y="144" width="11" height="11" fill="var(--accent)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="563" y="144" width="11" height="11" fill="var(--accent)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="574" y="144" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="585" y="144" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="552" y="155" width="11" height="11" fill="var(--accent)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="563" y="155" width="11" height="11" fill="var(--accent)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="574" y="155" width="11" height="11" fill="var(--accent)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="585" y="155" width="11" height="11" fill="var(--ink)" stroke="none" stroke-width="0" fill-opacity="0.75"/>
<rect x="464" y="34" width="132" height="132" fill="none" stroke="var(--ink)" stroke-width="1"/>
<line x1="464" y1="122" x2="596" y2="122" stroke="var(--accent)" stroke-width="1" stroke-dasharray="4 3"/>
<line x1="552" y1="34" x2="552" y2="166" stroke="var(--accent)" stroke-width="1" stroke-dasharray="4 3"/>
<text x="530" y="24" text-anchor="middle" class="lbl" font-size="11">Day 8: thermal</text>
<text x="20" y="184" text-anchor="start" class="lbl" style="fill:var(--muted)" font-size="10">row = group before, column = group after, fastest first</text>
<text x="596" y="184" text-anchor="end" class="lbl acc" font-size="10">accent: upscatter</text>
</svg>
<p class="cap">The shape of a transfer matrix (12 groups for the sketch). With nuclei at rest only the diagonal and the cells to its right are filled: hydrogen fills the whole row, oxygen a narrow band, U-238 almost only the diagonal. From Day 8 the thermal groups below a cut (dashed) form a block filled on both sides of the diagonal: there a neutron can also gain energy, from the bottom group to a few groups above it, but never back to the fast groups.</p>
</div>
<!-- /schematic -->

## What a processing code does

NJOY's GROUPR module makes exactly this matrix for elastic scattering (MT 2). A real library differs in three ways:

- It takes the angular distribution in the centre-of-mass frame from the evaluation, and it stores several Legendre moments of the matrix (P₀ to P₃ or P₅). For light nuclei, P₁ later gives the transport correction.
- Below a few eV it replaces the rows for nuclei at rest with a thermal matrix (Days 8–11).
- Inelastic scattering, (n,2n) and other reactions get their own matrices, and all of them are added up.

ξ itself is not stored. Only hand formulas need it.

## What is still missing

- **Thermal motion.** Below about 1 eV the water molecules move as fast as the neutrons, so a collision can also speed a neutron up. With nuclei at rest, neutrons only go down until they are absorbed. Days 8–11.
- **Anisotropy.** Above about 1 MeV, oxygen scatters forward in the centre-of-mass frame. The transport correction of Day 18 accounts for this.
- **Inelastic scattering.** Above about 45 keV (U-238) and 6 MeV (O-16), a neutron can lose a fixed amount of energy to an excited state of the nucleus. This is much more than an elastic collision with U-238 can take. Today it is counted as elastic.
- **Space.** Fuel and water are smeared into one mixture. The flux dip in the fuel comes on Days 14–20.
