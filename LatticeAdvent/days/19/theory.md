# Day 19: Collision probabilities

## The integral transport equation

Assume regions with flat, isotropic sources Q\_i per unit volume. Then the collision rate in region j is

$$\Sigma_j V_j \phi_j = \sum_i Q_i V_i P_{ij}.$$

P\_ij depends only on the geometry and the total cross sections, so it is computed once per group. With Q the scattering and fission sources, this is a small linear system per group. This collision-probability (CP) method was the main method of lattice codes from the 1960s (Carlvik's AE-279 treats exactly our annular cells) until the method of characteristics replaced it in 2D.

## From 3D to chords

In an infinite cylinder, a neutron at polar angle θ to the axis travels s/sin θ while it moves a distance s in the plane. Averaging the attenuation over the solid angle gives Ki₂ per unit chord. Integrating the source along one segment and the collisions along another increases the order of the Bickley function by two, hence Ki₃ (Ki₃′ = −Ki₂, Ki₂(0) = 1). For a thin segment the self kernel goes to 0; for a thick one, to t − π/4.

<!-- schematic:chords -->
<div class="figure">
<svg viewBox="0 0 560 300" width="560" height="300" role="img" aria-label="Annular cell with parallel chords; one chord with segments a and b and the gap between them; side view of the flight out of the plane">
<defs><marker id="chord-ink" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--ink)"/></marker><marker id="chord-acc" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--accent)"/></marker><marker id="chord-mut" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--muted)"/></marker></defs>
<circle cx="140" cy="140" r="120" fill="var(--water)" stroke="var(--ink)" stroke-width="1.2"/>
<circle cx="140" cy="140" r="69.14" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1.2"/>
<circle cx="140" cy="140" r="39.92" fill="none" stroke="var(--muted)" stroke-width="0.8"/>
<circle cx="140" cy="140" r="56.45" fill="none" stroke="var(--muted)" stroke-width="0.8"/>
<circle cx="140" cy="140" r="89.37" fill="none" stroke="var(--muted)" stroke-width="0.8"/>
<circle cx="140" cy="140" r="105.8" fill="none" stroke="var(--muted)" stroke-width="0.8"/>
<circle cx="140" cy="140" r="69.14" fill="none" stroke="var(--ink)" stroke-width="1.2"/>
<line x1="87.69" y1="32" x2="192.31" y2="32" stroke="var(--muted)" stroke-width="0.6"/>
<line x1="54.3" y1="56" x2="225.7" y2="56" stroke="var(--muted)" stroke-width="0.6"/>
<line x1="36.08" y1="80" x2="243.92" y2="80" stroke="var(--muted)" stroke-width="0.6"/>
<line x1="25.53" y1="104" x2="254.47" y2="104" stroke="var(--muted)" stroke-width="0.6"/>
<line x1="20.6" y1="128" x2="259.4" y2="128" stroke="var(--muted)" stroke-width="0.6"/>
<line x1="20.6" y1="152" x2="259.4" y2="152" stroke="var(--muted)" stroke-width="0.6"/>
<line x1="25.53" y1="176" x2="254.47" y2="176" stroke="var(--muted)" stroke-width="0.6"/>
<line x1="36.08" y1="200" x2="243.92" y2="200" stroke="var(--muted)" stroke-width="0.6"/>
<line x1="54.3" y1="224" x2="225.7" y2="224" stroke="var(--muted)" stroke-width="0.6"/>
<line x1="87.69" y1="248" x2="192.31" y2="248" stroke="var(--muted)" stroke-width="0.6"/>
<line x1="22.94" y1="113.6" x2="257.06" y2="113.6" stroke="var(--ink)" stroke-width="1.4"/>
<line x1="22.94" y1="109.6" x2="22.94" y2="117.6" stroke="var(--ink)" stroke-width="1"/>
<line x1="37.55" y1="109.6" x2="37.55" y2="117.6" stroke="var(--ink)" stroke-width="1"/>
<line x1="54.62" y1="109.6" x2="54.62" y2="117.6" stroke="var(--ink)" stroke-width="1"/>
<line x1="76.1" y1="109.6" x2="76.1" y2="117.6" stroke="var(--ink)" stroke-width="1"/>
<line x1="90.1" y1="109.6" x2="90.1" y2="117.6" stroke="var(--ink)" stroke-width="1"/>
<line x1="110.06" y1="109.6" x2="110.06" y2="117.6" stroke="var(--ink)" stroke-width="1"/>
<line x1="169.94" y1="109.6" x2="169.94" y2="117.6" stroke="var(--ink)" stroke-width="1"/>
<line x1="189.9" y1="109.6" x2="189.9" y2="117.6" stroke="var(--ink)" stroke-width="1"/>
<line x1="203.9" y1="109.6" x2="203.9" y2="117.6" stroke="var(--ink)" stroke-width="1"/>
<line x1="225.38" y1="109.6" x2="225.38" y2="117.6" stroke="var(--ink)" stroke-width="1"/>
<line x1="242.45" y1="109.6" x2="242.45" y2="117.6" stroke="var(--ink)" stroke-width="1"/>
<line x1="257.06" y1="109.6" x2="257.06" y2="117.6" stroke="var(--ink)" stroke-width="1"/>
<line x1="90.1" y1="113.6" x2="110.06" y2="113.6" stroke="var(--accent)" stroke-width="3"/>
<line x1="225.38" y1="113.6" x2="242.45" y2="113.6" stroke="var(--accent)" stroke-width="3"/>
<text x="100.08" y="99.6" text-anchor="middle" class="lbl acc">t<tspan baseline-shift="sub" font-size="0.75em">a</tspan></text>
<text x="233.92" y="99.6" text-anchor="middle" class="lbl acc">t<tspan baseline-shift="sub" font-size="0.75em">b</tspan></text>
<path d="M 110.06 121.6 q 0 6 6 6 L 219.38 127.6 q 6 0 6 -6" fill="none" stroke="var(--muted)" stroke-width="1"/>
<text x="167.72" y="141.6" text-anchor="middle" class="lbl" style="fill:var(--muted)" font-size="11">gap g</text>
<text x="140" y="286" text-anchor="middle" class="lbl" style="fill:var(--muted)" font-size="11">3 fuel + 3 water rings, parallel chords</text>
<line x1="320" y1="210" x2="520" y2="210" stroke="var(--ink)" stroke-width="1.4"/>
<text x="420" y="228" text-anchor="middle" class="lbl" font-size="11">chord in the plane: s</text>
<line x1="320" y1="210" x2="520" y2="85.03" stroke="var(--accent)" stroke-width="1.6" marker-end="url(#chord-acc)"/>
<line x1="520" y1="210" x2="520" y2="85.03" stroke="var(--muted)" stroke-width="1" stroke-dasharray="3 3"/>
<path d="M 366 210 A 46 46 0 0 0 359.01 185.62" fill="none" stroke="var(--ink)" stroke-width="1"/>
<text x="376" y="200" text-anchor="start" class="lbl">θ</text>
<text x="440" y="114" text-anchor="end" class="lbl acc" font-size="11">flight: s / cos θ</text>
<text x="420" y="60" text-anchor="middle" class="lbl" font-size="11">e^(−Σs/cos θ) averaged over θ</text>
<text x="420" y="76" text-anchor="middle" class="lbl" font-size="11">→ Bickley functions Ki<tspan baseline-shift="sub" font-size="0.75em">n</tspan>(Σs)</text>
<text x="420" y="286" text-anchor="middle" class="lbl" style="fill:var(--muted)" font-size="11">side view along the chord</text>
</svg>
<p class="cap">Left: the cell's rings and one family of parallel chords (all directions in the plane are alike). Along the highlighted chord, a neutron born in segment a reaches segment b after crossing the gap g. Right: the neutron also leaves the plane at an angle θ and flies s/cos θ for a chord length s. Averaging the attenuation over θ is what turns e^(−τ) into the Bickley functions.</p>
</div>
<!-- /schematic -->

## Reciprocity

The pair kernel is symmetric in t\_a and t\_b, hence V\_iΣ\_iP\_ij = V\_jΣ\_jP\_ji. Codes use this to compute only half of the matrix; the checks use it to find errors.

## Why the rings matter

With rings, the thermal flux, born in the water, is lower in the fuel where U-235 absorbs it, and f falls from 0.948 to 0.941. In the resonance groups, the flux in the fuel is lower where U-238 absorbs: this is spatial self-shielding between groups, on top of Day 17's equivalence, and it raises p. Three fuel and three water rings converge k∞ to about 10 pcm.

## How good is 1D CP?

The method has three assumptions: flat sources in a few rings, a transport correction for anisotropic scattering, and a white boundary. Day 24 tests each of them against a Monte Carlo code run on exactly our group data.
