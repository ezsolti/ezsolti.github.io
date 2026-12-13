# Day 16: Dancoff

## Neighbouring rods

Dancoff and Ginsburg (1944) investigated how many neutrons a rod still receives directly from the moderator when other rods are around it. Take a point on the surface, and the neutrons that arrive there from a flat, isotropic source in the water. Without neighbours, all of them come from the water. With neighbours, the directions that point at another rod bring fewer, because along them the water is only as thick as the gap. The relative loss of current is C. For black rods, it is also the probability that a neutron leaving the rod reaches another rod before it collides.

<!-- schematic:dancoff -->
<div class="figure">
<svg viewBox="0 0 360 360" width="360" height="360" role="img" aria-label="Square lattice of rods; rays leave one rod, some reach a neighbouring rod before colliding in the water">
<defs><marker id="danc-ink" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--ink)"/></marker><marker id="danc-acc" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--accent)"/></marker><marker id="danc-mut" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--muted)"/></marker></defs>
<clipPath id="danc-clip"><rect x="0" y="0" width="360" height="360"/></clipPath>
<g clip-path="url(#danc-clip)">
<rect x="0" y="0" width="360" height="360" fill="var(--water)" stroke="none" stroke-width="1.2"/>
<circle cx="-122.4" cy="482.4" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="-122.4" cy="381.6" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="-122.4" cy="280.8" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="-122.4" cy="180" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="-122.4" cy="79.2" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="-122.4" cy="-21.6" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="-122.4" cy="-122.4" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="-21.6" cy="482.4" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="-21.6" cy="381.6" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="-21.6" cy="280.8" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="-21.6" cy="180" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="-21.6" cy="79.2" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="-21.6" cy="-21.6" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="-21.6" cy="-122.4" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="79.2" cy="482.4" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="79.2" cy="381.6" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="79.2" cy="280.8" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="79.2" cy="180" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="79.2" cy="79.2" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="79.2" cy="-21.6" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="79.2" cy="-122.4" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="180" cy="482.4" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="180" cy="381.6" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="180" cy="280.8" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="180" cy="180" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="180" cy="79.2" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="180" cy="-21.6" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="180" cy="-122.4" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="280.8" cy="482.4" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="280.8" cy="381.6" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="280.8" cy="280.8" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="280.8" cy="180" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="280.8" cy="79.2" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="280.8" cy="-21.6" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="280.8" cy="-122.4" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="381.6" cy="482.4" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="381.6" cy="381.6" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="381.6" cy="280.8" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="381.6" cy="180" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="381.6" cy="79.2" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="381.6" cy="-21.6" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="381.6" cy="-122.4" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="482.4" cy="482.4" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="482.4" cy="381.6" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="482.4" cy="280.8" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="482.4" cy="180" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="482.4" cy="79.2" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="482.4" cy="-21.6" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="482.4" cy="-122.4" r="32.77" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<line x1="129.6" y1="0" x2="129.6" y2="360" stroke="var(--muted)" stroke-width="0.6" stroke-dasharray="2 4"/>
<line x1="0" y1="129.6" x2="360" y2="129.6" stroke="var(--muted)" stroke-width="0.6" stroke-dasharray="2 4"/>
<line x1="230.4" y1="0" x2="230.4" y2="360" stroke="var(--muted)" stroke-width="0.6" stroke-dasharray="2 4"/>
<line x1="0" y1="230.4" x2="360" y2="230.4" stroke="var(--muted)" stroke-width="0.6" stroke-dasharray="2 4"/>
<line x1="28.8" y1="0" x2="28.8" y2="360" stroke="var(--muted)" stroke-width="0.6" stroke-dasharray="2 4"/>
<line x1="0" y1="28.8" x2="360" y2="28.8" stroke="var(--muted)" stroke-width="0.6" stroke-dasharray="2 4"/>
<line x1="331.2" y1="0" x2="331.2" y2="360" stroke="var(--muted)" stroke-width="0.6" stroke-dasharray="2 4"/>
<line x1="0" y1="331.2" x2="360" y2="331.2" stroke="var(--muted)" stroke-width="0.6" stroke-dasharray="2 4"/>
<line x1="209.7" y1="166.15" x2="241.24" y2="211.2" stroke="var(--ink)" stroke-width="1.2"/>
<line x1="237.74" y1="207.7" x2="244.74" y2="214.7" stroke="var(--ink)" stroke-width="1.6"/><line x1="237.74" y1="214.7" x2="244.74" y2="207.7" stroke="var(--ink)" stroke-width="1.6"/>
<line x1="209.7" y1="166.15" x2="220.85" y2="176.76" stroke="var(--ink)" stroke-width="1.2"/>
<line x1="217.35" y1="173.26" x2="224.35" y2="180.26" stroke="var(--ink)" stroke-width="1.6"/><line x1="217.35" y1="180.26" x2="224.35" y2="173.26" stroke="var(--ink)" stroke-width="1.6"/>
<line x1="209.7" y1="166.15" x2="250.14" y2="191.56" stroke="var(--accent)" stroke-width="1.5" marker-end="url(#danc-acc)"/>
<line x1="209.7" y1="166.15" x2="243.85" y2="179.07" stroke="var(--ink)" stroke-width="1.2"/>
<line x1="240.35" y1="175.57" x2="247.35" y2="182.57" stroke="var(--ink)" stroke-width="1.6"/><line x1="240.35" y1="182.57" x2="247.35" y2="175.57" stroke="var(--ink)" stroke-width="1.6"/>
<line x1="209.7" y1="166.15" x2="215.03" y2="167.02" stroke="var(--ink)" stroke-width="1.2"/>
<line x1="211.53" y1="163.52" x2="218.53" y2="170.52" stroke="var(--ink)" stroke-width="1.6"/><line x1="211.53" y1="170.52" x2="218.53" y2="163.52" stroke="var(--ink)" stroke-width="1.6"/>
<line x1="209.7" y1="166.15" x2="251.89" y2="164.57" stroke="var(--accent)" stroke-width="1.5" marker-end="url(#danc-acc)"/>
<line x1="209.7" y1="166.15" x2="231.63" y2="160.86" stroke="var(--ink)" stroke-width="1.2"/>
<line x1="228.13" y1="157.36" x2="235.13" y2="164.36" stroke="var(--ink)" stroke-width="1.6"/><line x1="228.13" y1="164.36" x2="235.13" y2="157.36" stroke="var(--ink)" stroke-width="1.6"/>
<line x1="209.7" y1="166.15" x2="355.03" y2="98.38" stroke="var(--accent)" stroke-width="1.5" marker-end="url(#danc-acc)"/>
<line x1="209.7" y1="166.15" x2="247.69" y2="138.12" stroke="var(--ink)" stroke-width="1.2"/>
<line x1="244.19" y1="134.62" x2="251.19" y2="141.62" stroke="var(--ink)" stroke-width="1.6"/><line x1="244.19" y1="141.62" x2="251.19" y2="134.62" stroke="var(--ink)" stroke-width="1.6"/>
<line x1="209.7" y1="166.15" x2="217.32" y2="157.73" stroke="var(--ink)" stroke-width="1.2"/>
<line x1="213.82" y1="154.23" x2="220.82" y2="161.23" stroke="var(--ink)" stroke-width="1.6"/><line x1="213.82" y1="161.23" x2="220.82" y2="154.23" stroke="var(--ink)" stroke-width="1.6"/>
<line x1="209.7" y1="166.15" x2="252.03" y2="94.89" stroke="var(--accent)" stroke-width="1.5" marker-end="url(#danc-acc)"/>
<line x1="209.7" y1="166.15" x2="219.86" y2="137.1" stroke="var(--ink)" stroke-width="1.2"/>
<line x1="216.36" y1="133.6" x2="223.36" y2="140.6" stroke="var(--ink)" stroke-width="1.6"/><line x1="216.36" y1="140.6" x2="223.36" y2="133.6" stroke="var(--ink)" stroke-width="1.6"/>
<line x1="209.7" y1="166.15" x2="209.97" y2="164.17" stroke="var(--ink)" stroke-width="1.2"/>
<line x1="206.47" y1="160.67" x2="213.47" y2="167.67" stroke="var(--ink)" stroke-width="1.6"/><line x1="206.47" y1="167.67" x2="213.47" y2="160.67" stroke="var(--ink)" stroke-width="1.6"/>
<line x1="209.7" y1="166.15" x2="205.94" y2="105.87" stroke="var(--ink)" stroke-width="1.2"/>
<line x1="202.44" y1="102.37" x2="209.44" y2="109.37" stroke="var(--ink)" stroke-width="1.6"/><line x1="202.44" y1="109.37" x2="209.44" y2="102.37" stroke="var(--ink)" stroke-width="1.6"/>
<line x1="209.7" y1="166.15" x2="205.03" y2="148.74" stroke="var(--ink)" stroke-width="1.2"/>
<line x1="201.53" y1="145.24" x2="208.53" y2="152.24" stroke="var(--ink)" stroke-width="1.6"/><line x1="201.53" y1="152.24" x2="208.53" y2="145.24" stroke="var(--ink)" stroke-width="1.6"/>
<circle cx="209.7" cy="166.15" r="3.5" fill="var(--ink)"/>
</g>
<rect x="0" y="0" width="360" height="360" fill="none" stroke="var(--ink)" stroke-width="1"/>
</svg>
<p class="cap">Neutrons leaving one point of the central rod's surface, drawn to scale (pitch 1.26 cm, fuel radius 0.41 cm). Red: the neutron enters another rod without a collision; the others collide in the water first (×). The Dancoff correction C is the red fraction, averaged over all points of the surface and all directions with the cosine weight. An isolated rod has C = 0: every escape reaches the moderator.</p>
</div>
<!-- /schematic -->

## Carlvik's direct method

Take a neutron that leaves the surface with impact parameter y and in-plane angle a. Its line crosses a length t(y, a) of moderator before it meets another rod. With the polar angle folded in as on Day 14,

$$C = \frac{4}{\pi}\,\big\langle \mathrm{Ki}_3\big(\Sigma_m t(y, a)\big)\big\rangle_{y,\ a}$$

(Carlvik, AE-257). `lattice_dancoff` finds, for each line, the first rod it hits among all rods within 25 mean free paths, on 128 × 128 Gauss points. It reproduces Carlvik's tables to about 2 × 10⁻⁴.

## Sauer's approximation

C depends on the whole distribution of chord lengths through the water, from rod to rod. Sauer assumes a simple shape for this distribution, an exponential shifted by τ. It uses only two facts about the real lattice: the mean chord ℓ̄\_m, and τ for the shortest paths between neighbouring rods (square or hex). Carlvik's direct method follows the real lines through the real lattice, so it needs no assumed shape.

Carlvik tabulated Sauer's error as an absolute difference in C: up to 0.025 for very open square lattices, and below 0.01 at the pitches of light-water reactors. Ours is 0.003 low, about 1 % of C = 0.301.

## The escape into the lattice

A neutron that enters a neighbour has the same chance T to cross it as any neutron that enters a rod with a cosine current. Only the uncollided path counts: a collision in a neighbour is treated like a collision in the own rod. This is right in an infinite lattice of identical rods. For a black rod, P\_FM → (1 − C)/(Σℓ̄): as if a fraction C of the rod's surface were covered by its neighbours. The fuel volume V stays the same, only (1 − C)S is open to the water, so the effective mean chord is 4V/((1 − C)S) = ℓ̄/(1 − C). For a thin rod, P\_FM → 1. With the exact P and Sauer's C, the captures between 1000 and 3 eV go from 20.20 b to 17.06 b, and between 200 and 3 eV from 18.53 b to 15.40 b.

## What is left

Above 200 eV, Day 13's tables still assume an isolated rod, and below 3 eV the groups are Day 12's. Day 17 uses the same lattice escape in all groups. fη comes out too high, because in the real cell the thermal flux in the fuel is lower than in the water, which a smeared cell cannot show.
