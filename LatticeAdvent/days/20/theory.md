# Day 20: The boundary of the cell

## Motivation behind white boundary

In an infinite lattice of square cells, reflecting faces are exact. By symmetry, the neutrons that enter a cell through a face are the mirror image of the neutrons that leave it through that face. The Wigner–Seitz cylinder has no flat faces. With mirror reflection on a circle, some neutrons would travel again and again along chords that never cross the fuel, and this does not happen in the real lattice. With a white boundary, a returning neutron has a new random direction, and it enters at a random point of the surface. For a tight lattice this is closer to the real square cell than a reflecting circle, and it needs only the N values P\_s,i in each group. Day 24 measures its effect on k. As an example, in the 0.1 eV group 41 % of the neutrons born in the inner fuel ring escape on their first flight. They come back through the white boundary, and four in five of them have their first collision in the water.

<!-- schematic:white -->
<div class="figure">
<svg viewBox="0 0 640 340" width="640" height="340" role="img" aria-label="A neutron leaves the cylinder and returns elsewhere on its surface with a cosine distribution">
<defs><marker id="white-ink" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--ink)"/></marker><marker id="white-acc" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--accent)"/></marker><marker id="white-mut" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--muted)"/></marker></defs>
<circle cx="260" cy="140" r="105" fill="var(--water)" stroke="var(--ink)" stroke-width="1.2"/>
<circle cx="260" cy="140" r="60.5" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1.2"/>
<circle cx="260" cy="140" r="34.93" fill="none" stroke="var(--muted)" stroke-width="0.7"/>
<circle cx="260" cy="140" r="49.4" fill="none" stroke="var(--muted)" stroke-width="0.7"/>
<circle cx="260" cy="140" r="60.5" fill="none" stroke="var(--muted)" stroke-width="0.7"/>
<circle cx="260" cy="140" r="78.2" fill="none" stroke="var(--muted)" stroke-width="0.7"/>
<circle cx="260" cy="140" r="92.57" fill="none" stroke="var(--muted)" stroke-width="0.7"/>
<circle cx="260" cy="140" r="105" fill="none" stroke="var(--ink)" stroke-width="1.8"/>
<circle cx="240" cy="155" r="3.2" fill="var(--ink)"/>
<line x1="240" y1="155" x2="370.59" y2="62.57" stroke="var(--accent)" stroke-width="1.6" marker-end="url(#white-acc)"/>
<text x="386.01" y="57.77" text-anchor="start" class="lbl acc">leaves</text>
<line x1="161.33" y1="175.91" x2="160.09" y2="161.73" stroke="var(--ink)" stroke-width="1.3" marker-end="url(#white-ink)"/>
<line x1="161.33" y1="175.91" x2="173.42" y2="142.69" stroke="var(--ink)" stroke-width="1.3" marker-end="url(#white-ink)"/>
<line x1="161.33" y1="175.91" x2="196.58" y2="140.67" stroke="var(--ink)" stroke-width="1.3" marker-end="url(#white-ink)"/>
<line x1="161.33" y1="175.91" x2="213.02" y2="157.1" stroke="var(--ink)" stroke-width="1.3" marker-end="url(#white-ink)"/>
<line x1="161.33" y1="175.91" x2="210.99" y2="180.26" stroke="var(--ink)" stroke-width="1.3" marker-end="url(#white-ink)"/>
<line x1="161.33" y1="175.91" x2="191.95" y2="193.59" stroke="var(--ink)" stroke-width="1.3" marker-end="url(#white-ink)"/>
<line x1="161.33" y1="175.91" x2="169.5" y2="187.57" stroke="var(--ink)" stroke-width="1.3" marker-end="url(#white-ink)"/>
<text x="147.33" y="167.91" text-anchor="end" class="lbl" font-size="11">comes back in:</text>
<text x="147.33" y="181.91" text-anchor="end" class="lbl" font-size="11">anywhere on S,</text>
<text x="147.33" y="195.91" text-anchor="end" class="lbl" font-size="11">cosine in angle</text>
<path d="M 382.01 89.77 C 450 330 110 340 153.33 209.91" fill="none" stroke="var(--muted)" stroke-width="1" marker-end="url(#white-mut)" stroke-dasharray="4 4"/>
<text x="400" y="150" text-anchor="start" class="lbl" font-size="12">P^w = P + P<tspan baseline-shift="sub" font-size="0.75em">esc</tspan> P<tspan baseline-shift="sub" font-size="0.75em">s</tspan> / Σ P<tspan baseline-shift="sub" font-size="0.75em">s</tspan></text>
</svg>
<p class="cap">The white boundary: a neutron that reaches the surface is returned, as if by an identical neighbour, at a random point of the surface with the isotropic (cosine) inward distribution. Where it then collides is P<sub>s</sub>, and the returns repeat until it does.</p>
</div>
<!-- /schematic -->

## Reciprocity at the surface

Let an isotropic flux enter through a convex surface. Reciprocity links the first collisions in ring i with the escape from ring i, in the same way as for two volumes on Day 14:

$$\frac{S}{4}\,P_{s,i} = V_i\,\Sigma_i\,P_{i,\text{esc}}.$$

Here S/4 is the number of neutrons that enter through the surface per unit time when the incoming flux is isotropic and equal to 1: the inward current of such a flux is 1/4 per unit area. So the white boundary needs only Day 19's P\_ij and P\_i,esc.

## Inner and outer iterations

Lattice codes split the eigenvalue problem into two nested iterations. The inner iterations find the scattering source for a fixed fission source. The outer iterations update the fission source and k. With 228 unknowns, we need no inner iterations: one linear solve with (I − M) gives the scattering source exactly. The outer iteration over k and the fission source stays. A state-of-the-art 2D assembly calculation has about 10³ regions and 50 to 100 groups, so 10⁴ to 10⁵ unknowns. The full matrix I − M would then have up to 10¹⁰ entries, which is too large to store and invert. Such a code therefore solves one group at a time, from the fastest to the slowest, and repeats this pass over the groups (Gauss–Seidel iteration, Day 22). The outer iteration is the power method. After n iterations its error is proportional to (k₂/k₁)ⁿ, where k₁ and k₂ are the two largest eigenvalues of A.

In one cell, the second eigenvector is a change in the shape of the fission source: more fission in the inner fuel ring and less in the outer one, or the other way round. The fission neutrons of all fuel rings slow down and are thermalised in the same water. So the thermal flux, and with it the next fission source, has almost the same shape whatever the shape of the previous source was. A difference between the fuel rings therefore almost disappears within one generation. The dominance ratio is about 2 × 10⁻³. Compared to a unit cell, a core is many migration lengths across (the migration length is a measure of the distance from a neutron's birth to its absorption). Two distant parts of a core exchange few neutrons, so the shape of the fission source changes only slowly from one generation to the next. The dominance ratio of a core is 0.99 or more, and the power method then needs acceleration, for example Chebyshev extrapolation or the coarse-mesh finite difference method (CMFD).

## What the iteration conserves

With a white boundary nothing leaks. Every neutron born is absorbed in the cell, so k = production / absorption. This is also why Day 21's four factors multiply to k exactly.
