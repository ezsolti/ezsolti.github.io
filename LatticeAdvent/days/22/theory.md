# Day 22: A real lattice

## Interface currents

Collision probabilities (CP) over a whole assembly would need P\_ij between every pair of regions, from chords that cross many cells. Interface-current methods cut the problem at the cell boundaries: CP inside each cell, and between the cells only the face currents, described by a few angular moments. The cell responses are computed once per group and cell type, and the assembly becomes a sparse system in the currents. [Sanchez (1977)](https://www.osti.gov/biblio/5311072) is an early study of this coupling of cells by interface currents in regular lattices. CASMO-1 to CASMO-3 used a related method, transmission probabilities between homogenised cells; [CASMO-4](https://www.osti.gov/biblio/5715735) replaced it with the method of characteristics.

<!-- schematic:cluster -->
<div class="figure">
<svg viewBox="0 0 600 340" width="600" height="340" role="img" aria-label="A 3 by 3 cluster of pin cells with a water hole in the centre; arrows show quarter currents crossing the faces of one cell and returning at the cluster's edge">
<defs><marker id="clus-ink" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--ink)"/></marker><marker id="clus-acc" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--accent)"/></marker><marker id="clus-mut" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--muted)"/></marker></defs>
<rect x="20" y="40" width="96" height="96" fill="var(--water)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="68" cy="88" r="31.21" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<rect x="116" y="40" width="96" height="96" fill="var(--water)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="164" cy="88" r="31.21" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<rect x="212" y="40" width="96" height="96" fill="var(--water)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="260" cy="88" r="31.21" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<rect x="20" y="136" width="96" height="96" fill="var(--water)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="68" cy="184" r="31.21" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<rect x="116" y="136" width="96" height="96" fill="var(--water)" stroke="var(--ink)" stroke-width="1"/>
<rect x="212" y="136" width="96" height="96" fill="var(--water)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="260" cy="184" r="31.21" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<rect x="20" y="232" width="96" height="96" fill="var(--water)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="68" cy="280" r="31.21" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<rect x="116" y="232" width="96" height="96" fill="var(--water)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="164" cy="280" r="31.21" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<rect x="212" y="232" width="96" height="96" fill="var(--water)" stroke="var(--ink)" stroke-width="1"/>
<circle cx="260" cy="280" r="31.21" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1"/>
<text x="164" y="188" text-anchor="middle" class="lbl" font-size="11">water</text>
<line x1="198" y1="96" x2="226" y2="96" stroke="var(--accent)" stroke-width="1.8" marker-end="url(#clus-acc)"/>
<line x1="226" y1="80" x2="198" y2="80" stroke="var(--ink)" stroke-width="1.4" marker-end="url(#clus-ink)"/>
<line x1="130" y1="80" x2="102" y2="80" stroke="var(--accent)" stroke-width="1.8" marker-end="url(#clus-acc)"/>
<line x1="102" y1="96" x2="130" y2="96" stroke="var(--ink)" stroke-width="1.4" marker-end="url(#clus-ink)"/>
<line x1="156" y1="122" x2="156" y2="150" stroke="var(--accent)" stroke-width="1.8" marker-end="url(#clus-acc)"/>
<line x1="172" y1="150" x2="172" y2="122" stroke="var(--ink)" stroke-width="1.4" marker-end="url(#clus-ink)"/>
<path d="M 152 50 L 152 30 Q 164 10 176 30 L 176 50" fill="none" stroke="var(--accent)" stroke-width="1.8" marker-end="url(#clus-acc)"/>
<rect x="20" y="40" width="288" height="288" fill="none" stroke="var(--ink)" stroke-width="2.2"/>
<line x1="338" y1="70" x2="366" y2="70" stroke="var(--accent)" stroke-width="1.8" marker-end="url(#clus-acc)"/>
<text x="376" y="74" text-anchor="start" class="lbl" font-size="11">¼ of what this cell sends out</text>
<line x1="366" y1="100" x2="338" y2="100" stroke="var(--ink)" stroke-width="1.4" marker-end="url(#clus-ink)"/>
<text x="376" y="104" text-anchor="start" class="lbl" font-size="11">¼ of what the neighbour</text>
<text x="376" y="118" text-anchor="start" class="lbl" font-size="11">behind the face sends out</text>
<path d="M 342.0 160 L 342.0 148 Q 352.0 132 362.0 148 L 362.0 160" fill="none" stroke="var(--accent)" stroke-width="1.8" marker-end="url(#clus-acc)"/>
<text x="376" y="152" text-anchor="start" class="lbl" font-size="11">cluster edge (mirror):</text>
<text x="376" y="166" text-anchor="start" class="lbl" font-size="11">its own ¼ comes back</text>
</svg>
<p class="cap">The 3 × 3 cluster with water in the centre. Each cell is computed as its Wigner–Seitz cylinder. DP0 splits what leaves a cell equally over its four faces, and each face brings in a quarter of what the neighbour behind it sends out. At the cluster's edge the face is a mirror, and the cell gets its own quarter back. Shown for the top middle cell; every cell does the same.</p>
</div>
<!-- /schematic -->

## What DP0 assumes

DP0 keeps one number per face and group: the neutrons that cross the face. It takes their angular flux as isotropic and constant over the face. Our version goes one step further: the cylinder has no faces, so a cell sends the same quarter through each of its four faces. Two things are lost. Direction is lost: a neutron that flies towards a corner of the cell enters the face neighbour, not the diagonal cell. Position is lost: the square face is not our cylinder's circle. So the corner cells get neutrons from the water hole only through their face neighbours. DP1 adds linearly anisotropic terms on each face (Marleau and Hébert 1992), and the method of characteristics drops the cell boundaries altogether.

## Why the water helps

Our cell has a water-to-fuel volume ratio of 2.0, typical of a PWR, and it is undermoderated: more water raises p more than it lowers f. More water per unit of fuel means more slowing down per U-238 atom, so a smaller fraction of the neutrons is captured in the U-238 resonances while they slow down. Replacing one pin in nine with water gains about 1400 pcm: 1364 pcm with our data, and 1368 pcm with ENDF/B-VIII.0 (1.3642 to 1.3901). The pins next to the hole have 1.7 % more power than the mean, and the corner pins 1.7 % less. Our water has no dissolved boron. In a PWR the water holds boron, of the order of 1000 ppm at the start of a cycle, and boron absorbs thermal neutrons. Then more water also means more absorption in the water, f falls faster, and above a certain boron concentration a water hole can lower k.

## What is still missing

The pins next to the hole use the cross sections of the infinite lattice. A pin next to water has fewer fuel neighbours, so its resonances are less shielded, and it captures more in U-238's resonances. A production code re-shields each pin with its own Dancoff factor before it solves.
