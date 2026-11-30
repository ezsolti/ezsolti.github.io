One cell repeated forever is a fine model of the middle of an assembly, but an assembly is not uniform. A 17 × 17 PWR assembly has 25 water-filled guide tubes among its 264 pins, and the pins around them see more thermal neutrons. To see that, the cells must talk to each other. Today we couple Day 19's cylinders through their surfaces with **interface currents**, the method of the 1970s lattice codes, and solve a 3 × 3 cluster. Repeated by reflection it is an infinite lattice; with water in the centre, one position in nine is a water hole.

Each cell is still a Wigner–Seitz cylinder of rings, but what leaves it is now counted, not returned. In every group a cell answers two kinds of source: neutrons born in its rings, and neutrons entering through its surface.

### Step 1: The response of one cell

Neutrons born in ring j collide in ring i with Day 19's P\_ji and leave with P\_j,esc. Neutrons entering isotropically through the surface collide in ring i with Day 20's P\_s,i, or cross without colliding:

$$P_{s,i} = \frac{4\,V_i\,\Sigma_i\,P_{i,\text{esc}}}{S},\qquad P_{ss} = 1 - \sum_i P_{s,i}.$$

Write `cell_response(P, P_esc, volumes, sigma, radius)`, returning `{"P", "esc", "P_s", "P_ss"}`: together they describe the cell completely in this group.

### Step 2: Passing neutrons between cells

The cylinder stands for a square cell with four faces. The simplest coupling, **DP0**, shares a cell's outgoing neutrons equally among its four faces, isotropically, and sends what crosses a face into the neighbour behind it:

$$\text{in}_{r,c} = \tfrac14\big(\text{out}_{r-1,c} + \text{out}_{r+1,c} + \text{out}_{r,c-1} + \text{out}_{r,c+1}\big).$$

At the edge of the cluster the face is a mirror, so the cell gets its own quarter back. Write `incoming(out)` for an `(ny, nx)` array; `np.pad(..., mode="edge")` does the mirror. When all cells send out the same, each gets back what it sent: Day 20's white boundary.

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

### Step 3: One group of the cluster

In one group, with s\_j the within-group scattering of ring j and q\_j all other sources, the balance of cell c is

$$\Sigma_i V_i\,\phi_i = \sum_j V_j\,(q_j + s_j\phi_j)\,P_{ji} + \text{in}_c\,P_{s,i},\qquad \text{out}_c = \sum_j V_j\,(q_j + s_j\phi_j)\,P_{j,\text{esc}} + \text{in}_c\,P_{ss}.$$

All of it is linear in the ring fluxes and the outgoing currents. Write `group_solve(cells, q, nx, ny)`, each cell a dict with `V`, `sigma`, `self` and `resp`; return the ring fluxes per cell and the outgoing currents as an `(ny, nx)` array. Nine cells of six rings and one current each make 63 unknowns, one dense solve; `incoming` applied to the columns of an identity gives the coupling matrix.

### Step 4: The outer iterations (provided)

`cluster_eigenvalue` calls your `group_solve` for every group from the fastest down, with the last fission source and the scattering from groups already solved, and sweeps the thermal groups three more times below 4 eV. This is Gauss–Seidel over the groups, what real codes do when the matrices are too large to invert.

### What you should see

Nine equal pins give back Day 20's **k∞ = 1.4041** to 10⁻⁶, every pin at the same power, in 17 outer iterations. Replace the centre pin by water and k rises to **1.4315**, +1364 pcm (ENDF/B-VIII.0: 1.3642 → 1.3901, +1368 pcm). The four pins facing the hole run 1.7 % above the mean, the corners 1.7 % below. Why does removing fuel raise k here?
