Yesterday the k-meter closed the cell and iterated it with two provided pieces; today we build them. The first is the boundary: Day 19's P\_ij belong to an isolated cylinder, where a neutron reaching the surface is gone, while in the lattice an identical neighbour sends an identical neutron back. The second is the iteration: the scattering and fission sources depend on the fluxes they produce, and k is the number that makes the balance close.

### Step 1: Neutrons that come in

The **white boundary** returns every escaping neutron uniformly over the surface with an isotropic (cosine-weighted) inward distribution. Where does it collide? Reciprocity answers without new chords: with S = 2πR the perimeter,

$$P_{s,i} = \frac{4\,V_i\,\Sigma_i\,P_{i,\text{esc}}}{S},\qquad P_{ss} = 1 - \sum_i P_{s,i},$$

where P\_ss is the chance of crossing the cell without collision and leaving again.

### Step 2: Close the boundary

A neutron born in i collides in j on its first flight, or escapes, returns and collides in j, or crosses and escapes again, and so on. The geometric series 1 + P\_ss + P\_ss² + … sums to 1/Σ\_k P\_s,k:

$$P^w_{ij} = P_{ij} + \frac{P_{i,\text{esc}}\,P_{s,j}}{\sum_k P_{s,k}}.$$

Write `white_boundary(P, P_esc, volumes, sigma, radius)`. Every neutron now collides in the cell, Σ\_j P^w\_ij = 1, and reciprocity still holds.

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

### Step 3: The balance as two operators

In every ring i and group g, collisions equal the neutrons arriving from all isotropic sources:

$$\Sigma_{i,g}V_i\,\phi_{i,g} = \sum_j V_j\,P^w_{ji,g}\,Q_{j,g},\qquad Q_{j,g} = \sum_h \Sigma_{s,j}(h\to g)\,\phi_{j,h} + \frac{\chi_g}{k}\sum_h \nu\Sigma_{f,j,h}\,\phi_{j,h}.$$

Number the unknowns φ\_i,g as one vector (index i·G + g). The balance reads φ = Mφ + Fφ/k, where row (i, g), column (j, h) of M is V\_jP^w\_ji,g Σ\_s,j(h→g)/(Σ\_i,gV\_i), and F is the same with χ\_g νΣ\_f,j,h. Write `cell_operators(regions, tracks, chi, collision_probabilities)`: one call of `collision_probabilities` and `white_boundary` per group. 6 × 38 = 228 unknowns, so dense matrices are fine.

### Step 4: Power iteration

Solve the scattering exactly, (I − M)y = Fx, so one fission generation is y = Ax with A = (I − M)⁻¹F. Iterate on the fission source from x = 1, with production weights w\_i,g = V\_i νΣ\_f,i,g:

$$y = Ax,\qquad k = \frac{w\cdot y}{w\cdot x},\qquad x \leftarrow y/k.$$

Write `power_iteration(M, F, w, tol, max_it)`, returning `(k, x, history)`. Each step multiplies the error by the **dominance ratio**, the second eigenvalue of A over the first. Two limits must hold: with nothing leaking k is production over absorption, and a cell of one material is Day 18's infinite medium with a flat flux.

### What you should see

The same k as yesterday, **1.4041** with our data and **1.3642** with ENDF/B-VIII.0, but now every part is yours. Three iterations bring k to 10⁻¹⁰, a fourth confirms it. In the 0.1 eV group half of the neutrons born in the inner fuel ring escape on first flight, and the white boundary sends them back, mostly into the water. Why does a single cell converge so fast, and why would a whole core not?
