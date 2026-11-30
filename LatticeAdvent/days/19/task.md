Yesterday's k∞ smeared fuel and water into one mixture. That hides the main fact of a pin cell: thermal neutrons are born in the water and absorbed in the fuel, so the thermal flux is lower in the fuel. Today the cell becomes what a 1D lattice code sees: the Wigner–Seitz cylinder (radius d/√π = 0.711 cm) cut into rings, three of fuel and three of water. What connects the rings is the **first-flight collision probability** P\_ij: the probability that a neutron born uniformly and isotropically in ring i makes its first collision in ring j.

### Step 1: The chords

All directions in the plane are alike in a cylinder, so one family of parallel chords is enough. `annular_tracks(radii)` places them by Gauss quadrature and lists, for each chord, the rings it crosses and the length in each, with quadrature weights w (cm) and ring areas V\_i.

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

### Step 2: The kernels

A neutron that also moves out of the plane sees each optical length stretched; averaging the attenuation over the polar angle gives Day 14's Ki₃ (`ki3_fast` is a fast table). For a source segment of optical length t\_a, a gap g and a target segment t\_b, the neutrons per unit chord that collide first in b, in their own segment, and that leave through the chord's end are

$$K(t_a, t_b, g) = \mathrm{Ki}_3(g) - \mathrm{Ki}_3(g + t_a) - \mathrm{Ki}_3(g + t_b) + \mathrm{Ki}_3(g + t_a + t_b),$$

$$K_\text{self}(t_a) = t_a - \big[\mathrm{Ki}_3(0) - \mathrm{Ki}_3(t_a)\big],\qquad K_\text{esc}(t_a, g) = \mathrm{Ki}_3(g) - \mathrm{Ki}_3(g + t_a).$$

Write `pair_kernel(ta, tb, gap)`, `self_kernel(t)` and `escape_kernel(t, gap)` for arrays.

### Step 3: The collision probabilities

For each chord, compute the optical lengths τ = Σ\_ring·ℓ of its segments and their running sum. Accumulate with the chord's weight: the pair kernel for every pair a before b into A\_ij, the self kernel into A\_ii, and the escape kernel to the chord's end into E\_i. That counts one direction; averaging both gives

$$V_i\Sigma_i P_{ij} = \tfrac12\big(A_{ij} + A_{ji}\big)\ (i \ne j),\qquad V_i\Sigma_i P_{ii} = A_{ii},\qquad V_i\Sigma_i P_{i,\text{esc}} = E_i.$$

Write `collision_probabilities(tracks, sigma)`, returning `(P, P_esc)`. `np.triu_indices` gives the pairs and `np.add.at` accumulates into regions; padding segments have region −1 and length 0. Three things must hold: Σ\_j P\_ij + P\_i,esc = 1; reciprocity V\_iΣ\_iP\_ij = V\_jΣ\_jP\_ji; and for one ring P\_esc is Day 14's exact cylinder escape.

### What you should see

The k-meter closes the cell with a white boundary and iterates the multigroup balance with your P\_ij in every group (Day 20 builds both parts). Every ring gets its own flux. The thermal flux in the fuel is 0.891 of the water's, so f drops from 0.948 to 0.941; the fuel also shields its resonances in space, and p rises. **k∞ = 1.4041**, 318 pcm above Day 18.

With ENDF/B-VIII.0 the same calculation gives **1.3642**, 2.9 % below our data with the same functions. Which of our evaluation's simplifications would you fix first?
