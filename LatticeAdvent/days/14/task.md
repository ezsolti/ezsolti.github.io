Since Day 5 the rod has entered the calculation only as one number added to the background, Wigner's escape term 1/(N l̄). Today we see where it comes from. A neutron in the fuel at a resonance energy either came from a collision in the fuel or flew in from the water, and how many fly in depends on how easily neutrons get **out** of the rod: the escape probability. Wigner's rational formula turns the rod into a homogeneous mixture with a larger σ₀. The exact one for a cylinder is provided, and the difference costs about 950 pcm.

Everything is per U-238 atom, for one rod of radius `cell["r_fuel"]` in an infinite moderator with the undisturbed 1/E flux: an isolated rod (the neighbours come on Day 16). `cylinder_escape(sigma_t, r)` gives the exact escape probability for a macroscopic total Σ\_t (1/cm).

<div class="figure">
<svg viewBox="0 0 560 275" width="560" height="275" role="img" aria-label="A neutron born in the rod escapes or collides inside; transfers between fuel and moderator obey reciprocity">
<defs><marker id="esc-ink" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--ink)"/></marker><marker id="esc-acc" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--accent)"/></marker><marker id="esc-mut" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--muted)"/></marker></defs>
<rect x="25" y="15" width="230" height="230" fill="var(--water)" stroke="var(--ink)" stroke-width="1.2"/>
<circle cx="140" cy="130" r="78" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1.2"/>
<circle cx="112" cy="150" r="3.2" fill="var(--ink)"/>
<line x1="112" y1="150" x2="248" y2="52" stroke="var(--accent)" stroke-width="1.6" marker-end="url(#esc-acc)"/>
<text x="196" y="36" text-anchor="middle" class="lbl acc">escapes: P</text>
<circle cx="130" cy="84" r="3.2" fill="var(--ink)"/>
<line x1="130" y1="84" x2="160" y2="120" stroke="var(--ink)" stroke-width="1.6"/>
<line x1="155.5" y1="115.5" x2="164.5" y2="124.5" stroke="var(--ink)" stroke-width="1.6"/><line x1="155.5" y1="124.5" x2="164.5" y2="115.5" stroke="var(--ink)" stroke-width="1.6"/>
<text x="140" y="236" text-anchor="middle" class="lbl" font-size="11">or collides in it: 1 − P</text>
<line x1="80.13" y1="180" x2="199.87" y2="180" stroke="var(--muted)" stroke-width="1.2" stroke-dasharray="4 3"/>
<text x="140" y="196" text-anchor="middle" class="lbl" style="fill:var(--muted)" font-size="11">a chord</text>
<text x="140" y="262" text-anchor="middle" class="lbl" style="fill:var(--muted)">isolated rod in water</text>
<rect x="305" y="15" width="230" height="230" fill="var(--water)" stroke="var(--ink)" stroke-width="1.2"/>
<circle cx="420" cy="130" r="78" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1.2"/>
<path d="M 440 105 Q 500 70 520 30" fill="none" stroke="var(--accent)" stroke-width="1.6" marker-end="url(#esc-acc)"/>
<text x="500" y="76" text-anchor="start" class="lbl acc">P<tspan baseline-shift="sub" font-size="0.75em">FM</tspan></text>
<path d="M 330 220 Q 360 200 385 170" fill="none" stroke="var(--ink)" stroke-width="1.6" marker-end="url(#esc-ink)"/>
<text x="326" y="212" text-anchor="end" class="lbl">P<tspan baseline-shift="sub" font-size="0.75em">MF</tspan></text>
<text x="420" y="136" text-anchor="middle" class="lbl" font-size="14">F</text>
<text x="345" y="40" text-anchor="middle" class="lbl" font-size="14">M</text>
<text x="420" y="262" text-anchor="middle" class="lbl" font-size="12">V<tspan baseline-shift="sub" font-size="0.75em">F</tspan> Σ<tspan baseline-shift="sub" font-size="0.75em">F</tspan> P<tspan baseline-shift="sub" font-size="0.75em">FM</tspan> = V<tspan baseline-shift="sub" font-size="0.75em">M</tspan> Σ<tspan baseline-shift="sub" font-size="0.75em">M</tspan> P<tspan baseline-shift="sub" font-size="0.75em">MF</tspan></text>
</svg>
<p class="cap">Left: a neutron born in the rod either collides in it or escapes on its first flight. All that matters is the chords it can fly along, whose mean is l̄ = 4V/S. Right: the transfers between fuel (F) and moderator (M) are the same straight lines read both ways, which is reciprocity: the moderator's own data drop out of the fuel's balance.</p>
</div>

### Step 1: The mean chord

Every escape formula needs one length, the average distance a neutron crosses the body along a straight line. For any convex body Cauchy showed

$$\bar l = \frac{4V}{S},$$

which is 2r for a cylinder. Write `mean_chord(volume, surface)`.

### Step 2: Wigner's rational approximation

The escape probability of a neutron born uniformly in the body has two easy limits: 1 for a transparent body, and 1/(Σ\_t l̄) for a black one, where only neutrons born within a mean free path of the surface get out. Wigner joined them:

$$P_\text{W} = \frac{1}{1 + \Sigma_t\bar l}.$$

Write `wigner_escape(sigma_t, lbar)` for numbers and arrays, and compare it with `cylinder_escape`. Where is Wigner worst, and by how much?

### Step 3: The flux in the rod

Collisions in the fuel at energy E come from two sources. The fuel's own scattering source per U-238 atom is (λσ\_p + σ\_b)/E (Day 12's IR form, σ\_b the other fuel nuclides), and a fraction P of it escapes before colliding. Neutrons from the water arrive too. Reciprocity says that the water's flat 1/E flux causes in the fuel P times the collisions that the same flat flux would cause there, Pσ\*/E. With the IR total σ\* = σ\_a + λσ\_s + σ\_b the balance gives

$$\varphi(E) = \frac{(1 - P)\,(\lambda\sigma_p + \sigma_b) + P\,\sigma^*}{E\,\sigma^*},\qquad P = P(N_r\sigma^*).$$

Write `rod_flux(energy, xs, N_r, sigma_b, lam, sigma_p, escape)`, where `escape` maps the macroscopic N\_rσ\* to P; you will pass Wigner and the exact cylinder. Check three limits: Wigner's P gives exactly Day 12's IR flux with σ₀ = σ\_b + 1/(N\_r l̄), which is where Day 5's escape term came from; P = 0 gives homogeneous fuel; P = 1 gives the moderator's 1/E.

### Step 4: The resonance integral

What matters for p is the number of captures:

$$I = \int_{E_\text{low}}^{E_\text{high}} \sigma_c(E)\,\varphi(E)\,dE.$$

Write `resonance_integral(energy, capture, phi, e_low, e_high)`, trapezoidal over the grid points in \[E\_low, E\_high\].

### What you should see

Our rod spans Σ\_t l̄ from 0.36 between resonances to 85 at the 6.67 eV peak, so much of the resonance wings sits where Wigner is worst. With the exact escape more moderator neutrons reach the fuel, and the resonance groups capture 6–13 % more.

The k-meter recomputes the captures between 200 and 3 eV with both escapes (λ = 0.2): 17.41 b with Wigner, 18.53 b exact. The resonance integral goes from 24.5 to 25.6 b and **k∞ = 1.3239**, 963 pcm below Day 13. What does an isolated rod have around it that a rod in the lattice does not?
