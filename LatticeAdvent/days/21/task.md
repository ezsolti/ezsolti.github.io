The cell is solved: Day 20 left the flux φ\_i,g in every ring and group, and everything a lattice code passes on comes from these numbers. Today we read them three ways: as exact four factors, as the thermal flux ratio between water and fuel, and as the group constants a core simulator wants, first per group for the whole cell, then in two groups.

`cell(track)` returns Day 20's converged solution for either data set: `(regions, volumes, phi, chi, k)`, with `phi[i, g]` for 3 fuel and 3 water rings and one fission neutron per generation.

### Step 1: Four factors from reaction rates

Since Day 1 the four factors were models. Now they can be counted. With the absorption and production rates A and νF, and "th" for the groups below 0.625 eV, define them as a Monte Carlo tally would:

$$A = \sum_{i,g} V_i\,\Sigma_{a,i,g}\,\phi_{i,g},\quad \nu F = \sum_{i,g} V_i\,\nu\Sigma_{f,i,g}\,\phi_{i,g},\qquad \varepsilon = \frac{\nu F}{\nu F_\text{th}},\quad p = \frac{A_\text{th}}{A},\quad f = \frac{A_\text{th,fuel}}{A_\text{th}},\quad \eta = \frac{\nu F_\text{th}}{A_\text{th,fuel}}.$$

Their product is νF/A, which is k∞ exactly when nothing leaks. Write `rate_factors(regions, volumes, phi, bounds, fuel, cut)`, `fuel` a boolean per ring.

### Step 2: The disadvantage factor

Thermal neutrons are born in the water and absorbed in the fuel, so the fuel sees fewer of them. The **disadvantage factor** is the ratio of the volume-averaged thermal fluxes:

$$\zeta = \frac{\bar\phi_\text{th,water}}{\bar\phi_\text{th,fuel}}.$$

Write `disadvantage_factor(phi, volumes, fuel, bounds, cut)`. In the classical f = Σ\_a,FV\_F/(Σ\_a,FV\_F + ζΣ\_a,MV\_M) it is the only thing that separates a heterogeneous cell from a smeared one.

### Step 3: Homogenise

A core simulator does not see rings. It wants, per group, one set of cross sections for the whole cell that gives the same reaction rates. Weight each region's data with its flux and volume; the scattering matrix with the flux of its source group, whose neutrons scatter:

$$\bar\Sigma_{x,g} = \frac{\sum_i V_i\,\phi_{i,g}\,\Sigma_{x,i,g}}{\sum_i V_i\,\phi_{i,g}},\qquad \bar\Sigma_s(g\to h) = \frac{\sum_i V_i\,\phi_{i,g}\,\Sigma_{s,i}(g\to h)}{\sum_i V_i\,\phi_{i,g}},\qquad \bar\phi_g = \frac{\sum_i V_i\phi_{i,g}}{\sum_i V_i}.$$

Write `homogenize(regions, volumes, phi)` for total, absorption, ν-fission, scattering and the transport correction.

<div class="figure">
<svg viewBox="0 0 600 210" width="600" height="210" role="img" aria-label="The heterogeneous cell smeared into one homogeneous region, then collapsed to two groups">
<defs><marker id="homog-ink" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--ink)"/></marker><marker id="homog-acc" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--accent)"/></marker><marker id="homog-mut" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--muted)"/></marker></defs>
<circle cx="80" cy="90" r="62" fill="var(--water)" stroke="var(--ink)" stroke-width="1.2"/>
<circle cx="80" cy="90" r="35.72" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1.2"/>
<circle cx="80" cy="90" r="20.63" fill="none" stroke="var(--muted)" stroke-width="0.8"/>
<circle cx="80" cy="90" r="29.17" fill="none" stroke="var(--muted)" stroke-width="0.8"/>
<circle cx="80" cy="90" r="46.17" fill="none" stroke="var(--muted)" stroke-width="0.8"/>
<circle cx="80" cy="90" r="54.66" fill="none" stroke="var(--muted)" stroke-width="0.8"/>
<circle cx="80" cy="90" r="62" fill="none" stroke="var(--ink)" stroke-width="1.6"/>
<line x1="158" y1="90" x2="222" y2="90" stroke="var(--ink)" stroke-width="1.6" marker-end="url(#homog-ink)"/>
<text x="190" y="78" text-anchor="middle" class="lbl" font-size="11">flux ×</text>
<text x="190" y="112" text-anchor="middle" class="lbl" font-size="11">volume</text>
<rect x="240" y="28" width="124" height="124" fill="var(--mix)" stroke="var(--ink)" stroke-width="1.2"/>
<line x1="382" y1="90" x2="446" y2="90" stroke="var(--ink)" stroke-width="1.6" marker-end="url(#homog-ink)"/>
<text x="414" y="78" text-anchor="middle" class="lbl" font-size="11">collapse</text>
<rect x="464" y="28" width="124" height="124" fill="var(--mix)" stroke="var(--ink)" stroke-width="1.2"/>
<text x="80" y="178" text-anchor="middle" class="lbl" font-size="12">6 rings (W–S cell)</text>
<text x="80" y="194" text-anchor="middle" class="lbl" font-size="12">38 groups</text>
<text x="302" y="178" text-anchor="middle" class="lbl" font-size="12">one region</text>
<text x="302" y="194" text-anchor="middle" class="lbl" font-size="12">38 groups</text>
<text x="526" y="178" text-anchor="middle" class="lbl" font-size="12">one region</text>
<text x="526" y="194" text-anchor="middle" class="lbl" font-size="12">2 groups</text>
<rect x="252" y="111.12" width="2.2" height="28.88" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="254.6" y="107.05" width="2.2" height="32.95" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="257.2" y="102.35" width="2.2" height="37.65" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="259.8" y="97.28" width="2.2" height="42.72" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="262.4" y="92.2" width="2.2" height="47.8" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="265" y="87.55" width="2.2" height="52.45" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="267.6" y="83.79" width="2.2" height="56.21" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="270.2" y="81.35" width="2.2" height="58.65" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="272.8" y="80.5" width="2.2" height="59.5" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="275.4" y="81.35" width="2.2" height="58.65" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="278" y="83.79" width="2.2" height="56.21" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="280.6" y="87.55" width="2.2" height="52.45" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="283.2" y="92.2" width="2.2" height="47.8" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="285.8" y="97.28" width="2.2" height="42.72" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="288.4" y="102.35" width="2.2" height="37.65" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="291" y="107.05" width="2.2" height="32.95" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="293.6" y="111.12" width="2.2" height="28.88" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="296.2" y="114.46" width="2.2" height="25.54" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="298.8" y="117.04" width="2.2" height="22.96" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="301.4" y="118.95" width="2.2" height="21.05" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="304" y="120.28" width="2.2" height="19.72" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="306.6" y="121.17" width="2.2" height="18.83" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="309.2" y="121.73" width="2.2" height="18.27" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="311.8" y="122.07" width="2.2" height="17.93" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="314.4" y="122.27" width="2.2" height="17.73" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="317" y="122.38" width="2.2" height="17.62" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="319.6" y="122.44" width="2.2" height="17.56" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="322.2" y="122.45" width="2.2" height="17.55" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="324.8" y="122.29" width="2.2" height="17.71" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="327.4" y="121.34" width="2.2" height="18.66" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="330" y="117.63" width="2.2" height="22.37" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="332.6" y="107.57" width="2.2" height="32.43" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="335.2" y="89.28" width="2.2" height="50.72" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="337.8" y="68.81" width="2.2" height="71.19" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="340.4" y="59.5" width="2.2" height="80.5" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="343" y="68.81" width="2.2" height="71.19" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="345.6" y="89.28" width="2.2" height="50.72" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="348.2" y="107.57" width="2.2" height="32.43" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="490" y="87.5" width="32" height="52.5" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
<rect x="530" y="108.5" width="32" height="31.5" fill="var(--muted)" stroke="none" stroke-width="1.2"/>
</svg>
<p class="cap">Homogenisation: the rings of fuel and water of the Wigner–Seitz cylinder are smeared into one region, each cross section weighted with its ring's flux and volume, so every reaction rate of the cell is kept. Collapsing the 38 groups to two with the cell's spectrum keeps them again. Both steps give back the same k∞.</p>
</div>

### Step 4: Collapse to two groups

Light-water core simulators use two groups, fast (above 0.625 eV) and thermal. Collapse with the cell's own spectrum, and take the diffusion coefficient from the transport-corrected total that the regions already carry as `total`:

$$\Sigma_{x,G} = \frac{\sum_{g\in G}\bar\Sigma_{x,g}\,\bar\phi_g}{\sum_{g\in G}\bar\phi_g},\quad \Sigma_s(G\to H) = \frac{\sum_{g\in G}\sum_{h\in H}\bar\Sigma_s(g\to h)\,\bar\phi_g}{\sum_{g\in G}\bar\phi_g},\quad \chi_G = \sum_{g\in G}\chi_g,\quad D_G = \frac{1}{3\,\Sigma_{\text{tr},G}}.$$

Write `collapse(cell, bounds, chi, cut)`, returning total, absorption, nu\_fission, scatter (2 × 2), chi, D and phi.

### Step 5: k from two groups

Write `two_group_k(c)`: solve (diag Σ\_t − Σ\_sᵀ)φ = χ and return k = νΣ\_f·φ. With flux-volume weights every reaction rate is kept, so two groups give back the 38-group k∞ exactly.

### What you should see

Your factors multiply to **k∞ = 1.4041**. Day 24 compares them factor by factor with a Monte Carlo reference. The disadvantage factor is **1.122** (ENDF 1.110). Two-group constants: thermal Σ\_a = 0.100 cm⁻¹, fast-to-thermal removal 0.0197 cm⁻¹, D = 1.10 / 0.30 cm. With the free-atom μ̄ = 2/3 the thermal D would be 0.49 cm. Why does that not change k∞?
