# Day 15: Carlvik two-term

## Why rational

With a rational P, the flux in the rod is a β-weighted sum of homogeneous IR fluxes, one for each term. Two facts give this. First, Day 14's flux in the rod is linear in P, so a sum of terms in P gives a sum of fluxes. Second, each term has the form P\_n = e\_n/(σ\* + e\_n), where σ\* is the IR total cross section per U-238 atom (Σ\_t = N\_rσ\*) and e\_n = α\_nΣ\_e/N\_r is a constant. Put this P\_n into Day 14's flux, with s = λσ\_p + σ\_b for the source and Σβ\_n = 1:

$$\varphi = \frac{(1 - P)\,s + P\,\sigma^*}{E\,\sigma^*} = \sum_n\beta_n\,\frac{(1 - P_n)\,s + P_n\,\sigma^*}{E\,\sigma^*} = \sum_n\beta_n\,\frac{s + e_n}{E\,(\sigma^* + e_n)}.$$

Each term is the IR flux of a homogeneous mixture with the constant background σ\_b + e\_n. So the flux in the rod, its captures, and every group cross section built from it are β-weighted sums of values read from the tables. The same algebra works for any P if e may depend on energy: with e = σ\*P/(1 − P), the flux in the rod is (s + e)/(E(σ\* + e)). But the tables are made with a σ₀ that is constant across each resonance, so they can be used only when e is constant. In a rational P, every term has a constant e\_n. This is why lattice codes use a rational escape probability, even though the exact one is easy to compute.

<!-- schematic:carlvik -->
<div class="figure">
<svg viewBox="0 0 470 290" width="470" height="290" role="img" aria-label="The rod replaced by one or two homogeneous mixtures with larger backgrounds">
<defs><marker id="carl-ink" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--ink)"/></marker><marker id="carl-acc" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--accent)"/></marker><marker id="carl-mut" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--muted)"/></marker></defs>
<text x="10" y="34" text-anchor="start" class="lbl" font-size="13">Wigner</text>
<rect x="22" y="42" width="76" height="76" fill="var(--water)" stroke="var(--ink)" stroke-width="1.2"/>
<circle cx="60" cy="80" r="25" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1.2"/>
<line x1="108" y1="80" x2="136" y2="80" stroke="var(--ink)" stroke-width="1.4" marker-end="url(#carl-ink)"/>
<text x="150" y="85" text-anchor="start" class="lbl" font-size="14">1 ×</text>
<rect x="187" y="42" width="76" height="76" fill="var(--mix)" stroke="var(--ink)" stroke-width="1.2"/>
<text x="225" y="136" text-anchor="middle" class="lbl" font-size="11">σ<tspan baseline-shift="sub" font-size="0.75em">b</tspan> + σ<tspan baseline-shift="sub" font-size="0.75em">e</tspan></text>
<text x="10" y="174" text-anchor="start" class="lbl" font-size="13">Carlvik</text>
<rect x="22" y="182" width="76" height="76" fill="var(--water)" stroke="var(--ink)" stroke-width="1.2"/>
<circle cx="60" cy="220" r="25" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1.2"/>
<line x1="108" y1="220" x2="136" y2="220" stroke="var(--ink)" stroke-width="1.4" marker-end="url(#carl-ink)"/>
<text x="150" y="225" text-anchor="start" class="lbl" font-size="14">2 ×</text>
<rect x="187" y="182" width="76" height="76" fill="var(--mix)" stroke="var(--ink)" stroke-width="1.2"/>
<text x="225" y="276" text-anchor="middle" class="lbl" font-size="11">σ<tspan baseline-shift="sub" font-size="0.75em">b</tspan> + 2σ<tspan baseline-shift="sub" font-size="0.75em">e</tspan></text>
<text x="299" y="225" text-anchor="start" class="lbl" font-size="14">− 1 ×</text>
<rect x="354" y="182" width="76" height="76" fill="var(--mix)" stroke="var(--ink)" stroke-width="1.2"/>
<text x="392" y="276" text-anchor="middle" class="lbl" font-size="11">σ<tspan baseline-shift="sub" font-size="0.75em">b</tspan> + 3σ<tspan baseline-shift="sub" font-size="0.75em">e</tspan></text>
</svg>
<p class="cap">The rod replaced by one homogeneous mixture (Wigner, α = 1) or by two (Carlvik, α = 2 and 3, added with β = 2 and −1). Each has a larger background αΣ<sub>e</sub>/N<sub>r</sub>, and each is read from Day 5's tables.</p>
</div>
<!-- /schematic -->

## Carlvik's coefficients

Three conditions fix Carlvik's coefficients. Two are the limits of Step 2, Σβ\_n = 1 and Σβ\_nα\_n = 1. The third is the slope near the transparent limit. For a cylinder, the exact P starts as 1 − (2/3)Σ\_tℓ̄; Gibson (2016, Sec. 3.5.1) derives the 2/3 from the chord lengths of the cylinder. The rational form starts as 1 − Σ\_n(β\_n/α\_n)Σ\_tℓ̄, so Σβ\_n/α\_n = 2/3. Two terms have four coefficients, so one is still free, and β\_1 = 2 gives the whole numbers α = (2, 3).

The largest error of P\_C, 3.4 % higher than the exact solution, is near Σ\_tℓ̄ = 12, the value of our rod at the peaks of the U-238 resonances. Up to Σ\_tℓ̄ = 2 the error stays below 2.2 %. Near the peaks the rod is nearly black and its flux is small, so the captures change much less. In the resonance groups, Carlvik's captures are within about 1 % of those with the exact escape probability: 18.61 b instead of 18.53 b between 200 and 3 eV.

## Bell's factor

One term with α = a is Wigner's formula with Σ\_e replaced by aΣ\_e. Codes that use one term pick a constant a (typically between 1 and 1.5; Gibson, 2016, Sec. 3.4.1), fitted to the resonance integral, so that it is right on average for the most important resonances. For the cylinder, the a of Step 1 goes from 1.5 for a nearly transparent rod (from the slope 2/3 above), through 1.37 at Σ\_tℓ̄ = 2, to 1 for a black rod. Two terms are accurate for every Σ\_tℓ̄, without a fit.
