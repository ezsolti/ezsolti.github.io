Yesterday Wigner's 1/(1 + Σl̄) turned out up to 18 % low for our rod. The exact escape probability fixed that at a price: the flux in the rod is no longer that of a homogeneous mixture, so Day 5's tables cannot be used for it. Today we get both, an accurate escape probability that still keeps the rod equivalent to homogeneous mixtures. Carlvik's trick is a second rational term.

### Step 1: Rational escape probabilities

Write the escape probability as a sum of Wigner-like terms, with x = Σ\_t l̄:

$$P(x) = \sum_n \frac{\beta_n\,\alpha_n}{x + \alpha_n},\qquad \sum_n\beta_n = 1,\qquad \sum_n\beta_n\alpha_n = 1.$$

The first condition gives P(0) = 1, the second the black limit 1/x. Wigner is one term, α = β = 1. Carlvik's two terms for a cylinder:

$$\alpha = (2,\ 3),\qquad \beta = (2,\ -1),\qquad P_\text{C}(x) = \frac{4}{x+2} - \frac{3}{x+3}.$$

Write `rational_escape(sigma_t, lbar, alphas, betas)` for any number of terms and arrays of Σ\_t, and compare with `cylinder_escape`.

### Step 2: Why one term is not enough

Bell's fix keeps one term but scales it, P = a/(x + a). Solving for the Bell factor that a given P needs:

$$a = \frac{x\,P}{1 - P}.$$

Write `bell_factor(x, p)` and feed it the exact cylinder. If one term could be exact, a would be constant. Is it?

### Step 3: Equivalence

Put a rational P into Day 14's rod flux. Each term contributes a homogeneous IR flux with its own background:

$$\varphi(E) = \sum_n \beta_n\,\varphi_\text{IR}(E;\ \sigma_{0,n}),\qquad \sigma_{0,n} = \sigma_b + \frac{\alpha_n}{N_r\bar l}.$$

Write `equivalent_flux(energy, xs, N_r, sigma_b, lam, sigma_p, lbar, alphas, betas)` with Day 12's `ir_flux`. The check compares it with Day 14's `rod_flux` for the same rational P: the same thing computed the other way.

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
<p class="cap">Equivalence: with a rational escape probability the flux in the rod is that of homogeneous mixtures, each with a larger background σ<sub>e</sub> = 1/(N l̄) times α. Wigner needs one, with α = 1; Carlvik's two terms are mixtures with α = 2 and 3, added with β = 2 and −1. Each can be read from Day 5's tables.</p>
</div>

### What you should see

Wigner is up to 18 % low, Carlvik within 3.4 %. The Bell factor the cylinder needs runs from about 1.5 for a thin rod through 1.37 at x = 2 to 1 for a black one. Our rod's two backgrounds are about 117 b and 171 b, each one lookup in a Bondarenko table (Day 17).

In the resonance groups Carlvik's captures are within about 1 % of the exact escape. The k-meter uses your `equivalent_flux` between 200 and 3 eV: 18.61 b instead of 18.53 b, and **k∞ = 1.3227**, 69 pcm below Day 14. Carlvik is worst near x = 12; why does that hardly show in the captures?
