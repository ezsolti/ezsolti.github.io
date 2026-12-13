# Day 14: Escape probability

## Two regions, one balance

Split the cell into fuel (F) and moderator (M), and assume that the flux is constant in space inside each region. Above the thermal range, the moderator flux is 1/E. The collisions in the fuel have sources in both regions:

$$V_F\Sigma_F\varphi_F = (1 - P_{FM})\,V_F\,\frac{q_F}{E} + P_{MF}\,V_M\Sigma_M\,\frac{1}{E}.$$

Here P\_FM is the probability that a neutron born in F has its next collision in M, and P\_MF is the same probability from M to F. Collision probabilities obey **reciprocity**, V\_MΣ\_M P\_MF = V\_FΣ\_F P\_FM. The reason is that a flight from F to M follows the same straight line as a flight from M to F in the opposite direction, with the same attenuation along it. Putting V\_FΣ\_F P\_FM in place of V\_MΣ\_M P\_MF in the balance removes Σ\_M and V\_M. For an isolated rod in an infinite moderator, every neutron that leaves the fuel has its next collision in the moderator, so P\_FM is the escape probability P of the rod. It depends only on the shape of the rod and on Σ\_F.

<!-- schematic:escape -->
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
<p class="cap">Left: a neutron born in the rod either collides in it or escapes on its first flight, along chords of mean length ℓ̄ = 4V/S. Right: the transfers between fuel (F) and moderator (M) follow the same straight lines in both directions. This is reciprocity.</p>
</div>
<!-- /schematic -->

P is evaluated with the IR total σ\*, not with the full total cross section. This is part of the IR assumption. In a wide resonance, a neutron scattered by U-238 loses almost no energy, so the fraction 1 − λ of the U-238 scattering is not counted as a collision. After such a scattering, the neutron can still escape from the rod.

## Chords

For a neutron born uniformly and isotropically in a convex body, Dirac's chord method (Dirac, 1943; explained in Bell and Glasstone, Nuclear Reactor Theory, 1970) averages 1 − e^(−Σℓ) over the lengths ℓ of all chords through the body. This gives

$$P = \frac{1 - T}{\Sigma\bar\ell},$$

with T the probability that a neutron entering through the surface (with a cosine distribution of directions) crosses the body without a collision. For an infinite cylinder, the integral over the polar angle is a Bickley–Naylor function:

$$\mathrm{Ki}_3(x) = \int_0^{\pi/2}\cos^2\theta\;e^{-x/\cos\theta}\,d\theta,\qquad T = \frac{4}{\pi}\int_0^{\pi/2}\cos t\;\mathrm{Ki}_3(2\Sigma r\cos t)\,dt.$$

`cylinder_escape` evaluates both integrals with 48-point Gauss–Legendre quadrature. It agrees with a Monte Carlo simulation of 400 000 neutrons. Ki₃ is used again on Day 19.

## Wigner's rational approximation

With P = P\_W in the flux of Step 3, the rod flux has the same form as the flux in a homogeneous mixture with a larger background:

$$\varphi_F = \frac{\lambda\sigma_p + \sigma_b + \sigma_e}{E\,(\sigma_a + \lambda\sigma_s + \sigma_b + \sigma_e)},\qquad \sigma_e = \frac{1}{N_r\bar\ell}.$$

So the Bondarenko tables, which are made for homogeneous mixtures, can be used for the rod. This is **equivalence theory**: a heterogeneous rod is equivalent to a homogeneous mixture with σ₀ = σ\_b + σ\_e. For this reason, lattice codes prefer escape probabilities in a rational form. For a cylinder, Wigner's formula underestimates the escape probability by up to 18 % around Σℓ̄ = 2. Our rod is in this range in the wings of the U-238 resonances. With λ = 0.2, the captures between 200 and 3 eV are 17.41 b with Wigner's formula and 18.53 b with the exact escape probability. Bell's factor and Carlvik's two-term formula (Day 15) reduce this error and keep the rational form.
