# Day 21: Homogenise and collapse

## Factors as rates

The four-factor formula was invented to estimate k before there were computers, and each factor was a model. With a transport solution, the factors are simple ratios of reaction rates. The definitions are a convention: where the thermal cut is, and whether fast fission counts in ε. Day 1 used a different split: its ε counted the fission above 1 MeV, and its p counted only the capture in U-238. So only the products εp and fη of Day 1 compare with today's. For our cell, ε = 1.272, p = 0.635, f = 0.941 and η = 1.850.

## The disadvantage factor

The lower thermal flux in the fuel was one of the first heterogeneity effects to be computed: first with diffusion theory in the Wigner–Seitz cell, then by Amouyal, Benoist and Horowitz (1957) with transport corrections in the fuel. The collision probabilities of Days 19 and 20 give it directly. In our cell ζ = 1.122 (1.110 with ENDF data), so the thermal flux in the fuel is 11 % lower than in the water. A homogeneous mixture has ζ = 1, so it gives a larger f than the real cell.

## Flux-volume weighting

Homogenisation keeps every reaction rate of the cell in every group. It does not keep the currents through the cell surface in a core, because the homogenised cell has a flat flux inside it. In an infinite lattice there are no net currents, so this makes no difference here. In a core, the remaining error is corrected by discontinuity factors, one per face and group (Smith's equivalence theory, which is not the same as the equivalence theory of Days 14–17). A 2D lattice code computes these factors too. For our cell, the two-group constants include a thermal Σ\_a of 0.100 cm⁻¹ and a scattering from the fast to the thermal group of 0.0197 cm⁻¹.

<!-- schematic:homogenisation -->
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
<!-- /schematic -->

## The diffusion coefficient

Fick's law J = −D∇φ holds where the angular flux is nearly isotropic, and the P₁ equations give D = 1/(3Σ\_tr). Which Σ\_tr to use, and whether to average Σ\_tr or 1/Σ\_tr over the groups, is a choice. The choice matters most for hydrogen. Our cell gives D = 1.09 cm in the fast group and 0.30 cm in the thermal group (1.15 and 0.32 cm with ENDF data). At thermal energies, hydrogen bound in water scatters almost isotropically in the laboratory system. The free-atom value μ̄ = 2/3 would make Σ\_tr too small and D too large: 0.49 cm instead of 0.30 cm in our thermal group. In an infinite lattice there are no net currents, so k∞ does not depend on D. Day 23 computes D from the current itself.
