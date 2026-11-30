# Start here

In this calendar we compute k∞ of an infinite lattice of low-enriched UO₂ pins in water, starting from a few dozen resonance parameters. Day 1 gets a first number from the textbook four-factor formula. Every later day replaces one crude ingredient of that number with a higher-fidelity one, and the k-meter (the "View k-meter" button in the header) shows what the replacement is worth.

Each day you write one or two functions. The 'Run' button checks them against a reference and draws the day's figures from them. Every day starts from the reference solution of the earlier days, so a skipped day never blocks the next one: `from advent.reference.day02 import slbw`. If you are in a hurry, you can also load the solution and run it.

## The road from data to k∞

In the following 24 steps we explore how to perform lattice calculations in order to serve homogenized group constants to a full-core simulator. Full-core calculations are typically preceded by two steps: first the evaluated nuclear data (resonance parameters, smooth tables, scattering law) are processed into a **multigroup library**: cross sections averaged over energy groups (or point-wise cross sections for Monte Carlo codes), at the right temperature, and shielded for the absorber's own dilution. Then the **lattice calculation** uses that library to solve neutron transport at the level of a single pin or at the level of a fuel assembly. In this calendar we will mostly limit ourselves to a single pin.

<div class="figure" data-flow></div>

| Days | Stage | What you build |
| --- | --- | --- |
| 1 | A reactor in 15 minutes | number densities, the Wigner–Seitz cell, a four-factor k∞ from one-group data and educated guesses |
| 2–5 | From resonances to group data | cross sections from resonance parameters, Doppler broadening, group averages, Bondarenko tables |
| 6–11 | The spectrum: fission, slowing down and thermalization | the fission source; slowing down on nuclei at rest, then in a free gas; Wigner–Wilkins; hydrogen bound in water (Nelkin, Cadilhac) |
| 12–13 | Improved resonance handling | intermediate resonances (Goldstein–Cohen λ); U-238's unresolved resonances from four average parameters |
| 14–17 | The rod in its infinite lattice | escape probability, Carlvik's two terms, the Dancoff correction, Stamm'ler's equivalence |
| 18 | Group data for each region | group data per region, inelastic scattering, transport correction; from here on also on ENDF/B-VIII.0 |
| 19–20 | Transport in the cell | collision probabilities in rings, the white boundary, power iteration |
| 21–23 | What the cell tells a core code | two-group homogenisation, a 3×3 lattice with interface currents, B1 leakage |
| 24 | Checking against OpenMC | no code: three Monte Carlo references, libraries for OpenMC, which approximation costs what |

k∞ does not improve at every stage, and it should not be read alone. Day 24 compares the whole calendar with a Monte Carlo reference and shows why: Day 1 comes close only because two of its errors cancel.

## The cell

<div class="figure">
<svg viewBox="-150 -150 300 300" width="280" height="280" role="img" aria-label="Square pin cell with the equal-area Wigner–Seitz circle">
  <rect x="-100" y="-100" width="200" height="200" fill="var(--water)" stroke="var(--ink)" stroke-width="1.2"/>
  <circle r="112.8" fill="none" stroke="var(--accent)" stroke-width="1.2" stroke-dasharray="5 4"/>
  <circle r="65" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1.2"/>
  <line x1="0" y1="0" x2="65" y2="0" stroke="var(--ink)"/>
  <text x="32" y="-6" text-anchor="middle" class="lbl">r_fuel</text>
  <line x1="0" y1="0" x2="-79.8" y2="79.8" stroke="var(--accent)"/>
  <text x="-52" y="40" text-anchor="end" class="lbl acc">r_cell</text>
  <line x1="-100" y1="-118" x2="100" y2="-118" stroke="var(--ink)"/>
  <line x1="-100" y1="-123" x2="-100" y2="-113" stroke="var(--ink)"/>
  <line x1="100" y1="-123" x2="100" y2="-113" stroke="var(--ink)"/>
  <text x="0" y="-126" text-anchor="middle" class="lbl">pitch</text>
  <text x="0" y="30" text-anchor="middle" class="lbl">UO₂</text>
  <text x="80" y="88" text-anchor="middle" class="lbl">H₂O</text>
</svg>
</div>

One UO₂ pellet in an infinite square (or hexagonal) lattice, directly in water: no gap and no cladding, because the calendar's data has no zirconium. Every cell has the same neighbours, so one cell with a reflective boundary stands for the whole lattice. Most days replace the square by the circle of equal area, the Wigner–Seitz cell.

The cell is the dictionary `cell`. `default_cell(pitch=1.4)` returns a changed copy, and every result downstream follows it; nothing is tied to the default numbers.

<div data-table="cell"></div>

## The nuclear data

The whole physics input is a deliberately small evaluation of four nuclides: U-235, U-238, H-1 and O-16. Cross sections at any energy and temperature, group constants and the flux are all computed from it. ENDF/B-VIII.0 holds the same kinds of information, for thousands of levels instead of twenty.

<div class="figure">
<svg viewBox="0 0 704 430" width="704" height="430" role="img" aria-label="Energy map of the calendar's nuclear data: resolved resonances, smooth tables, unresolved parameters, the hydrogen scattering law, the fission spectrum and the groups">
<defs><marker id="datamap-ink" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--ink)"/></marker><marker id="datamap-acc" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--accent)"/></marker><marker id="datamap-mut" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--muted)"/></marker></defs>
<rect x="112" y="7" width="16" height="10" fill="var(--fuel)" stroke="var(--ink)" stroke-width="1.2" fill-opacity="0.55"/>
<text x="134" y="16" text-anchor="start" class="lbl">resolved levels (stick: peak σ)</text>
<rect x="412" y="7" width="16" height="10" fill="var(--mix)" stroke="var(--ink)" stroke-width="1.2"/><circle cx="420" cy="12" r="2.2" fill="var(--ink)"/>
<text x="434" y="16" text-anchor="start" class="lbl">smooth table (•: its rows)</text>
<rect x="112" y="24" width="16" height="10" fill="var(--water)" stroke="var(--ink)" stroke-width="1.2" fill-opacity="0.7"/>
<text x="134" y="33" text-anchor="start" class="lbl">σ<tspan baseline-shift="sub" font-size="0.75em">s</tspan> constant, 1/v capture</text>
<rect x="412" y="24" width="16" height="10" fill="none" stroke="var(--accent)" stroke-width="1.4" stroke-dasharray="4 3"/>
<text x="434" y="33" text-anchor="start" class="lbl">average parameters, sampled</text>
<path d="M115,46 l5,-5 l5,5 l-5,5 z" fill="var(--ink)" stroke="var(--ink)" stroke-width="0"/>
<text x="134" y="50" text-anchor="start" class="lbl">2200 m/s values (0.0253 eV)</text>
<path d="M412,47 V42 H428 V47" fill="none" stroke="var(--accent)" stroke-width="1.2"/>
<text x="434" y="50" text-anchor="start" class="lbl">scattering law</text>
<text x="102" y="94" text-anchor="end" class="lbl">U-235</text>
<text x="102" y="107" text-anchor="end" class="lbl" style="fill:var(--muted)" font-size="10">11 levels</text>
<rect x="112" y="80" width="300.7" height="30" fill="var(--fuel)" stroke="var(--ink)" stroke-width="0" fill-opacity="0.55"/>
<rect x="412.7" y="80" width="277.45" height="30" fill="var(--mix)" stroke="var(--ink)" stroke-width="0"/>
<circle cx="412.7" cy="95" r="2.2" fill="var(--ink)"/>
<circle cx="441" cy="95" r="2.2" fill="var(--ink)"/>
<circle cx="488" cy="95" r="2.2" fill="var(--ink)"/>
<circle cx="535" cy="95" r="2.2" fill="var(--ink)"/>
<circle cx="582" cy="95" r="2.2" fill="var(--ink)"/>
<circle cx="629" cy="95" r="2.2" fill="var(--ink)"/>
<circle cx="643.15" cy="95" r="2.2" fill="var(--ink)"/>
<circle cx="661.85" cy="95" r="2.2" fill="var(--ink)"/>
<circle cx="690.15" cy="95" r="2.2" fill="var(--ink)"/>
<line x1="321.73" y1="110" x2="321.73" y2="104.33" stroke="var(--ink)" stroke-width="1.3"/>
<line x1="349.67" y1="110" x2="349.67" y2="103.41" stroke="var(--ink)" stroke-width="1.3"/>
<line x1="361.5" y1="110" x2="361.5" y2="103.34" stroke="var(--ink)" stroke-width="1.3"/>
<line x1="370.42" y1="110" x2="370.42" y2="105.7" stroke="var(--ink)" stroke-width="1.3"/>
<line x1="373.2" y1="110" x2="373.2" y2="102.58" stroke="var(--ink)" stroke-width="1.3"/>
<line x1="379.23" y1="110" x2="379.23" y2="99.98" stroke="var(--ink)" stroke-width="1.3"/>
<line x1="384.86" y1="110" x2="384.86" y2="99.08" stroke="var(--ink)" stroke-width="1.3"/>
<line x1="391.34" y1="110" x2="391.34" y2="97.2" stroke="var(--ink)" stroke-width="1.3"/>
<line x1="397.13" y1="110" x2="397.13" y2="98.69" stroke="var(--ink)" stroke-width="1.3"/>
<line x1="398.37" y1="110" x2="398.37" y2="95.1" stroke="var(--ink)" stroke-width="1.3"/>
<line x1="407.42" y1="110" x2="407.42" y2="95.57" stroke="var(--ink)" stroke-width="1.3"/>
<path d="M271.95,74 l4,-4 l4,4 l-4,4 z" fill="var(--ink)" stroke="var(--ink)" stroke-width="0"/>
<line x1="112" y1="110" x2="690.15" y2="110" stroke="var(--muted)" stroke-width="0.8"/>
<text x="118" y="100" text-anchor="start" class="lbl" font-size="10">SLBW levels 0.29–19 eV, 1/v below</text>
<text x="102" y="152" text-anchor="end" class="lbl">U-238</text>
<text x="102" y="165" text-anchor="end" class="lbl" style="fill:var(--muted)" font-size="10">9 levels</text>
<rect x="112" y="138" width="343.15" height="30" fill="var(--fuel)" stroke="var(--ink)" stroke-width="0" fill-opacity="0.55"/>
<rect x="455.15" y="138" width="235" height="30" fill="var(--mix)" stroke="var(--ink)" stroke-width="0"/>
<circle cx="455.15" cy="153" r="2.2" fill="var(--ink)"/>
<circle cx="488" cy="153" r="2.2" fill="var(--ink)"/>
<circle cx="535" cy="153" r="2.2" fill="var(--ink)"/>
<circle cx="565.7" cy="153" r="2.2" fill="var(--ink)"/>
<circle cx="582" cy="153" r="2.2" fill="var(--ink)"/>
<circle cx="629" cy="153" r="2.2" fill="var(--ink)"/>
<circle cx="635.87" cy="153" r="2.2" fill="var(--ink)"/>
<circle cx="643.15" cy="153" r="2.2" fill="var(--ink)"/>
<circle cx="661.85" cy="153" r="2.2" fill="var(--ink)"/>
<circle cx="668.72" cy="153" r="2.2" fill="var(--ink)"/>
<circle cx="690.15" cy="153" r="2.2" fill="var(--ink)"/>
<line x1="385.75" y1="168" x2="385.75" y2="147.72" stroke="var(--ink)" stroke-width="1.3"/>
<line x1="409.02" y1="168" x2="409.02" y2="146.49" stroke="var(--ink)" stroke-width="1.3"/>
<line x1="420.53" y1="168" x2="420.53" y2="146.23" stroke="var(--ink)" stroke-width="1.3"/>
<line x1="432.53" y1="168" x2="432.53" y2="148.18" stroke="var(--ink)" stroke-width="1.3"/>
<line x1="436.64" y1="168" x2="436.64" y2="153.68" stroke="var(--ink)" stroke-width="1.3"/>
<line x1="441.52" y1="168" x2="441.52" y2="148.28" stroke="var(--ink)" stroke-width="1.3"/>
<line x1="444.19" y1="168" x2="444.19" y2="149.57" stroke="var(--ink)" stroke-width="1.3"/>
<line x1="451.26" y1="168" x2="451.26" y2="154.2" stroke="var(--ink)" stroke-width="1.3"/>
<line x1="454.06" y1="168" x2="454.06" y2="149.48" stroke="var(--ink)" stroke-width="1.3"/>
<path d="M271.95,132 l4,-4 l4,4 l-4,4 z" fill="var(--ink)" stroke="var(--ink)" stroke-width="0"/>
<line x1="112" y1="168" x2="690.15" y2="168" stroke="var(--muted)" stroke-width="0.8"/>
<text x="118" y="158" text-anchor="start" class="lbl" font-size="10">SLBW levels 6.7–190 eV, 1/v below</text>
<rect x="455.15" y="135" width="126.85" height="36" fill="none" stroke="var(--accent)" stroke-width="1.4" stroke-dasharray="4 3"/>
<text x="518.57" y="131" text-anchor="middle" class="lbl acc" font-size="10">D<tspan baseline-shift="sub" font-size="0.75em">0</tspan>, Γ<tspan baseline-shift="sub" font-size="0.75em">γ</tspan>, S<tspan baseline-shift="sub" font-size="0.75em">0</tspan>, S<tspan baseline-shift="sub" font-size="0.75em">1</tspan> (Day 13)</text>
<text x="102" y="210" text-anchor="end" class="lbl">H-1</text>
<text x="102" y="223" text-anchor="end" class="lbl" style="fill:var(--muted)" font-size="10">no resonances</text>
<rect x="112" y="196" width="376" height="30" fill="var(--water)" stroke="var(--ink)" stroke-width="0" fill-opacity="0.7"/>
<rect x="488" y="196" width="202.15" height="30" fill="var(--mix)" stroke="var(--ink)" stroke-width="0"/>
<circle cx="488" cy="211" r="2.2" fill="var(--ink)"/>
<circle cx="535" cy="211" r="2.2" fill="var(--ink)"/>
<circle cx="582" cy="211" r="2.2" fill="var(--ink)"/>
<circle cx="629" cy="211" r="2.2" fill="var(--ink)"/>
<circle cx="643.15" cy="211" r="2.2" fill="var(--ink)"/>
<circle cx="661.85" cy="211" r="2.2" fill="var(--ink)"/>
<circle cx="676" cy="211" r="2.2" fill="var(--ink)"/>
<circle cx="690.15" cy="211" r="2.2" fill="var(--ink)"/>
<path d="M271.95,190 l4,-4 l4,4 l-4,4 z" fill="var(--ink)" stroke="var(--ink)" stroke-width="0"/>
<line x1="112" y1="226" x2="690.15" y2="226" stroke="var(--muted)" stroke-width="0.8"/>
<path d="M112,192 V188 H375.3 V192" fill="none" stroke="var(--accent)" stroke-width="1.2"/>
<text x="243.65" y="185" text-anchor="middle" class="lbl acc" font-size="10">bound in water: Nelkin's law (Day 10)</text>
<text x="102" y="268" text-anchor="end" class="lbl">O-16</text>
<text x="102" y="281" text-anchor="end" class="lbl" style="fill:var(--muted)" font-size="10">no resonances</text>
<rect x="112" y="254" width="423" height="30" fill="var(--water)" stroke="var(--ink)" stroke-width="0" fill-opacity="0.7"/>
<rect x="535" y="254" width="155.15" height="30" fill="var(--mix)" stroke="var(--ink)" stroke-width="0"/>
<circle cx="535" cy="269" r="2.2" fill="var(--ink)"/>
<circle cx="582" cy="269" r="2.2" fill="var(--ink)"/>
<circle cx="629" cy="269" r="2.2" fill="var(--ink)"/>
<circle cx="643.15" cy="269" r="2.2" fill="var(--ink)"/>
<circle cx="661.85" cy="269" r="2.2" fill="var(--ink)"/>
<circle cx="690.15" cy="269" r="2.2" fill="var(--ink)"/>
<path d="M271.95,248 l4,-4 l4,4 l-4,4 z" fill="var(--ink)" stroke="var(--ink)" stroke-width="0"/>
<line x1="112" y1="284" x2="690.15" y2="284" stroke="var(--muted)" stroke-width="0.8"/>
<text x="118" y="274" text-anchor="start" class="lbl" font-size="10">σ<tspan baseline-shift="sub" font-size="0.75em">s</tspan> = 4πa², free gas</text>
<text x="102" y="324" text-anchor="end" class="lbl">fission χ</text>
<text x="102" y="337" text-anchor="end" class="lbl" style="fill:var(--muted)" font-size="10">Watt a, b</text>
<polyline points="488,336 489.7,336 491.4,336 493.1,336 494.79,336 496.49,336 498.19,336 499.89,336 501.59,336 503.29,336 504.99,336 506.69,336 508.38,335.99 510.08,335.99 511.78,335.99 513.48,335.99 515.18,335.99 516.88,335.99 518.58,335.99 520.28,335.99 521.97,335.99 523.67,335.98 525.37,335.98 527.07,335.98 528.77,335.98 530.47,335.97 532.17,335.97 533.87,335.97 535.56,335.96 537.26,335.96 538.96,335.95 540.66,335.95 542.36,335.94 544.06,335.93 545.76,335.92 547.46,335.91 549.15,335.9 550.85,335.89 552.55,335.87 554.25,335.85 555.95,335.84 557.65,335.81 559.35,335.79 561.05,335.76 562.74,335.73 564.44,335.7 566.14,335.66 567.84,335.61 569.54,335.56 571.24,335.5 572.94,335.44 574.64,335.37 576.33,335.29 578.03,335.2 579.73,335.09 581.43,334.98 583.13,334.85 584.83,334.7 586.53,334.54 588.22,334.36 589.92,334.15 591.62,333.92 593.32,333.67 595.02,333.38 596.72,333.07 598.42,332.72 600.12,332.33 601.81,331.9 603.51,331.42 605.21,330.89 606.91,330.32 608.61,329.68 610.31,328.99 612.01,328.24 613.71,327.42 615.4,326.54 617.1,325.6 618.8,324.59 620.5,323.52 622.2,322.4 623.9,321.22 625.6,320 627.3,318.76 628.99,317.5 630.69,316.25 632.39,315.03 634.09,313.87 635.79,312.8 637.49,311.85 639.19,311.06 640.89,310.46 642.58,310.1 644.28,310 645.98,310.2 647.68,310.71 649.38,311.55 651.08,312.72 652.78,314.19 654.48,315.93 656.17,317.9 657.87,320.02 659.57,322.22 661.27,324.43 662.97,326.55 664.67,328.52 666.37,330.28 668.06,331.79 669.76,333.02 671.46,333.98 673.16,334.7 674.86,335.21 676.56,335.54 678.26,335.75 679.96,335.88 681.65,335.94 683.35,335.97 685.05,335.99 686.75,336 688.45,336 690.15,336" fill="none" stroke="var(--accent)" stroke-width="1.6"/>
<line x1="112" y1="336" x2="690.15" y2="336" stroke="var(--muted)" stroke-width="0.8"/>
<text x="510.42" y="328" text-anchor="end" class="lbl" font-size="10">born at MeV: the Watt spectrum, ν(E) linear (Day 6)</text>
<text x="102" y="362" text-anchor="end" class="lbl">38 groups</text>
<line x1="690.15" y1="352" x2="690.15" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="676" y1="352" x2="676" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="661.85" y1="352" x2="661.85" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="647.7" y1="352" x2="647.7" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="635.87" y1="352" x2="635.87" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="629" y1="352" x2="629" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="614.85" y1="352" x2="614.85" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="600.7" y1="352" x2="600.7" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="582" y1="352" x2="582" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="557.42" y1="352" x2="557.42" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="535" y1="352" x2="535" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="510.42" y1="352" x2="510.42" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="488" y1="352" x2="488" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="471.7" y1="352" x2="471.7" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="455.15" y1="352" x2="455.15" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="444.72" y1="352" x2="444.72" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="438.85" y1="352" x2="438.85" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="433.72" y1="352" x2="433.72" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="426.85" y1="352" x2="426.85" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="414.8" y1="352" x2="414.8" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="402.28" y1="352" x2="402.28" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="392.95" y1="352" x2="392.95" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="379.85" y1="352" x2="379.85" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="375.3" y1="352" x2="375.3" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="369.42" y1="352" x2="369.42" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="362.14" y1="352" x2="362.14" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="352.36" y1="352" x2="352.36" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="347" y1="352" x2="347" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="337.41" y1="352" x2="337.41" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="328.3" y1="352" x2="328.3" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="322.42" y1="352" x2="322.42" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="314.15" y1="352" x2="314.15" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="306.87" y1="352" x2="306.87" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="300" y1="352" x2="300" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="292.72" y1="352" x2="292.72" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="285.85" y1="352" x2="285.85" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="275.42" y1="352" x2="275.42" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="261.28" y1="352" x2="261.28" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="112" y1="352" x2="112" y2="364" stroke="var(--ink)" stroke-width="1.0"/>
<text x="224.7" y="378" text-anchor="middle" class="lbl" style="fill:var(--muted)" font-size="10">thermal</text>
<text x="459.7" y="378" text-anchor="middle" class="lbl" style="fill:var(--muted)" font-size="10">resonances</text>
<text x="636.07" y="378" text-anchor="middle" class="lbl" style="fill:var(--muted)" font-size="10">fast</text>
<line x1="112" y1="394" x2="690.15" y2="394" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="112" y1="394" x2="112" y2="399" stroke="var(--ink)" stroke-width="1.0"/>
<text x="112" y="411" text-anchor="middle" class="lbl" font-size="10">10 µeV</text>
<line x1="159" y1="394" x2="159" y2="397" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="206" y1="394" x2="206" y2="399" stroke="var(--ink)" stroke-width="1.0"/>
<text x="206" y="411" text-anchor="middle" class="lbl" font-size="10">1 meV</text>
<line x1="253" y1="394" x2="253" y2="397" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="300" y1="394" x2="300" y2="399" stroke="var(--ink)" stroke-width="1.0"/>
<text x="300" y="411" text-anchor="middle" class="lbl" font-size="10">0.1 eV</text>
<line x1="347" y1="394" x2="347" y2="397" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="394" y1="394" x2="394" y2="399" stroke="var(--ink)" stroke-width="1.0"/>
<text x="394" y="411" text-anchor="middle" class="lbl" font-size="10">10 eV</text>
<line x1="441" y1="394" x2="441" y2="397" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="488" y1="394" x2="488" y2="399" stroke="var(--ink)" stroke-width="1.0"/>
<text x="488" y="411" text-anchor="middle" class="lbl" font-size="10">1 keV</text>
<line x1="535" y1="394" x2="535" y2="397" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="582" y1="394" x2="582" y2="399" stroke="var(--ink)" stroke-width="1.0"/>
<text x="582" y="411" text-anchor="middle" class="lbl" font-size="10">100 keV</text>
<line x1="629" y1="394" x2="629" y2="397" stroke="var(--ink)" stroke-width="1.0"/>
<line x1="676" y1="394" x2="676" y2="399" stroke="var(--ink)" stroke-width="1.0"/>
<text x="676" y="411" text-anchor="middle" class="lbl" font-size="10">10 MeV</text>
<text x="690.15" y="424" text-anchor="end" class="lbl" style="fill:var(--muted)" font-size="10">neutron energy (log)</text>
</svg>
<p class="cap">Everything the calendar's own evaluation holds, on one energy axis. Below its resonances each heavy nuclide has a 1/v background, fitted so that the 2200 m/s values come out; above them a smooth table of capture, fission, elastic and inelastic, linear in ln E. U-238's resonances do not stop at 190 eV, so between 200 eV and 100 keV the file also holds four average parameters to sample them from. Hydrogen and oxygen have no resonances; hydrogen gets a scattering law for its binding in water. The 38 groups are the calendar's own.</p>
</div>

Every number is rounded from a published source and typed in by hand: good enough to show every effect, not to design a reactor.

| Part | Covers | Source | First used |
| --- | --- | --- | --- |
| masses | all four | Atomic Mass Evaluation | Day 1 |
| 2200 m/s cross sections and ν | 0.0253 eV | Lamarsh, Appendix II | Day 1 |
| resolved resonances, SLBW | U-235: 11 levels, 0.29–19.3 eV; U-238: 9 levels, 6.67–189.6 eV | lowest ENDF/B levels, rounded | Day 2 |
| scattering radius a | all four | U: ENDF/B; H, O: from thermal σ\_s = 4πa² | Day 2 |
| 1/v background | below the resonances | fitted to give the 2200 m/s values | Day 2 |
| smooth table: capture, fission, elastic, inelastic | above 25 eV (U-235), 200 eV (U-238), 1 keV (H), 10 keV (O), to 20 MeV | rounded ENDF/B curves | Day 4 |
| 38 energy groups | 10 µeV–20 MeV | the calendar's own: each low U-238 resonance inside one wide group | Day 4 |
| Watt fission spectrum | all energies | thermal fission of U-235, ENDF/B-VI parameters | Day 6 |
| ν(E), linear | U-235, U-238 | rounded | Day 6 |
| scattering law of H in H₂O | thermal | Nelkin (1960): free molecule, one rotation, two vibrations | Day 10 |
| unresolved parameters D₀, Γ\_γ, S₀, S₁ | U-238, 200 eV–100 keV | JENDL-3.3 | Day 13 |
| mean scattering cosine μ̄(E) | U-235, U-238, O-16 above 1 keV | ENDF/B-VIII.0 | Day 18 |

What the file leaves out is just as instructive. U-235 has only 11 levels and no unresolved range, so its epithermal fission and capture are rough. For U-238's unresolved range the file holds a single value of each average parameter (D₀, Γ\_γ, S₀, S₁) for the whole 200 eV–100 keV, not the energy-dependent level spacings and widths that ENDF tabulates. There is no zirconium, so no cladding. There are no angular distributions beyond μ̄.

**The second data set.** From Day 18 on, the k-meter shows two numbers. The second runs your own functions on ENDF/B-VIII.0 group data: a SHEM-281 library made with FRENDY, shielded as on Day 17 and collapsed to our 38 groups. Where the two differ, the difference is the data, not the method.

<div data-table="global"></div>

Per nuclide, `data["nuclides"][name]` holds:

| Key | Content |
| --- | --- |
| `mass`, `awr` | atomic mass (u) and mass ratio to the neutron |
| `spin`, `ap` | target spin I and scattering radius a (10⁻¹² cm) |
| `resonances` | rows `[E0, J, Gn, Gg, Gf]`: energy, level spin, neutron, capture and fission widths (eV), SLBW |
| `resolved_range` | `[E_min, E_max]` (eV) where the resonances apply |
| `background` | smooth 1/v capture and fission (b at 0.0253 eV) added to the resonances |
| `thermal` | 2200 m/s `capture`, `fission`, `scatter` (b) and `nu` |
| `smooth_from`, `smooth` | above `smooth_from` (eV), rows `[E, capture, fission, elastic, inelastic]`, linear in ln E |
| `fast` | one group above `data["e_fast"]`: Watt-weighted `capture`, `fission`, `elastic`, `inelastic`, `total` (b) and `nu` |
| `nu` | U-235, U-238: `nu0`, `slope`, with ν(E) = ν₀ + slope·E |

<div data-table="nuclides"></div>
<p class="note" data-status></p>

`data["thermal_laws"]["H_in_H2O"]` (Day 10) is Nelkin's model of hydrogen in water: `translation` is the free-molecule weight 1/18, `oscillators` are rows `[energy (eV), weight]` for the hindered rotation (0.06 eV) and the two vibrations (0.205, 0.48 eV). The weights add up to 1.

**The energy groups.** From Day 4 on, cross sections are averaged over 38 groups. Group 0 is the fastest. The resonance groups 14–27 are wide on purpose, so that each low U-238 resonance sits inside one of them.

<details><summary>All groups</summary>
<div data-table="groups"></div>
</details>

## What your code box knows

| Name | What it is |
| --- | --- |
| `data` | the calendar's nuclear data (above), a plain dictionary |
| `cell` | the default cell |
| `plot(x, {"name": y, ...}, logx=False, logy=False, title=None)` | draws curves under the check list |

Everything else you import: `math`, `numpy` (from Day 2), and the modules below.

**Constants, `advent.data`**

| Name | Value |
| --- | --- |
| `AVOGADRO` | 0.6022140857, Avogadro's number × 10⁻²⁴, so ρN\_A/M is in atoms/(b·cm) |
| `K_BOLTZMANN` | 8.617333262 × 10⁻⁵ eV/K |
| `C_K` | 2.196771 × 10⁻³: wavenumber k = C\_K · A/(A+1) · √E in 10¹² cm⁻¹, so π/k² is in barns |
| `default_cell(**changes)` | a fresh copy of the default cell with your changes |

**Provided functions, `advent.helpers`.** Where a step would take more than 15 minutes, the calendar hands you the function.

| Function | Day | What it does |
| --- | --- | --- |
| `hellstrand_ri(cell)` | 1 | measured effective resonance integral of U-238 in a UO₂ rod (b) |
| `XI` | 1 | logarithmic energy decrement ξ per nuclide |
| `resonance_grid(nuc, e_min, e_max, temperature=0)` | 2 | energy grid that resolves every resonance |
| `linearize(f, energies, tol=1e-3, atol=1e-4)` | 2 | refines a grid by bisection until straight lines between its points follow f, as NJOY's RECONR does |
| `faddeeva(z)` | 3 | the Faddeeva function w(z) |
| `advent.pointwise.pointwise(nuc, E, T=0)` | 4 | every reaction of a nuclide at any energy: Days 2–3 below `smooth_from`, the smooth table above |
| `advent.pointwise.fine_grid(data, T=0)` | 4 | grid resolving all resonances, with every group boundary on it |
| `erf(x)`, `erfc(x)` | 8 | error function and its complement on arrays |
| `rk4(f, y0, x)` | 9 | Runge–Kutta integration of y′ = f(x, y) on a grid |
| `ive(m, x)` | 10 | modified Bessel functions I\_m(x)e⁻ˣ of integer order |
| `law_kernel(lines, w_t, T, A, sigma_bound)` | 10 | σ(E→E′) from a scattering law of lines plus a free translation |
| `group_transfer(kernel, bounds, weight, n_sub=16)` | 10 | group-to-group matrix of any kernel |
| `water_gh(y, law)` | 11 | Cadilhac's G(y), H(y) for water, fitted to Nelkin at 580 K |
| `tabulated(f)` | 11 | fast lookup-table copy of a smooth function, for ODE solvers |
| `slowing_down_exact(nuc, T, sigma0, bounds)` | 12 | exact slowing-down flux of one absorber in a background σ₀ |
| `ki3(x)` | 14 | the Bickley–Naylor function Ki₃(x) |
| `cylinder_escape(sigma_t, r)` | 14 | exact escape probability from an infinite cylinder |
| `lattice_dancoff(r, pitch, sigma_m, lattice="square")` | 16 | Dancoff correction of a square or hexagonal lattice of black rods (Carlvik's direct method) |
| `advent.library.micro_ours(evaporation)`, `micro_endf()` | 18 | micro group data per region and nuclide: our evaluation through Days 4–17, and ENDF/B-VIII.0 with the same shielding |
| `advent.library.chi_ours()`, `cell_geometry()`, `library_weight(E, T)` | 18 | fission spectrum in groups; number densities and areas; the library weight (Maxwellian, 1/E, fission) |
| `ki3_fast(x)` | 19 | Ki₃ from a table, for millions of calls |
| `annular_tracks(radii, n_per=8)` | 19 | chords through an annular cell: quadrature weights, rings crossed, lengths |
| `advent.library.wigner_seitz_radii(n_fuel, n_water)` | 19 | equal-area rings of the Wigner–Seitz cell |

<div data-playground></div>

## Checking against a real code

A number is only interesting if we know how far it is from the truth. Until Day 24 the k-meter shows only our own numbers. On Day 24 we compare them with OpenMC, a continuous-energy Monte Carlo code, in pcm and factor by factor.

From Day 18 on, the factors are counted as a Monte Carlo tally counts them: with a cut at 0.625 eV, over every nuclide.

$$\varepsilon = \frac{\text{all fission neutrons}}{\text{fission neutrons from below 0.625 eV}},\qquad p = \frac{\text{absorptions below 0.625 eV}}{\text{all absorptions}}$$

The two ways of counting put U-235's epithermal reactions in different factors. Days 1–17 use the textbook factors: ε counts only fast fission in U-238 (about 1.01), and p only the neutrons that escape capture in U-238's resonances (about 0.8). U-235's fissions and absorptions above 0.625 eV are not counted in either. From Day 18 the factors are counted with the cut. ε then includes every fission above 0.625 eV, U-235's too, and rises to about 1.28. p includes every absorption above the cut and falls to about 0.63. The physics is the same; only the bookkeeping changes. So ε and p alone cannot be compared across Days 17 and 18, but their product changes much less: εp is 0.78 on Day 1 and 0.80 on Day 18.
