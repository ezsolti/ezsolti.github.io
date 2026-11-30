# Day 1: A reactor in 15 minutes

## One generation of neutrons

Start with one generation of fission neutrons in an infinite lattice. A few of them cause a fast fission in U-238; this is ε. The others slow down in the water. On the way, a fraction p escapes capture in the resonances of U-238. Of the neutrons that reach thermal energies, a fraction f is absorbed in the fuel. Each of these absorptions gives η new fission neutrons. The product of the four factors is k∞. Each factor answers one physical question, which is why the formula is still a good way to understand the result of a lattice calculation.

<!-- schematic:cycle -->
<div class="figure">
<svg viewBox="0 0 680 390" width="680" height="390" role="img" aria-label="One neutron generation and the four factors, drawn over the cross sections of the calendar's evaluation">
<defs><marker id="cycle-ink" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--ink)"/></marker><marker id="cycle-acc" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--accent)"/></marker><marker id="cycle-mut" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--muted)"/></marker></defs>
<polygon points="398.36,330 398.36,329.99 399.8,329.99 401.24,329.99 402.69,329.99 404.13,329.99 405.58,329.99 407.02,329.99 408.47,329.99 409.91,329.99 411.36,329.99 412.8,329.99 414.24,329.98 415.69,329.98 417.13,329.98 418.58,329.98 420.02,329.98 421.47,329.97 422.91,329.97 424.35,329.97 425.8,329.97 427.24,329.96 428.69,329.96 430.13,329.96 431.58,329.95 433.02,329.95 434.46,329.94 435.91,329.94 437.35,329.93 438.8,329.92 440.24,329.92 441.69,329.91 443.13,329.9 444.57,329.89 446.02,329.88 447.46,329.87 448.91,329.85 450.35,329.84 451.8,329.82 453.24,329.8 454.68,329.79 456.13,329.76 457.57,329.74 459.02,329.72 460.46,329.69 461.91,329.66 463.35,329.63 464.79,329.59 466.24,329.55 467.68,329.51 469.13,329.46 470.57,329.41 472.02,329.35 473.46,329.28 474.9,329.22 476.35,329.14 477.79,329.06 479.24,328.97 480.68,328.87 482.13,328.76 483.57,328.64 485.01,328.51 486.46,328.36 487.9,328.2 489.35,328.03 490.79,327.84 492.24,327.64 493.68,327.41 495.12,327.17 496.57,326.9 498.01,326.6 499.46,326.28 500.9,325.93 502.35,325.55 503.79,325.13 505.23,324.67 506.68,324.18 508.12,323.64 509.57,323.04 511.01,322.4 512.46,321.7 513.9,320.94 515.34,320.11 516.79,319.22 518.23,318.24 519.68,317.18 521.12,316.04 522.57,314.8 524.01,313.45 525.45,312 526.9,310.44 528.34,308.75 529.79,306.94 531.23,304.98 532.68,302.89 534.12,300.64 535.56,298.23 537.01,295.67 538.45,292.93 539.9,290.02 541.34,286.93 542.79,283.66 544.23,280.21 545.67,276.58 547.12,272.78 548.56,268.8 550.01,264.66 551.45,260.38 552.9,255.96 554.34,251.44 555.79,246.82 557.23,242.16 558.67,237.47 560.12,232.81 561.56,228.23 563.01,223.77 564.45,219.49 565.9,215.48 567.34,211.78 568.78,208.48 570.23,205.66 571.67,203.39 573.12,201.75 574.56,200.81 576.01,200.64 577.45,201.3 578.89,202.83 580.34,205.26 581.78,208.61 583.23,212.86 584.67,217.98 586.12,223.91 587.56,230.56 589,237.82 590.45,245.56 591.89,253.63 593.34,261.87 594.78,270.1 596.23,278.15 597.67,285.86 599.11,293.09 600.56,299.72 602,305.67 603.45,310.87 604.89,315.31 606.34,318.99 607.78,321.97 609.22,324.31 610.67,326.09 612.11,327.4 613.56,328.33 615,328.97 616.45,329.39 617.89,329.65 619.33,329.81 620.78,329.9 622.22,329.95 623.67,329.98 625.11,329.99 626.56,330 628,330 628,330" fill="var(--mix)" stroke="var(--muted)" stroke-width="1"/>
<polyline points="78,54.82 187.49,87.72 199.5,90.43 209.48,90.61 218.99,96.96 230.56,100.93 234.54,101.63 237.01,101.25 238.56,99.79 241.14,94.76 242,96.1 244.04,102.37 246.05,104.99 248.98,106.67 252.99,107.97 253.52,107.8 254.62,105.86 256.03,108.84 259.49,110.05 261.98,110.33 263,109.8 264.77,104.44 266,109.07 266.5,109.62 267.94,99.99 269.53,112.06 270.89,113.37 273.63,114.33 274.02,114.11 274.79,110.24 275.51,114.49 276.02,115.07 278,115.62 279.46,115.6 280.03,114.93 281.19,95.01 282,113.88 282.5,115.95 284.04,116.84 286.01,116.03 287.06,112.78 288.55,76.1 289.48,107.59 290.53,116.59 291.45,118.52 292.52,119.47 293.99,119.85 294.49,119.05 295.13,102.55 295.69,116.48 296.54,81.27 297.49,119.25 298.01,120.92 298.96,121.91 303.47,123.3 304.54,123.13 305.48,121.76 306.01,117.98 306.82,74.71 307.52,117.08 308,122.19 308.5,123.85 309.49,125.08 312.98,126.73 331.11,129.68 372.76,137.54 386.64,141.01 398.39,144.79 428.03,149.38 451.79,154.57 480.62,158.01 505.14,161.78 558.53,164.7 574.6,164.02 595.85,166.16 610.1,161.38 628,157.03" fill="none" stroke="var(--accent)" stroke-width="1"/>
<polyline points="78,130.84 180.53,161.85 222.01,173.44 236.43,176.64 247.55,178.21 256.46,178.23 263.03,176.74 268.5,173.37 270.89,170.76 273,167.43 276.02,159.77 278.52,147.92 280.03,134.21 281,116.98 282.19,48.68 283.5,122.41 285.58,151.83 287.98,167.79 290.53,177.53 292.08,181.29 293.99,184.21 295.51,185.4 297.53,185.59 299.07,184.69 300.53,182.91 303.01,177.13 305,168.07 306.51,155.1 308,120.73 308.63,49.66 309.49,131.76 310.02,146.37 311.02,161.95 312.44,174.09 313.9,180.24 314.56,181.5 315.48,181.89 316.98,179.23 318.44,172.24 320.48,147.48 321,131.81 321.71,52.61 322.49,136.54 323.46,160.35 324.52,174.14 326.04,186.36 327.93,195.36 329.94,199.57 330.87,199.48 331.65,198.06 332.98,191.2 334.47,167.14 335.34,66.37 335.99,160.27 337.51,192.87 338.7,199.51 339.51,190.48 340.01,97.13 340.52,191.91 341.01,200.94 341.44,202.54 341.89,202.26 343,196.88 343.95,186.63 345.01,157.98 345.55,70.96 346,153.52 346.52,174.92 347.01,184.55 347.54,186.54 348.01,177.01 348.58,77.85 349,170.29 349.5,191.2 351.01,211.67 352.2,217.58 353.54,220.26 354.49,220.08 355.14,218.64 356.02,211.2 356.62,104.88 356.99,202.63 357.54,207.04 358.52,194.8 359.5,154.63 359.8,82.74 360,142.73 361.01,195.95 361.04,164.93 421.09,171.54 454.53,176.46 470.48,179.89 484.09,183.67 495.84,187.93 505.14,192.51 558.53,196.3 566.34,200 571.13,206.04 574.6,212.92 582.57,217.59 589.02,222.97 592.76,227.38 595.96,232.6 600.77,237.84 603.7,242.31 612.86,247.37 619.72,252.88 624.53,258.63 628,265" fill="none" stroke="var(--holly)" stroke-width="1"/>
<polyline points="78,330 505.14,330 505.72,290.64 507.06,273.76 508.39,266.29 510.26,259.88 512.66,254.44 515.87,249.44 522.54,242.61 531.62,236.68 543.63,231.4 558.53,226.78 559.92,205.96 562.59,193.1 566.34,184.5 570.06,180.31 574.6,176.47 595.65,175.45 599.7,170.98 603.7,167.5 628,167.5" fill="none" stroke="var(--gold)" stroke-width="1.4"/>
<polyline points="78,160.27 398.09,257.68 415.75,261.32 430.16,265.15 442.14,269.38 451.79,274.02 468.99,277.53 483.44,281.36 495.31,285.53 505.14,290.26 522.54,293.82 536.96,297.65 548.97,301.89 558.53,306.51 586.01,314.51 628,327.65" fill="none" stroke="var(--muted)" stroke-width="1.4"/>
<line x1="78" y1="330" x2="628" y2="330" stroke="var(--ink)" stroke-width="1"/>
<line x1="78" y1="330" x2="78" y2="22" stroke="var(--ink)" stroke-width="1"/>
<line x1="78" y1="330" x2="78" y2="334" stroke="var(--ink)" stroke-width="1"/>
<line x1="131.39" y1="330" x2="131.39" y2="334" stroke="var(--ink)" stroke-width="1"/>
<line x1="184.79" y1="330" x2="184.79" y2="334" stroke="var(--ink)" stroke-width="1"/>
<line x1="238.18" y1="330" x2="238.18" y2="334" stroke="var(--ink)" stroke-width="1"/>
<line x1="291.57" y1="330" x2="291.57" y2="334" stroke="var(--ink)" stroke-width="1"/>
<line x1="344.96" y1="330" x2="344.96" y2="334" stroke="var(--ink)" stroke-width="1"/>
<line x1="398.36" y1="330" x2="398.36" y2="334" stroke="var(--ink)" stroke-width="1"/>
<line x1="451.75" y1="330" x2="451.75" y2="334" stroke="var(--ink)" stroke-width="1"/>
<line x1="505.14" y1="330" x2="505.14" y2="334" stroke="var(--ink)" stroke-width="1"/>
<line x1="558.53" y1="330" x2="558.53" y2="334" stroke="var(--ink)" stroke-width="1"/>
<line x1="611.93" y1="330" x2="611.93" y2="334" stroke="var(--ink)" stroke-width="1"/>
<text x="78" y="347" text-anchor="middle" class="lbl" font-size="10">1 meV</text>
<text x="184.79" y="347" text-anchor="middle" class="lbl" font-size="10">0.1 eV</text>
<text x="291.57" y="347" text-anchor="middle" class="lbl" font-size="10">10 eV</text>
<text x="398.36" y="347" text-anchor="middle" class="lbl" font-size="10">1 keV</text>
<text x="505.14" y="347" text-anchor="middle" class="lbl" font-size="10">100 keV</text>
<text x="611.93" y="347" text-anchor="middle" class="lbl" font-size="10">10 MeV</text>
<text x="628" y="362" text-anchor="end" class="lbl" style="fill:var(--muted)" font-size="10">neutron energy (log)</text>
<line x1="74" y1="297.5" x2="78" y2="297.5" stroke="var(--ink)" stroke-width="1"/>
<text x="71" y="301.5" text-anchor="end" class="lbl" font-size="10">10<tspan baseline-shift="super" font-size="0.75em">-4</tspan></text>
<line x1="74" y1="232.5" x2="78" y2="232.5" stroke="var(--ink)" stroke-width="1"/>
<text x="71" y="236.5" text-anchor="end" class="lbl" font-size="10">10<tspan baseline-shift="super" font-size="0.75em">-2</tspan></text>
<line x1="74" y1="167.5" x2="78" y2="167.5" stroke="var(--ink)" stroke-width="1"/>
<text x="71" y="171.5" text-anchor="end" class="lbl" font-size="10">10<tspan baseline-shift="super" font-size="0.75em">0</tspan></text>
<line x1="74" y1="102.5" x2="78" y2="102.5" stroke="var(--ink)" stroke-width="1"/>
<text x="71" y="106.5" text-anchor="end" class="lbl" font-size="10">10<tspan baseline-shift="super" font-size="0.75em">2</tspan></text>
<line x1="74" y1="37.51" x2="78" y2="37.51" stroke="var(--ink)" stroke-width="1"/>
<text x="71" y="41.51" text-anchor="end" class="lbl" font-size="10">10<tspan baseline-shift="super" font-size="0.75em">4</tspan></text>
<text x="71" y="16" text-anchor="end" class="lbl" style="fill:var(--muted)" font-size="10">σ (b)</text>
<path d="M574.61,304 Q549.91,274 525.21,304" fill="none" stroke="var(--ink)" stroke-width="1.3" marker-end="url(#cycle-ink)"/>
<path d="M521.21,304 Q496.52,274 471.82,304" fill="none" stroke="var(--ink)" stroke-width="1.3" marker-end="url(#cycle-ink)"/>
<path d="M467.82,304 Q443.13,274 418.43,304" fill="none" stroke="var(--ink)" stroke-width="1.3" marker-end="url(#cycle-ink)"/>
<path d="M414.43,304 Q389.73,274 365.04,304" fill="none" stroke="var(--ink)" stroke-width="1.3" marker-end="url(#cycle-ink)"/>
<path d="M361.04,304 Q336.34,274 311.64,304" fill="none" stroke="var(--ink)" stroke-width="1.3" marker-end="url(#cycle-ink)"/>
<path d="M307.64,304 Q282.95,274 258.25,304" fill="none" stroke="var(--ink)" stroke-width="1.3" marker-end="url(#cycle-ink)"/>
<path d="M254.25,304 Q229.55,274 204.86,304" fill="none" stroke="var(--ink)" stroke-width="1.3" marker-end="url(#cycle-ink)"/>
<path d="M200.86,304 Q180.86,274 160.87,304" fill="none" stroke="var(--ink)" stroke-width="1.3" marker-end="url(#cycle-ink)"/>
<text x="370.44" y="274" text-anchor="middle" class="lbl" font-size="11">slowing down: scattering, in jumps</text>
<line x1="156.87" y1="304" x2="156.87" y2="40" stroke="var(--ink)" stroke-width="1.6" marker-end="url(#cycle-ink)"/>
<line x1="156.87" y1="40" x2="574.61" y2="40" stroke="var(--ink)" stroke-width="1.6" marker-end="url(#cycle-ink)"/>
<line x1="574.61" y1="40" x2="574.61" y2="302" stroke="var(--ink)" stroke-width="1.6" marker-end="url(#cycle-ink)"/>
<text x="365.74" y="34" text-anchor="middle" class="lbl" font-size="11">η: new fission neutrons per thermal absorption in the fuel</text>
<rect x="511.36" y="148.5" width="102.8" height="38" fill="var(--bg)" stroke="var(--gold)" stroke-width="1.2" rx="5"/>
<text x="562.76" y="165.5" text-anchor="middle" class="lbl" style="fill:var(--gold)">ε</text>
<text x="562.76" y="180.5" text-anchor="middle" class="lbl" style="fill:var(--gold)">fast fission</text>
<rect x="263.22" y="213.5" width="139.8" height="38" fill="var(--bg)" stroke="var(--holly)" stroke-width="1.2" rx="5"/>
<text x="333.12" y="230.5" text-anchor="middle" class="lbl" style="fill:var(--holly)">p</text>
<text x="333.12" y="245.5" text-anchor="middle" class="lbl" style="fill:var(--holly)">resonance capture</text>
<rect x="79.57" y="141" width="154.6" height="53" fill="var(--bg)" stroke="var(--accent)" stroke-width="1.2" rx="5"/>
<text x="156.87" y="158" text-anchor="middle" class="lbl" style="fill:var(--accent)">f</text>
<text x="156.87" y="173" text-anchor="middle" class="lbl" style="fill:var(--accent)">thermal absorption:</text>
<text x="156.87" y="188" text-anchor="middle" class="lbl" style="fill:var(--accent)">fuel or elsewhere</text>
<line x1="10" y1="378" x2="28" y2="378" stroke="var(--accent)" stroke-width="2"/>
<text x="34" y="382" text-anchor="start" class="lbl" font-size="11">U-235 fission</text>
<line x1="138.9" y1="378" x2="156.9" y2="378" stroke="var(--holly)" stroke-width="2"/>
<text x="162.9" y="382" text-anchor="start" class="lbl" font-size="11">U-238 capture</text>
<line x1="267.8" y1="378" x2="285.8" y2="378" stroke="var(--gold)" stroke-width="2"/>
<text x="291.8" y="382" text-anchor="start" class="lbl" font-size="11">U-238 fission</text>
<line x1="396.7" y1="378" x2="414.7" y2="378" stroke="var(--muted)" stroke-width="2"/>
<text x="420.7" y="382" text-anchor="start" class="lbl" font-size="11">H-1 capture</text>
<rect x="511" y="373" width="18" height="10" fill="var(--mix)" stroke="var(--muted)" stroke-width="1"/>
<text x="535" y="382" text-anchor="start" class="lbl" font-size="11">fission spectrum</text>
</svg>
<p class="cap">One generation on the cross sections of our evaluation (fuel at 900 K, water at 580 K). Fission neutrons are born fast (shaded: the fission spectrum). A few cause fast fission in U-238 (ε). The rest slow down in the water, and some are captured in U-238's resonances on the way (p). At thermal energies they are absorbed in the fuel or elsewhere (f). Each absorption in the fuel gives η new fast neutrons.</p>
</div>
<!-- /schematic -->

## The Wigner–Seitz cell

In an infinite lattice every pin has the same surroundings. So one cell with a reflecting boundary describes the whole lattice. Wigner and Seitz replaced the square cell with a circle of the same area. The ratio of water to fuel stays exactly the same, and the problem becomes one-dimensional. The cost is that the shadowing between neighbouring pins, the Dancoff effect, comes out too small. We meet this on Day 16.

## Collision probability in a rod

For a convex body, the mean chord length is l̄ = 4V/S, which is 2r for a long cylinder. Wigner's rational approximation is P = Σl̄/(1 + Σl̄). It is correct in both limits: P ≈ Σl̄ in a thin rod, and P → 1 in a thick one. In between, the error can reach about 20 %. Day 14 compares it with the exact result for a cylinder.

## Resonance escape

While the neutrons slow down, the number of neutrons per second that pass a given lethargy u is called the slowing-down density q. If the absorption is weak, q = ξΣ\_sφ. In each small lethargy step du, absorption removes Σ\_aφ du neutrons. So

$$\frac{dq}{du} = -\Sigma_a\varphi = -\frac{\Sigma_a}{\xi\Sigma_s}\,q\quad\Rightarrow\quad p = \exp\left(-\int\frac{\Sigma_a}{\xi\Sigma_s}\,du\right).$$

In a cell the absorption happens in the fuel and the slowing down in the water. Each is weighted by its volume, and the capture integral of the fuel becomes N₈V\_F I.

I is the **effective** resonance integral. It is much smaller than the value for a very dilute absorber, because the pin shields itself: inside a strong resonance the flux in the fuel drops sharply. Here I comes from Hellstrand's measurements on UO₂ rods: I = 4.45 + 26.6√(S/M) b, with S/M = 2/(rρ) cm²/g. From Day 2 on we calculate it ourselves.

## What is still rough

Every thermal cross section is a 2200 m/s value, so there is no thermal spectrum, and the flux is the same in the fuel and in the water. The fast group has one value per reaction. ε ignores fast neutrons that come from neighbouring pins (Day 16). ε counts only fissions above 1 MeV, and p only captures in U-238. U-235 also fissions and absorbs neutrons between thermal energies and 1 MeV, and the textbook formula leaves these neutrons out. From Day 18 on we count them. I comes from a fit to measurements on single rods at room temperature. Later days replace each of these.
