# Day 13: Unresolved resonances

## Why "unresolved"

A resonance is resolved when a measurement can separate it from its neighbours. This needs an energy resolution better than the spacing. The resolution of time-of-flight measurements gets worse with energy, and the spacing does not. For U-238 the limit was a few hundred eV around 1960, and it is 20 keV today. Above it, an evaluation gives average parameters: D; Γ\_γ, which is nearly the same for every level because gamma decay goes through many channels; and S\_ℓ = ⟨Γ\_n^ℓ⟩/D. ENDF stores exactly these (LRU = 2). Ours are rounded from JENDL-3.3.

## Statistics of levels

A compound nucleus a few MeV above its ground state is a chaotic quantum system. Its levels behave like the eigenvalues of a large random matrix. Levels with the same spin and parity repel each other, so small spacings are rare: this is Wigner's law. A width is the square of one Gaussian amplitude, so it follows chi-squared with one degree of freedom: this is Porter–Thomas. Both were found in the 1950s, from the first resolved resonances of heavy nuclei.

## Ladders and probability tables

The classical route (Dresner, Nordheim, around 1960) averages the shielded resonance integral of one level analytically over the Porter–Thomas distribution. Ours (Levitt 1972, NJOY's PURR) samples ladders and keeps the distribution of σ as a probability table. In this way Doppler broadening and overlapping levels need no extra work, and one table can be used at any σ₀. Monte Carlo codes sample the tables directly; deterministic codes turn them into shielded group cross sections.

<div class="figure">
<svg viewBox="0 0 600 310" width="600" height="310" role="img" aria-label="Three sampled resonance ladders, the total cross section they make, and its probability table">
<defs><marker id="urr-ink" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--ink)"/></marker><marker id="urr-acc" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--accent)"/></marker><marker id="urr-mut" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--muted)"/></marker></defs>
<text x="102" y="34" text-anchor="end" class="lbl" font-size="11">s, J = ½</text>
<line x1="110" y1="40" x2="440" y2="40" stroke="var(--muted)" stroke-width="0.6"/>
<line x1="120.18" y1="40" x2="120.18" y2="14" stroke="var(--ink)" stroke-width="1.6"/>
<line x1="142.9" y1="40" x2="142.9" y2="14.19" stroke="var(--ink)" stroke-width="1.6"/>
<line x1="166.33" y1="40" x2="166.33" y2="25.28" stroke="var(--ink)" stroke-width="1.6"/>
<line x1="223.23" y1="40" x2="223.23" y2="20" stroke="var(--ink)" stroke-width="1.6"/>
<line x1="259.04" y1="40" x2="259.04" y2="34.83" stroke="var(--ink)" stroke-width="1.6"/>
<line x1="289.51" y1="40" x2="289.51" y2="16.03" stroke="var(--ink)" stroke-width="1.6"/>
<line x1="336" y1="40" x2="336" y2="23.01" stroke="var(--ink)" stroke-width="1.6"/>
<line x1="342.7" y1="40" x2="342.7" y2="31.12" stroke="var(--ink)" stroke-width="1.6"/>
<line x1="384.99" y1="40" x2="384.99" y2="30.3" stroke="var(--ink)" stroke-width="1.6"/>
<line x1="411.12" y1="40" x2="411.12" y2="19.69" stroke="var(--ink)" stroke-width="1.6"/>
<line x1="422.9" y1="40" x2="422.9" y2="18.9" stroke="var(--ink)" stroke-width="1.6"/>
<text x="102" y="68" text-anchor="end" class="lbl" font-size="11">p, J = ½</text>
<line x1="110" y1="74" x2="440" y2="74" stroke="var(--muted)" stroke-width="0.6"/>
<line x1="149.34" y1="74" x2="149.34" y2="69.82" stroke="var(--accent)" stroke-width="1.6"/>
<line x1="182.52" y1="74" x2="182.52" y2="69.32" stroke="var(--accent)" stroke-width="1.6"/>
<line x1="215.47" y1="74" x2="215.47" y2="68.75" stroke="var(--accent)" stroke-width="1.6"/>
<line x1="290" y1="74" x2="290" y2="69.76" stroke="var(--accent)" stroke-width="1.6"/>
<line x1="322.81" y1="74" x2="322.81" y2="69.82" stroke="var(--accent)" stroke-width="1.6"/>
<line x1="334.12" y1="74" x2="334.12" y2="69.99" stroke="var(--accent)" stroke-width="1.6"/>
<line x1="344.76" y1="74" x2="344.76" y2="69.9" stroke="var(--accent)" stroke-width="1.6"/>
<line x1="381.07" y1="74" x2="381.07" y2="67.46" stroke="var(--accent)" stroke-width="1.6"/>
<line x1="424.91" y1="74" x2="424.91" y2="67.93" stroke="var(--accent)" stroke-width="1.6"/>
<text x="102" y="102" text-anchor="end" class="lbl" font-size="11">p, J = 3⁄2</text>
<line x1="110" y1="108" x2="440" y2="108" stroke="var(--muted)" stroke-width="0.6"/>
<line x1="110.16" y1="108" x2="110.16" y2="103.63" stroke="var(--muted)" stroke-width="1.6"/>
<line x1="117.99" y1="108" x2="117.99" y2="103.66" stroke="var(--muted)" stroke-width="1.6"/>
<line x1="132.89" y1="108" x2="132.89" y2="102.63" stroke="var(--muted)" stroke-width="1.6"/>
<line x1="143.21" y1="108" x2="143.21" y2="103.17" stroke="var(--muted)" stroke-width="1.6"/>
<line x1="162.71" y1="108" x2="162.71" y2="103.23" stroke="var(--muted)" stroke-width="1.6"/>
<line x1="171.48" y1="108" x2="171.48" y2="103.98" stroke="var(--muted)" stroke-width="1.6"/>
<line x1="190.33" y1="108" x2="190.33" y2="103.71" stroke="var(--muted)" stroke-width="1.6"/>
<line x1="213.18" y1="108" x2="213.18" y2="103.97" stroke="var(--muted)" stroke-width="1.6"/>
<line x1="247.92" y1="108" x2="247.92" y2="103.44" stroke="var(--muted)" stroke-width="1.6"/>
<line x1="261.55" y1="108" x2="261.55" y2="103.47" stroke="var(--muted)" stroke-width="1.6"/>
<line x1="272.62" y1="108" x2="272.62" y2="103.92" stroke="var(--muted)" stroke-width="1.6"/>
<line x1="290.34" y1="108" x2="290.34" y2="103.08" stroke="var(--muted)" stroke-width="1.6"/>
<line x1="309.93" y1="108" x2="309.93" y2="103.4" stroke="var(--muted)" stroke-width="1.6"/>
<line x1="340.49" y1="108" x2="340.49" y2="103.93" stroke="var(--muted)" stroke-width="1.6"/>
<line x1="358.4" y1="108" x2="358.4" y2="103.74" stroke="var(--muted)" stroke-width="1.6"/>
<line x1="372.9" y1="108" x2="372.9" y2="103.85" stroke="var(--muted)" stroke-width="1.6"/>
<line x1="384.24" y1="108" x2="384.24" y2="103.69" stroke="var(--muted)" stroke-width="1.6"/>
<line x1="405.93" y1="108" x2="405.93" y2="103.48" stroke="var(--muted)" stroke-width="1.6"/>
<line x1="425.16" y1="108" x2="425.16" y2="103.75" stroke="var(--muted)" stroke-width="1.6"/>
<line x1="430.36" y1="108" x2="430.36" y2="102.5" stroke="var(--muted)" stroke-width="1.6"/>
<text x="446" y="40" text-anchor="start" class="lbl" font-size="11">levels:</text>
<text x="446" y="54" text-anchor="start" class="lbl" font-size="11">Wigner spacings,</text>
<text x="446" y="68" text-anchor="start" class="lbl" font-size="11">Porter–Thomas</text>
<text x="446" y="82" text-anchor="start" class="lbl" font-size="11">widths</text>
<polyline points="110,273.96 110.47,273.72 110.95,273.5 111.42,273.27 111.89,272.97 112.36,272.56 112.84,271.99 113.31,271.24 113.78,270.24 114.26,268.88 114.73,266.94 115.2,263.92 115.68,258.93 116.15,250.81 116.62,238.89 117.09,223.92 117.57,207.77 118.04,192.34 118.51,178.98 118.99,168.48 119.46,161.29 119.93,157.61 120.4,157.54 120.88,161.09 121.35,168.16 121.82,178.55 122.3,191.82 122.77,207.2 123.24,223.36 123.72,238.38 124.19,250.36 124.66,258.51 125.13,263.49 125.61,266.47 126.08,268.36 126.55,269.66 127.03,270.61 127.5,271.34 127.97,271.9 128.44,272.31 128.92,272.59 129.39,272.67 129.86,272.48 130.34,271.9 130.81,270.87 131.28,269.45 131.75,267.88 132.23,266.53 132.7,265.75 133.17,265.73 133.65,266.44 134.12,267.61 134.59,268.87 135.07,269.86 135.54,270.35 136.01,270.29 136.48,269.72 136.96,268.64 137.43,266.91 137.9,264.1 138.38,259.34 138.85,251.49 139.32,239.83 139.79,225.07 140.27,209.06 140.74,193.7 141.21,180.36 141.69,169.84 142.16,162.56 142.63,158.76 143.11,158.53 143.58,161.87 144.05,168.71 144.52,178.84 145,191.86 145.47,207.04 145.94,223.1 146.42,238.18 146.89,250.37 147.36,258.77 147.83,263.93 148.31,267 148.78,268.95 149.25,270.3 149.73,271.3 150.2,272.1 150.67,272.74 151.15,273.27 151.62,273.72 152.09,274.09 152.56,274.4 153.04,274.66 153.51,274.89 153.98,275.09 154.46,275.26 154.93,275.4 155.4,275.53 155.87,275.64 156.35,275.73 156.82,275.81 157.29,275.88 157.77,275.93 158.24,275.96 158.71,275.95 159.19,275.9 159.66,275.74 160.13,275.45 160.6,274.95 161.08,274.19 161.55,273.02 162.02,271.09 162.5,267.64 162.97,261.6 163.44,252.41 163.91,240.84 164.39,228.7 164.86,217.76 165.33,209.21 165.81,203.73 166.28,201.62 166.75,203.02 167.22,207.85 167.7,215.88 168.17,226.57 168.64,238.94 169.12,251.37 169.59,261.89 170.06,269.14 170.54,273.2 171.01,275.12 171.48,275.96 171.95,276.34 172.43,276.54 172.9,276.66 173.37,276.75 173.85,276.82 174.32,276.88 174.79,276.93 175.26,276.97 175.74,277.01 176.21,277.04 176.68,277.06 177.16,277.09 177.63,277.11 178.1,277.12 178.58,277.13 179.05,277.11 179.52,277.07 179.99,276.98 180.47,276.83 180.94,276.63 181.41,276.41 181.89,276.23 182.36,276.13 182.83,276.16 183.3,276.3 183.78,276.52 184.25,276.76 184.72,276.96 185.2,277.11 185.67,277.2 186.14,277.25 186.62,277.27 187.09,277.27 187.56,277.25 188.03,277.21 188.51,277.14 188.98,277.06 189.45,276.99 189.93,276.93 190.4,276.92 190.87,276.95 191.34,277.02 191.82,277.1 192.29,277.18 192.76,277.24 193.24,277.28 193.71,277.31 194.18,277.32 194.66,277.33 195.13,277.33 195.6,277.33 196.07,277.33 196.55,277.33 197.02,277.32 197.49,277.32 197.97,277.32 198.44,277.32 198.91,277.32 199.38,277.31 199.86,277.31 200.33,277.3 200.8,277.3 201.28,277.3 201.75,277.29 202.22,277.28 202.7,277.28 203.17,277.27 203.64,277.26 204.11,277.25 204.59,277.24 205.06,277.23 205.53,277.22 206.01,277.21 206.48,277.19 206.95,277.18 207.42,277.16 207.9,277.14 208.37,277.12 208.84,277.1 209.32,277.07 209.79,277.04 210.26,277 210.73,276.96 211.21,276.89 211.68,276.78 212.15,276.6 212.63,276.3 213.1,275.83 213.57,275.17 214.05,274.39 214.52,273.59 214.99,272.96 215.46,272.61 215.94,272.61 216.41,272.86 216.88,273.19 217.36,273.36 217.83,273.08 218.3,271.89 218.77,269.02 219.25,263.28 219.72,253.73 220.19,240.72 220.67,226.03 221.14,211.69 221.61,199.17 222.09,189.36 222.56,182.72 223.03,179.48 223.5,179.72 223.98,183.44 224.45,190.54 224.92,200.76 225.4,213.59 225.87,228.09 226.34,242.68 226.81,255.31 227.29,264.37 227.76,269.77 228.23,272.59 228.71,274.03 229.18,274.81 229.65,275.31 230.13,275.65 230.6,275.91 231.07,276.12 231.54,276.28 232.02,276.42 232.49,276.54 232.96,276.63 233.44,276.71 233.91,276.79 234.38,276.85 234.85,276.9 235.33,276.95 235.8,276.99 236.27,277.03 236.75,277.06 237.22,277.09 237.69,277.11 238.17,277.14 238.64,277.16 239.11,277.18 239.58,277.19 240.06,277.21 240.53,277.22 241,277.24 241.48,277.25 241.95,277.26 242.42,277.27 242.89,277.28 243.37,277.28 243.84,277.27 244.31,277.25 244.79,277.19 245.26,277.07 245.73,276.89 246.2,276.63 246.68,276.35 247.15,276.08 247.62,275.92 248.1,275.9 248.57,276.04 249.04,276.29 249.52,276.58 249.99,276.85 250.46,277.06 250.93,277.2 251.41,277.28 251.88,277.32 252.35,277.34 252.83,277.34 253.3,277.35 253.77,277.34 254.24,277.34 254.72,277.32 255.19,277.27 255.66,277.16 256.14,276.96 256.61,276.62 257.08,276.14 257.56,275.53 258.03,274.9 258.5,274.37 258.97,274.06 259.45,274.01 259.92,274.19 260.39,274.51 260.87,274.88 261.34,275.25 261.81,275.61 262.28,275.96 262.76,276.3 263.23,276.61 263.7,276.85 264.18,277.02 264.65,277.13 265.12,277.18 265.6,277.2 266.07,277.21 266.54,277.2 267.01,277.19 267.49,277.18 267.96,277.16 268.43,277.14 268.91,277.13 269.38,277.11 269.85,277.08 270.32,277.06 270.8,277.03 271.27,277 271.74,276.97 272.22,276.93 272.69,276.9 273.16,276.86 273.64,276.83 274.11,276.79 274.58,276.75 275.05,276.7 275.53,276.64 276,276.58 276.47,276.51 276.95,276.43 277.42,276.34 277.89,276.24 278.36,276.12 278.84,275.99 279.31,275.83 279.78,275.65 280.26,275.45 280.73,275.2 281.2,274.91 281.67,274.55 282.15,274.11 282.62,273.56 283.09,272.84 283.57,271.83 284.04,270.27 284.51,267.66 284.99,263.08 285.46,255.4 285.93,244.11 286.4,230.02 286.88,214.9 287.35,200.5 287.82,188.04 288.3,178.23 288.77,171.46 289.24,167.91 289.71,167.68 290.19,170.78 290.66,177.12 291.13,186.53 291.61,198.65 292.08,212.83 292.55,227.94 293.03,242.3 293.5,254.06 293.97,262.24 294.44,267.19 294.92,270.01 295.39,271.67 295.86,272.73 296.34,273.48 296.81,274.05 297.28,274.5 297.75,274.86 298.23,275.16 298.7,275.42 299.17,275.63 299.65,275.81 300.12,275.96 300.59,276.1 301.07,276.22 301.54,276.32 302.01,276.41 302.48,276.5 302.96,276.57 303.43,276.63 303.9,276.69 304.38,276.74 304.85,276.79 305.32,276.83 305.79,276.85 306.27,276.85 306.74,276.81 307.21,276.71 307.69,276.54 308.16,276.29 308.63,276 309.11,275.73 309.58,275.56 310.05,275.53 310.52,275.67 311,275.94 311.47,276.26 311.94,276.57 312.42,276.83 312.89,277 313.36,277.11 313.83,277.17 314.31,277.2 314.78,277.22 315.25,277.23 315.73,277.23 316.2,277.24 316.67,277.24 317.14,277.25 317.62,277.25 318.09,277.25 318.56,277.25 319.04,277.25 319.51,277.24 319.98,277.24 320.46,277.23 320.93,277.21 321.4,277.19 321.87,277.17 322.35,277.15 322.82,277.14 323.29,277.13 323.77,277.13 324.24,277.12 324.71,277.12 325.18,277.1 325.66,277.08 326.13,277.06 326.6,277.02 327.08,276.97 327.55,276.92 328.02,276.85 328.5,276.76 328.97,276.65 329.44,276.5 329.91,276.27 330.39,275.89 330.86,275.13 331.33,273.53 331.81,270.22 332.28,264.12 332.75,254.7 333.22,242.71 333.7,229.83 334.17,217.75 334.64,207.65 335.12,200.22 335.59,195.81 336.06,194.59 336.54,196.62 337.01,201.81 337.48,209.94 337.95,220.58 338.43,232.85 338.9,245.22 339.37,255.39 339.85,261.1 340.32,261.73 340.79,258.68 341.26,254.11 341.74,249.77 342.21,246.76 342.68,245.68 343.16,246.73 343.63,249.8 344.1,254.47 344.58,260.03 345.05,265.54 345.52,270.17 345.99,273.44 346.47,275.4 346.94,276.41 347.41,276.89 347.89,277.09 348.36,277.18 348.83,277.23 349.3,277.26 349.78,277.29 350.25,277.31 350.72,277.32 351.2,277.34 351.67,277.35 352.14,277.36 352.62,277.37 353.09,277.38 353.56,277.38 354.03,277.39 354.51,277.39 354.98,277.39 355.45,277.37 355.93,277.35 356.4,277.31 356.87,277.26 357.34,277.2 357.82,277.16 358.29,277.14 358.76,277.15 359.24,277.19 359.71,277.25 360.18,277.31 360.65,277.36 361.13,277.4 361.6,277.42 362.07,277.44 362.55,277.45 363.02,277.45 363.49,277.45 363.97,277.45 364.44,277.46 364.91,277.46 365.38,277.46 365.86,277.46 366.33,277.46 366.8,277.46 367.28,277.46 367.75,277.46 368.22,277.45 368.69,277.45 369.17,277.45 369.64,277.44 370.11,277.44 370.59,277.42 371.06,277.41 371.53,277.39 372.01,277.37 372.48,277.35 372.95,277.35 373.42,277.35 373.9,277.36 374.37,277.38 374.84,277.39 375.32,277.39 375.79,277.38 376.26,277.34 376.73,277.23 377.21,276.99 377.68,276.49 378.15,275.59 378.63,274.19 379.1,272.29 379.57,270.08 380.05,267.89 380.52,266.04 380.99,264.68 381.46,263.56 381.94,262.09 382.41,259.54 382.88,255.57 383.36,250.64 383.83,245.75 384.3,241.94 384.77,239.96 385.25,240.19 385.72,242.69 386.19,247.2 386.67,253.17 387.14,259.74 387.61,265.87 388.09,270.71 388.56,273.93 389.03,275.74 389.5,276.61 389.98,276.99 390.45,277.14 390.92,277.19 391.4,277.21 391.87,277.21 392.34,277.21 392.81,277.2 393.29,277.19 393.76,277.18 394.23,277.16 394.71,277.15 395.18,277.13 395.65,277.11 396.12,277.08 396.6,277.06 397.07,277.03 397.54,277 398.02,276.96 398.49,276.92 398.96,276.88 399.44,276.82 399.91,276.77 400.38,276.7 400.85,276.62 401.33,276.53 401.8,276.42 402.27,276.27 402.75,276.07 403.22,275.81 403.69,275.46 404.16,275.01 404.64,274.46 405.11,273.75 405.58,272.78 406.06,271.19 406.53,268.23 407,262.83 407.48,254.1 407.95,242.3 408.42,228.85 408.89,215.51 409.37,203.63 409.84,194.07 410.31,187.27 410.79,183.49 411.26,182.83 411.73,185.3 412.2,190.84 412.68,199.26 413.15,210.22 413.62,223.04 414.1,236.59 414.57,249.24 415.04,259.3 415.52,265.93 415.99,269.55 416.46,271.19 416.93,271.65 417.41,271.24 417.88,269.75 418.35,266.49 418.83,260.42 419.3,250.93 419.77,238.56 420.24,224.88 420.72,211.58 421.19,199.91 421.66,190.61 422.14,184.09 422.61,180.57 423.08,180.12 423.56,182.75 424.03,188.36 424.5,196.76 424.97,207.58 425.45,220.19 425.92,233.57 426.39,246.27 426.87,256.71 427.34,263.9 427.81,267.86 428.28,269.38 428.76,269.43 429.23,268.81 429.7,268.13 430.18,267.82 430.65,268.11 431.12,269.03 431.59,270.43 432.07,272.02 432.54,273.54 433.01,274.77 433.49,275.65 433.96,276.2 434.43,276.52 434.91,276.7 435.38,276.81 435.85,276.88 436.32,276.93 436.8,276.97 437.27,277 437.74,277.02 438.22,277.02 438.69,276.99 439.16,276.92 439.63,276.8" fill="none" stroke="var(--ink)" stroke-width="1"/>
<line x1="110" y1="285" x2="440" y2="285" stroke="var(--ink)" stroke-width="1"/>
<line x1="110" y1="285" x2="110" y2="289" stroke="var(--ink)" stroke-width="1"/>
<text x="110" y="302" text-anchor="middle" class="lbl" font-size="11">1000 eV</text>
<line x1="275" y1="285" x2="275" y2="289" stroke="var(--ink)" stroke-width="1"/>
<text x="275" y="302" text-anchor="middle" class="lbl" font-size="11">1100 eV</text>
<line x1="440" y1="285" x2="440" y2="289" stroke="var(--ink)" stroke-width="1"/>
<text x="440" y="302" text-anchor="middle" class="lbl" font-size="11">1200 eV</text>
<text x="102" y="158" text-anchor="end" class="lbl">σ<tspan baseline-shift="sub" font-size="0.75em">t</tspan></text>
<text x="102" y="285" text-anchor="end" class="lbl" style="fill:var(--muted)" font-size="10">(log)</text>
<line x1="490" y1="285" x2="490" y2="150" stroke="var(--ink)" stroke-width="1"/>
<rect x="490" y="274.78" width="90" height="3" fill="var(--accent)" stroke="none" stroke-width="1.2"/>
<rect x="490" y="267.28" width="12.28" height="3" fill="var(--accent)" stroke="none" stroke-width="1.2"/>
<rect x="490" y="261.03" width="4.27" height="3" fill="var(--accent)" stroke="none" stroke-width="1.2"/>
<rect x="490" y="254.79" width="3.31" height="3" fill="var(--accent)" stroke="none" stroke-width="1.2"/>
<rect x="490" y="249.36" width="2.37" height="3" fill="var(--accent)" stroke="none" stroke-width="1.2"/>
<rect x="490" y="242.89" width="2.63" height="3" fill="var(--accent)" stroke="none" stroke-width="1.2"/>
<rect x="490" y="237.68" width="2.19" height="3" fill="var(--accent)" stroke="none" stroke-width="1.2"/>
<rect x="490" y="229.99" width="0.75" height="3" fill="var(--accent)" stroke="none" stroke-width="1.2"/>
<rect x="490" y="225.1" width="1.8" height="3" fill="var(--accent)" stroke="none" stroke-width="1.2"/>
<rect x="490" y="219.28" width="1.37" height="3" fill="var(--accent)" stroke="none" stroke-width="1.2"/>
<rect x="490" y="212.19" width="1.36" height="3" fill="var(--accent)" stroke="none" stroke-width="1.2"/>
<rect x="490" y="206.81" width="2" height="3" fill="var(--accent)" stroke="none" stroke-width="1.2"/>
<rect x="490" y="200.19" width="1.76" height="3" fill="var(--accent)" stroke="none" stroke-width="1.2"/>
<rect x="490" y="194.94" width="1.71" height="3" fill="var(--accent)" stroke="none" stroke-width="1.2"/>
<rect x="490" y="188.94" width="1.77" height="3" fill="var(--accent)" stroke="none" stroke-width="1.2"/>
<rect x="490" y="182.72" width="1.68" height="3" fill="var(--accent)" stroke="none" stroke-width="1.2"/>
<rect x="490" y="177.67" width="2" height="3" fill="var(--accent)" stroke="none" stroke-width="1.2"/>
<rect x="490" y="169.16" width="0.6" height="3" fill="var(--accent)" stroke="none" stroke-width="1.2"/>
<rect x="490" y="166.7" width="1.02" height="3" fill="var(--accent)" stroke="none" stroke-width="1.2"/>
<rect x="490" y="158.35" width="1.69" height="3" fill="var(--accent)" stroke="none" stroke-width="1.2"/>
<text x="530" y="302" text-anchor="middle" class="lbl" font-size="11">probability</text>
<line x1="448" y1="217.5" x2="482" y2="217.5" stroke="var(--muted)" stroke-width="1.2" marker-end="url(#urr-mut)"/>
</svg>
<p class="cap">One sampled ladder of U-238 between 1000 and 1200 eV: three spin sequences, their total cross section at 900 K, and its 20-band probability table. The table does not keep the energies of the resonances; shielding only needs how often σ<sub>t</sub> is large.</p>
</div>

Twenty bands reproduce the shielded capture of the pointwise ladder to a fraction of a percent. The statistical error is that of the sample: another seed moves k∞ by about 50 pcm.

## p-waves

At low energy the p-wave widths are small, v₁ ≈ (ka)², so their capture is about gΓ\_n, and it grows with energy. There are also three times as many p-wave levels as s-wave levels. Above about 10 keV, p-waves give most of U-238's capture: at 30–100 keV, s-waves alone give 0.07 b instead of 0.28 b.

## The shielded elastic cross section

The same bands give the shielded elastic cross section, 14–16 b, which the library uses from Day 18. At 30–100 keV it is too high: 14.3 b, against 12.4 b in ENDF. Our ladders add the line shape of each level to a constant σ\_p = 4πa², and leave out the interference between potential and resonance scattering. Scaling those groups to ENDF changes k by less than 0.1 pcm. In the 200–450 eV group, as an example, the dilute capture is 6.8 b and the shielded capture 2.0 b. The tables use 500 s-wave spacings per group, all three sequences, at 900 K.

## What changes

Only U-238's capture between 200 eV and 100 keV. Above 100 keV the levels overlap so much that the smooth table is fine. Below 200 eV the resolved levels stay. Day 17's equivalence will shield these tables with the same two terms as every other group.
