# Day 15: Carlvik two-term

## Why rational

Day 14's balance in the rod is linear in P. With s = λσ\_p + σ\_b, σ\* the IR total, x = N\_rσ\*l̄, e\_n = α\_n/(N\_r l̄), and 1 − P = Σβ\_n x/(x + α\_n) (which needs Σβ\_n = 1):

$$\varphi = \frac{s + P\,(\sigma^* - s)}{E\,\sigma^*} = \sum_n\beta_n\,\frac{s + e_n}{E\,(\sigma^* + e_n)}.$$

Each term is the IR flux of a homogeneous mixture with background σ\_b + e\_n. So the rod's flux, its captures and every group cross section built from it are β-weighted sums of homogeneous ones. That is why lattice codes want a rational escape probability even when they know the exact one.

## Carlvik's coefficients

P\_C = (x + 6)/((x + 2)(x + 3)) has both limits right by construction. Its error stays below 2.2 % up to x = 2; the largest, 3.4 % high, sits near x = 12, where U-238's peaks put our rod. But there the rod is nearly black and its flux small, so the captures move much less.

## Bell's factor

One term with α = a is Wigner with Σ\_e = a/l̄. Codes that use one term pick a constant a (1.16 is common for LWR pins) fitted to the resonance integral, so it is right on average for the resonances that matter. Two terms are right everywhere without a fit.
