# Day 12: Beyond NR

## What NR assumes

Per absorber atom, with everything else put into σ₀, the slowing-down equation in lethargy (ψ = Eφ) is

$$\big(\sigma_t(u) + \sigma_0\big)\psi(u) = \sigma_0 + \frac{1}{1-\alpha}\int_{u-\varepsilon}^{u}\sigma_s(u')\,\psi(u')\,e^{-(u-u')}\,du',$$

with ε = ln(1/α), the largest gain in lethargy in one collision with the absorber. NR means that the integral reaches so far back, above the resonance, that ψ = 1 and σ\_s = σ\_p there. The right side then becomes σ₀ + σ\_p. This holds when the resonance is much narrower than ε. For oxygen (ε = 0.25) and hydrogen it always does. For U-238, ε = 0.017, while the 6.67 eV resonance at 900 K is larger than the background over a lethargy range several times wider. A neutron scattered by U-238 inside the resonance lands inside it again.

## Wide resonance and the IR interpolation

When A → ∞, a collision with the absorber leaves the neutron at the same energy, so the absorber's scattering cancels on both sides of the equation: this is WR. Goldstein and Cohen (1962) wrote both limits as one formula with a parameter λ between 0 and 1. A fraction λ of the absorber's scattering is treated as in NR: after the collision the neutron is outside the resonance. The rest, 1 − λ, is treated as in WR: the neutron stays at the same energy. The same λ appears in the background: a moderator nuclide whose collisions do not leave the resonance should not count fully.

## How the exact solver works

The background is treated as NR, and the absorber's own scattering exactly. The kernel e^(−(u−u′)) over a window ε turns the integral into a running sum: with G(u) = ∫σ\_sψe^(u′)du′, the integral is e^(−u)(G(u) − G(u − ε)). One implicit trapezoidal sweep from 1000 eV down to 3 eV, on 34 000 points (at least 100 per ε), solves it in tenths of a second. Above 1000 eV the flux is taken as undisturbed.

## When no λ fits

Just below a resonance with a large neutron width (U-238 at 36.7, 66 and 102.6 eV), the neutrons scattered out of it land within ε below it, and the flux there rises above 1. The wing of the resonance still captures there, so the exact capture is larger than both limits. This is a limit of the one-parameter shape. Subgroup and fine-group methods avoid it.

## Where λ comes from

Goldstein and Cohen derived λ for each resonance from its parameters. WIMS-D stores one λ per nuclide for every group, 0.2 for heavy nuclides. Newer libraries fit one λ per group to ultrafine slowing-down solutions over a range of dilutions, once, and use it in every cell. In all these cases λ is fixed before the cell calculation. A fit to the exact result of the same cell would need that result first, and then the IR model would not be needed at all.

Our own fits show how much the choice matters. A library-style fit over all of Day 5's dilutions gives an effective resonance integral of 22.3 b. A fit at the pin's own σ₀ gives 23.1 b, but only because it was fitted to the answer. This spread, about 700 pcm in k, is the uncertainty of a one-parameter IR model here. Group by group, the fitted λ also changes a lot with dilution (the 6.67 eV group: 0, 0.05, 0.13, 0.52 at 1, 10, 30 and 100 b). Where NR and WR are close, a small change in the target moves λ a lot.

What if the k-meter used λ = 0.05 in every group? Then I\_eff = 23.4 b and k∞ = 1.3577, 1020 pcm below the WIMS result. That is more than the exact 23.1 b, because 0.05 is near the wide-resonance limit (λ = 0 gives 23.8 b), while five of the twelve groups of the pin need a larger λ (0.14 to 0.9). A λ fitted to one group and one σ₀ should not be used for others.

## The k-meter

Inside the 1000–3 eV window, the IR group capture replaces Day 5's table value, and the group flux is the IR one:

$$\frac{\Psi_g}{\Delta u_g} = \frac{\lambda\sigma_p + \sigma_0}{\sigma_{a,g} + \lambda\sigma_{s,g} + \sigma_0}.$$

This is exact for IR-weighted group values. Day 5's table route gave 22.3 b at this σ₀ because it interpolated between the 30 b and 100 b rows. A library's grid of σ₀ has to be dense where the cells are.
