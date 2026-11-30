# Day 11: Bound hydrogen: Cadilhac

## Why an equation instead of a kernel

In 1964, inverting a 50-group thermal matrix was a real cost, and it had to be done for every cell, temperature and composition. Cadilhac et al. wanted the cheapest equation that gives the right **spectrum**: not the kernel itself, only what the kernel does to the spectrum of an infinite medium. Their code needed seconds to a minute per case on a 60s computer. Today the matrix of Day 10 is inverted in milliseconds, so we use the shortcut for learning, not to save time.

## Detailed balance shapes the flow law

For heavy atoms each collision changes the energy only a little, and the integral on the right of Eq. (1) becomes a derivative (Wilkins, 1944). Its flow law is the heavy gas of Step 1: q = yM d(φ/M)/dy. Detailed balance forces every second-order thermalisation operator into this shape, with one free function left (Horowitz, 1959: our 1/G). The shape is the whole physics of equilibrium: no flow in a Maxwellian, and a flow proportional to the tilt of φ/M otherwise. The weakness of such an operator is that the energy changes continuously. A neutron cannot jump across a narrow absorption resonance; it must drift through it.

## Cadilhac's model

Cadilhac wrote the general relation between flux and flow as d(φ/M)/dy = 𝒥q, where 𝒥 must be self-adjoint for detailed balance to hold. He took for 𝒥 the most general second-order differential operator, j(y) − (d/dy)k(y)(d/dy). With G = yjM and H = kM, this becomes the three lines of Step 1. H ≠ 0 makes the model a true integral kernel with finite jumps in energy, of the separable form u(y\_<)v(y\_>). That separability is also why Day 9 could be done with two ODEs: the free proton kernel happens to have it.

| G | H | model |
| --- | --- | --- |
| 1 | 0 | Wilkins' heavy gas |
| any | 0 | Horowitz's primary model |
| (1 − erf√y/(2ys))/s | 1/s | the free proton gas, exactly (Day 9) |
| fitted | fitted | our water, `water_gh` (Nelkin at 580 K) |

## Notation in the sources

The same model appears with other letters. Cadilhac uses y = E/kT, as we do. Szatmáry's appendix (§F3.3) uses the speed variable x = √(E/kT), so his x² is our y, and his a(x) and b(x) are our G and H. He writes the heavy-gas form for a corrected density n₁ = \[1 + (Σ\_a/ξΣ\_s)b(x)\]n, which is our φ̃ = (1 + Hσ\_a)φ: so b is H, visibly, and the 1/a in front of his flow law is our 1/G. Cadilhac's figures for water show G₀ (below) and H, not G itself, which is why they do not look like our curves. In the data file, `law["cadilhac"]` holds the nodes of our fitted water G and H; its key `x` is √y, as in Szatmáry.

## What G and H do

For a weak 1/v absorber, the first-order change of the spectrum depends on G and H only through one combination:

$$G_0 = G - \frac{y^2e^{-y}}{\int_0^y\sqrt t\,e^{-t}\,dt}\,\frac{d}{dy}\frac{H}{\sqrt y}.$$

So G₀ controls the spectrum for weak absorption that goes as 1/v. H matters for strong or resonant absorption: it sets the chance of crossing a resonance in a few large jumps. For water G₀ ≈ 1. This is why even the heavy gas is close for a 1/v absorber, and why it fails at the 0.3 eV resonance of Pu-239. The sharpest test is Cadilhac's primary model: keep the moderator's G₀ but set H = 0. For weak 1/v absorbers it agrees with the full model, since both share G₀. In front of a strong resonance it collapses: every neutron has to slow down through the resonance, so the model absorbs far too much there and starves everything below it.

## Fitting the water

Two functions can reproduce two spectra. Cadilhac fitted G₀ and H to the first- and second-order spectra of a 1/v absorber, from the best water kernel of his time. Here, G and H are monotone cubics in √y through 13 nodes, fitted by least squares to Nelkin spectra at 580 K for σ\_a(kT)/σ\_free = 0.05, 0.3 and 1. The fit is good to 0.7 % rms. Above √y = 7 (2.4 eV) they blend into the free proton gas of Step 2, because there the proton in water scatters as if it were free. `water_gh` carries its own copy of Step 2's formulas for this, so it does not depend on your code. G and H are not unique, so compare spectra, not the functions. The fit is ill-conditioned at low energy: few neutrons live there, and weak absorbers feel only G₀, so different (G, H) pairs with the same G₀ give nearly the same spectra. Read the low nodes as one acceptable solution, not as constants of nature. The cheaper route of matching the first two energy-transfer moments of the kernel works for graphite, but Cadilhac and Szatmáry both say it is not accurate enough for water.

What binding does shows up in the curves. Below √y ≈ 1.2, water's G is smaller than the free proton gas's: the rotations exchange energy easily and hold the spectrum closer to a Maxwellian. Between about 0.1 and 0.5 eV it is larger: there water thermalises less well. Water's H is no longer a ratio of cross sections; it is simply the function that makes the spectra come out right. A free proton gas misses water's spectra by 10–25 % around and below the thermal peak.

## Why it went out of use

Inverting a matrix from THERMR became cheap. The models give only the scalar spectrum, and no P₁ moment for transport. And they are exact only for the absorbers they were fitted to. What survives is the insight (G₀ for weak absorption, H for jumping across resonances), and Fokker–Planck operators in the theory of pulsed neutron experiments.
