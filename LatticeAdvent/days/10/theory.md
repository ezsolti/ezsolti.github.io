# Day 10: Bound hydrogen: Nelkin

## The scattering law

Below a few eV, the wavelength of a neutron is as large as a water molecule. So the neutron scatters from a proton that is part of a molecule that moves, turns and vibrates. All of this goes into S(α, β):

$$\sigma(E\to E',\mu) = \frac{\sigma_b}{2kT}\sqrt{\frac{E'}{E}}\;S(\alpha,\beta),\qquad \alpha = \frac{E + E' - 2\mu\sqrt{EE'}}{A\,kT},\qquad \beta = \frac{E'-E}{kT}.$$

Here μ is the cosine of the scattering angle. σ\_b = σ\_free((A+1)/A)² ≈ 82 b is the **bound** cross section: a proton held fixed scatters four times more than a free one. The free 20.4 b is what is left when the proton can recoil. Hydrogen scatters almost entirely incoherently, so only the motion of one proton matters, not the interference between protons.

We use the asymmetric law, which obeys S(α, −β) = e^β S(α, β). This is detailed balance (Day 8) for the quantity of S, and it has the same two consequences: without absorption, Nelkin's water also converges to a Maxwellian equilibrium, and the gains (β > 0) follow from the losses. ENDF, and most plots in books, use the symmetric form e^(β/2)S, which is even in β, so they show β ≥ 0 only. Our asymmetric law is not even, so we plot both sides: β < 0 is where the neutron loses energy.

## Gaussian modes

In the incoherent Gaussian approximation, the motion of the proton is a sum of independent modes, and each mode carries a share w of its mass. A free translation gives a Gaussian. An Einstein oscillator gives lines at its quanta, with Bessel-function amplitudes. Combining modes is a convolution, and for lines it is easy: every combination of lines is again a line, at the sum of the shifts, with the product of the amplitudes.

## Nelkin's water

| mode | ε (eV) | weight w |
| --- | --- | --- |
| translation of the molecule | free | 1/18 |
| hindered rotation | 0.06 | 8/18 |
| bending vibration | 0.205 | 3/18 |
| stretching vibration | 0.48 | 6/18 |

The weights add up to 1, which is the first-moment sum rule. At 580 K the rotation (1.2 kT) exchanges quanta easily. The vibrations (4 and 10 kT) are frozen for a neutron below about 0.2 eV: it has less energy than one quantum, so it cannot excite a vibration, and it rarely gains one, because almost no molecule is excited. Such a neutron sees a proton of effective mass 1/(1/18 + 8/18) = 2. So bound hydrogen scatters more than free hydrogen, but at low energy it slows neutrons down less well.

Nelkin (1960) gives each mode as an effective mass M of the proton, and w = 1/M. The translation is the whole molecule, M = 18. The masses of the rotation and of the two vibrations follow from the shape of the molecule: its moments of inertia and its normal vibrations. Together they must add up to a free proton (Σw = 1), which is the sum rule above. The rounded set 1/18, 8/18, 3/18, 6/18 is not printed in Nelkin's paper. It is the set of the ENDF/B-VI evaluation of H in H₂O, which kept Nelkin's translation and vibrations and replaced his rotation line by a band of the same weight; it is in the [LEAPR input of NJOY test 9](https://raw.githubusercontent.com/njoy/NJOY2016/main/tests/09/input) (0.055556, 0.444444, 0.166667, 0.333333). Nelkin's own masses differ from it slightly.

In 1960, Nelkin evaluated the cross section by hand, so he split the work by energy: below 0.205 eV the vibrations are frozen and only add to the mass of the molecule; between 0.205 and 0.48 eV the bending vibration can also be excited, and so on. Our Bessel sum contains all of these cases at once. A line that would need more energy than the neutron has would give E′ < 0, which is outside the kernel, and a line that the water would have to supply carries the small Boltzmann factor. The branches defined by Nelkin are an approximation of the same law that a computer no longer needs.

## From S to the kernel

Integrating over the angle gives the kernel, which is the Σ\_s(y′→y) of Eq. (1) once it is multiplied by the number density of hydrogen:

$$\sigma(E\to E') = \frac{\sigma_b A}{4E}\int_{\alpha_-}^{\alpha_+} S(\alpha,\beta)\,d\alpha,\qquad \alpha_\pm = \frac{(\sqrt{E'}\pm\sqrt{E})^2}{AkT}.$$

`law_kernel` tabulates S on a β grid for 200 values of α, integrates over α and interpolates. The narrow Gaussian of the translation is averaged over each β cell, so that no line is missed. In NJOY, the LEAPR module builds S(α, β) from a model of the motion (with a continuous frequency spectrum where Nelkin has one line), and THERMR turns it into σ(E→E′).

## The real thing

ENDF/B-VI replaced the rotation line by a continuous band (Haywood, after Koppel and Young). ENDF/B-VIII (the CAB model) takes the frequency spectrum from molecular dynamics at each temperature, adds the diffusion of the molecules, and gives oxygen in water its own law. Nelkin's parameters are for room temperature, and we use them at 580 K. Libraries tabulate several temperatures.

For absorbers that go nearly as 1/v, the model moves k∞ by only a few pcm. It matters for thermal resonances (Pu-239 at 0.3 eV), for temperature coefficients and for thermal leakage.
