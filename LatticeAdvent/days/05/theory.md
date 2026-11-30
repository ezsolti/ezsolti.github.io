# Day 5: Self-shielding with Bondarenko tables

## The flux knows about the resonance

Put U-238 in a large homogeneous mixture with a light scattering material. Slowing down feeds every energy with the same number of neutrons per unit lethargy. Where the cross section of U-238 is large, a neutron collides sooner, so fewer neutrons are found there. More precisely, the flux is the total distance that neutrons travel per unit volume and time, and inside a strong resonance a neutron travels a shorter distance before it collides. If one collision with the scattering material carries the neutron past the resonance (the NR approximation), the collision density is the smooth 1/E, and

$$\phi(E) = \frac{1}{E}\,\frac{\sigma_0}{\sigma_t(E) + \sigma_0},\qquad \sigma_0 = \frac{1}{N_r}\sum_{m\neq r} N_m\sigma_{p,m}.$$

Here r is the absorber and m runs over all other nuclides, with their potential scattering cross sections σ\_p,m. To be exact, the potential scattering of U-238 itself also refills the flux. This gives (σ\_p + σ₀)/(E(σ\_t + σ₀)), which is exactly 1/E between resonances. A constant factor does not change a group average, so the tables use the simpler weight. The k-meter uses the full one for the captures.

## The tables

Averaging over a group with this flux gives σ\_g(σ₀, T). Bondarenko (1964) calculated these once per nuclide, for a set of dilutions and temperatures. A lattice code finds its σ₀ and interpolates. Every modern multigroup library still contains such tables.

## Doppler, again

At infinite dilution, broadening does not change the group average, because the area under the resonance stays the same. At low σ₀ it raises the group average: the broadened resonance moves absorption into the wings, where the flux is not depressed. This rise is the Doppler coefficient of the reactor.

## What is still missing

- The NR flux assumes that one collision carries the neutron past the resonance. For scattering on U-238 itself, or on oxygen, this is poor. The intermediate-resonance factor λ fixes it (Day 12).
- A homogeneous mixture is not a pin. Equivalence theory (Days 14–17) finds the σ₀ that makes a pin behave like a homogeneous mixture.
- The σ₀ = 63 b of the k-meter uses the thermal scattering cross sections of U-235 and oxygen (15 b for U-235). Day 12 uses their potential scattering 4πa² (11.6 b for U-235) and finds 62 b.
- The k-meter uses an NR flux on the group level: I = Σ\_g σ\_c,g Δu\_g (σ\_p + σ₀)/(σ\_t,g + σ₀). If you integrate (σ\_t + σ₀)φ = (σ\_p + σ₀)/E over a group, you see that this is exact when σ\_t,g is the flux-weighted value from the same table.
- Today, group constants are also made with Monte Carlo codes. These take energy and spatial self-shielding into account together, without σ₀ and without tables.
