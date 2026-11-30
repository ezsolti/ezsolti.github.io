# Day 3: Doppler broadening

## Moving targets

What counts in a collision is the relative speed of the neutron and the nucleus. In fuel at temperature T, the U-238 nuclei have a Maxwell–Boltzmann distribution of speeds. So a neutron with a fixed energy E in the laboratory meets them at many different relative energies. The cross section that we see in the laboratory is the 0 K cross section averaged over these relative energies:

$$\bar\sigma(v,T) = \frac{1}{v}\int d^3V\,|\mathbf v - \mathbf V|\,\sigma(|\mathbf v - \mathbf V|)\,M(\mathbf V, T).$$

For E ≫ k\_BT the spread of relative energies is a Gaussian with the width Γ\_D. At 300 K the 6.67 eV resonance of U-238 has Γ\_D ≈ 0.054 eV, about twice its natural width.

## The ψ and χ functions

If we put the SLBW shapes into this average and use E ≫ k\_BT, we get the functions of Bethe and Placzek (1937):

$$\psi(\zeta,x) = \frac{\zeta}{2\sqrt\pi}\int_{-\infty}^{\infty}\frac{e^{-\zeta^2(x-y)^2/4}}{1+y^2}\,dy,\qquad \chi(\zeta,x) = \frac{\zeta}{2\sqrt\pi}\int_{-\infty}^{\infty}\frac{y\,e^{-\zeta^2(x-y)^2/4}}{1+y^2}\,dy.$$

Both are a Lorentzian smeared by a Gaussian. Together they form the Faddeeva function w(z) = e^(−z²) erfc(−iz), which is why one complex evaluation gives both. As T → 0, ζ → ∞ and they become the 0 K shapes again.

## What broadening does

The area does not change: ∫ψ dx = π for every ζ. The peak drops (roughly as 1/√T when Γ\_D ≫ Γ) and the wings rise. Capture still grows, because the resonance is **self-shielded**. At the peak, the flux in the fuel is low, so extra cross section there adds little absorption. Broadening moves part of the area from the peak to the wings, where the flux is not low, and there it does absorb. In an infinitely dilute mixture there is no self-shielding, and the Doppler effect on absorption disappears. In a fuel pin it is the prompt negative feedback that keeps the reactor stable.

## The approximation

Fixing the widths and 1/k² at E₀, and assuming E ≫ k\_BT, is the classical ψ–χ approximation. It is accurate for the U-238 resonances, which start at 6.67 eV, far above k\_BT ≈ 0.08 eV at 900 K, and are narrow. It fails in two cases. The first is a resonance close to thermal energies, where E ≫ k\_BT does not hold: the 0.3 eV resonance of Pu-239, or the 0.29 eV level of U-235. The second is a wide resonance, where Γ\_n and 1/k² change noticeably across the peak and cannot be fixed at E₀. Exact broadening of pointwise data, as in NJOY's BROADR module, has neither problem.
