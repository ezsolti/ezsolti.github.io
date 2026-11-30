**Functions:** `wavenumber`, `slbw` (cross sections at 0 K from resonance parameters), and the given helper `linearize` (bisection to a 0.1 % grid, as in NJOY's RECONR).

**You now have:** σ(E) at any energy in the resolved range: 9 resonances of U-238 (6.67–190 eV) and 11 of U-235.

**Numbers:** at the 6.674 eV peak, capture is 22 520 b and elastic 1 469 b. U-238 capture needs 4 716 points between 1 and 200 eV. Your resonance integral, 14.9 b, replaces Hellstrand's in p, so k∞ ≈ 1.497. Without linearization, I is 0.6 % higher and k∞ is 71 pcm lower.

**Still rough:** the temperature is 0 K, so there is no Doppler broadening. The resonances stop at 190 eV, which explains most of the jump in k∞. The rod still uses Wigner's rational approximation.
