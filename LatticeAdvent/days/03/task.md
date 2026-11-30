On Day 2 the target nuclei were at rest, at 0 K. In hot fuel the nuclei move. Their thermal energy is only a few hundredths of an eV, which is tiny compared to the 6.67 eV of the first U-238 resonance. But it is not tiny compared to the width of that resonance, which is only 0.025 eV. A neutron with a fixed energy meets nuclei that move towards it and away from it, so the relative energy of neutron and nucleus is spread out, and the resonance is spread out with it. The peak gets lower and wider, and the area under it stays the same. This is **Doppler broadening**, the most important prompt feedback in a thermal reactor. Today we broaden the resonances of Day 2 to a temperature T. We follow Duderstadt and Hamilton, *Nuclear Reactor Analysis*, pp. 45–52.

### Step 1: The broadening functions ψ and χ

At 0 K the shape of a resonance is 1/(1 + x²), with x = 2(E − E₀)/Γ. The elastic interference term has the shape x/(1 + x²). If the target nuclei move with a Maxwell–Boltzmann distribution, these shapes become the broadening functions ψ(ζ, x) and χ(ζ, x). The parameter ζ compares the natural width Γ with the Doppler width Γ\_D:

$$\zeta = \frac{\Gamma}{\Gamma_D},\qquad \Gamma_D = \sqrt{\frac{4E_0\,k_BT}{A}}.$$

Hot nuclei give a large Γ\_D and a small ζ. As T → 0, ζ → ∞. The Theory gives ψ and χ as integrals. You do not need to integrate: both are parts of one complex function, the Faddeeva function w(z), which the helper `faddeeva` evaluates:

$$\psi + i\chi = \frac{\sqrt\pi\,\zeta}{2}\;w\!\left(\frac{\zeta(x+i)}{2}\right).$$

```python
def psi_chi(x, zeta):
    """Doppler broadening functions psi and chi.

    Parameters
    ----------
    x : numpy.ndarray
        Distance from the resonance, x = 2(E - E0)/Gamma.
    zeta : float
        Natural width divided by the Doppler width, Gamma/Gamma_D.

    Returns
    -------
    tuple of numpy.ndarray
        (psi, chi), one value of each per x.
    """
    pass
```

Check it before you go on. For a large ζ (cold nuclei), ψ should be close to 1/(1 + x²). You can also compare with Table 2-2 of Duderstadt and Hamilton.

### Step 2: Broadened SLBW

Now write the sums of Day 2 again, with ψ and χ. In this approximation the widths are fixed at their values at E₀, so Γ = Γ\_n + Γ\_γ + Γ\_f is one constant per resonance. The peak cross section of a resonance is

$$\sigma_0 = \frac{4\pi}{k_0^2}\,g\,\frac{\Gamma_n}{\Gamma},\qquad k_0 = k(E_0).$$

Each resonance adds

$$\sigma_x \mathrel{+}= \sigma_0\,\frac{\Gamma_x}{\Gamma}\sqrt{\frac{E_0}{E}}\;\psi\quad(x=\gamma,f),\qquad \sigma_n \mathrel{+}= \sigma_0\left[\left(\frac{\Gamma_n}{\Gamma} - 2\sin^2\phi\right)\psi + \sin 2\phi\;\chi\right],\quad \phi = k(E)\,a.$$

Add potential scattering and the 1/v background as on Day 2. They do not depend on the temperature. The Boltzmann constant k\_B is `K_BOLTZMANN`, in eV/K, and Day 2's `wavenumber` is given.

```python
def slbw_doppler(E, nuc, T):
    """SLBW cross sections Doppler-broadened to the temperature T.

    Parameters
    ----------
    E : numpy.ndarray
        Neutron energies in eV.
    nuc : dict
        One nuclide, for example data["nuclides"]["U238"].
    T : float
        Temperature in K, larger than 0.

    Returns
    -------
    dict
        {"capture": ..., "fission": ..., "elastic": ..., "total": ...},
        each a numpy.ndarray in b, one value per energy.
    """
    pass
```

At 1 K the result should be very close to Day 2's `slbw` away from the peaks. If the two differ by a constant ratio, a factor is missing or wrong in your sums, for example g, √(E₀/E) or Γ\_x/Γ.

### What you should see

U-238 capture at 6.674 eV drops from 22 520 b at 0 K to 7 126 b at 300 K and 4 531 b at 900 K. The peak goes down, the wings go up, and the area under the resonance does not change. The k-meter now uses the fuel temperature: **k∞ = 1.465**. The Doppler coefficient between 300 and 900 K is evaluated to **−1.6 pcm/K**.

If the area does not change, why does hotter fuel capture more neutrons? Think about what the flux in the fuel does inside a strong resonance. Day 5 answers this with numbers.
