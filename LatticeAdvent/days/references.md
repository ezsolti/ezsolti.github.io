# References

Five documents cover most of it:

- **[Szatmáry]** Z. Szatmáry, *Bevezetés a reaktorfizikába* (Introduction to reactor physics), university lecture notes, BME, Budapest, 2000. In Hungarian. [PDF](https://oktatok.reak.bme.hu/kdp/wp-content/uploads/sites/19/2019/09/Bevrf.pdf). Page numbers below are the book's own.
- **[ENDF-6]** D. A. Brown (ed.), *ENDF-6 Formats Manual*, CSEWG Document ENDF-102, BNL-224854-2023-INRE, 2023. [PDF](https://www.nndc.bnl.gov/endfdocs/ENDF-102-2023.pdf). This manual defines how evaluated data are stored and gives the formulae that turn them into cross sections.
- **[NJOY]** R. E. MacFarlane, A. C. Kahler, *The NJOY Nuclear Data Processing System, Version 2012*, LA-UR-12-27079, Los Alamos, 2012. [PDF](https://t2.lanl.gov/nis/publications/NJOY2012.pdf). Each processing step has a chapter named after its module (BROADR, GROUPR, THERMR, LEAPR).
- **[Wigner–Wilkins]** E. P. Wigner, J. E. Wilkins Jr., *Effect of the temperature of the moderator on the velocity distribution of neutrons with numerical calculations for H as moderator*, AECD-2275, 1944. [Scan](https://apps.dtic.mil/sti/tr/pdf/ADA297201.pdf).
- **[Cadilhac]** M. Cadilhac, J.-L. Soulé, O. Tretiakoff, *Thermalisation et spectres de neutrons*, CEA-R-2661, Saclay, 1964 (also Third Geneva Conference, A/CONF.28/P/73). In French. [Scan](https://www.osti.gov/etdeweb/servlets/purl/20668355).

## Day 1 · A reactor in 15 minutes

- [[Szatmáry]](https://oktatok.reak.bme.hu/kdp/wp-content/uploads/sites/19/2019/09/Bevrf.pdf), ch. 1, "A négyfaktor-formula", p. 10: the four factors and their product.
- [[Szatmáry]](https://oktatok.reak.bme.hu/kdp/wp-content/uploads/sites/19/2019/09/Bevrf.pdf), §4.4, "Rezonanciaabszorpció fűtőelemrácsokban", p. 171: the rod's resonance integral, Wigner's rational approximation and Hellstrand's $\sqrt{S/M}$ fit.

## Day 2 · Resonances

- [[ENDF-6]](https://www.nndc.bnl.gov/endfdocs/ENDF-102-2023.pdf), Appendix D.1.1, "Single-Level Breit–Wigner (SLBW, LRF=1)", p. 345: capture, fission and elastic, including the penetrability and the potential-scattering phase. §2.2.1.1 describes how the parameters are stored.
- [[NJOY]](https://t2.lanl.gov/nis/publications/NJOY2012.pdf), the RECONR chapter, section "Linearization and Reconstruction Methods" and its Fig. 2: the midpoint test against linear interpolation, the fractional tolerance `err` with a small absolute floor, and the inverted stack that bisects each panel.

## Day 3 · Doppler

- [[Szatmáry]](https://oktatok.reak.bme.hu/kdp/wp-content/uploads/sites/19/2019/09/Bevrf.pdf), §4.4, "A Doppler-effektus", p. 174: the Doppler width and the broadened line shape, eq. (44.17). He calls it $\eta(x,\theta)$; it is our $\psi(\zeta, x)$ with $\theta = \zeta$.
- D. E. Cullen, *Program SIGMA1 (version 79-1): Doppler broaden evaluated cross sections in the ENDF/B format*, UCRL-50400 Vol. 17 Part B Rev. 2, Livermore, 1979. [PDF](https://www.osti.gov/servlets/purl/5254306). Eqs. (1)–(15): the exact kernel broadening of tabulated data that the theory compares with (NJOY's BROADR uses the same method).

## Day 4 · Group averages

- [[NJOY]](https://t2.lanl.gov/nis/publications/NJOY2012.pdf), the GROUPR chapter: the flux-weighted group average and the built-in weight functions (Maxwellian, then $1/E$, then a fission spectrum).

## Day 5 · Bondarenko

- [[NJOY]](https://t2.lanl.gov/nis/publications/NJOY2012.pdf), the GROUPR chapter: Bondarenko self-shielding, the weight $w(E)\,\sigma_0/(\sigma_t(E) + \sigma_0)$ and the tables in $\sigma_0$.
- [[Szatmáry]](https://oktatok.reak.bme.hu/kdp/wp-content/uploads/sites/19/2019/09/Bevrf.pdf), §4.4, "Rezonanciaabszorpció homogén közegben", p. 167: the narrow-resonance flux and the effective resonance integral.

## Day 6 · Fission source

- [[ENDF-6]](https://www.nndc.bnl.gov/endfdocs/ENDF-102-2023.pdf), §5.1.1.5, "Energy-Dependent Watt Spectrum (LF=11)", p. 123, and §1.2, "Number of Neutrons per Fission (MT=452)", p. 43.
- [[Szatmáry]](https://oktatok.reak.bme.hu/kdp/wp-content/uploads/sites/19/2019/09/Bevrf.pdf), §4.1, "A hasadási neutronok spektruma", p. 145.

## Day 7 · Elastic slowing down

- [[Szatmáry]](https://oktatok.reak.bme.hu/kdp/wp-content/uploads/sites/19/2019/09/Bevrf.pdf), §4.2, "Lassulás rugalmas szóródások útján", p. 148: the kinematics, $\alpha = \left(\frac{A-1}{A+1}\right)^2$, the uniform landing on $[\alpha E, E]$ and $\xi$.
- [[Szatmáry]](https://oktatok.reak.bme.hu/kdp/wp-content/uploads/sites/19/2019/09/Bevrf.pdf), §4.3, "Lassulás homogén közegben", p. 155: the slowing-down equation with absorption.

## Day 8 · Free-gas hydrogen

- [[NJOY]](https://t2.lanl.gov/nis/publications/NJOY2012.pdf), the THERMR chapter: the free-gas scattering law and the kernel $\sigma(E\to E')$ for a target of mass $A$, and the adaptive grid in $E'$ (RECONR's bisection again) on which THERMR integrates it.
- [[Szatmáry]](https://oktatok.reak.bme.hu/kdp/wp-content/uploads/sites/19/2019/09/Bevrf.pdf), Appendix 1, "A Wigner–Wilkins-magfüggvény levezetése", p. 304: the same kernel derived step by step.

## Day 9 · Wigner–Wilkins

- [[Wigner–Wilkins]](https://apps.dtic.mil/sti/tr/pdf/ADA297201.pdf): the original equations for the spectrum in hydrogen gas with a $1/v$ absorber.
- [[Szatmáry]](https://oktatok.reak.bme.hu/kdp/wp-content/uploads/sites/19/2019/09/Bevrf.pdf), Appendix 3, §F3.1, "Termalizáció hidrogénatomokból álló gázon", p. 318: from the $A = 1$ kernel to the differential equations.

## Day 10 · Bound hydrogen: Nelkin

- [[NJOY]](https://t2.lanl.gov/nis/publications/NJOY2012.pdf), the LEAPR chapter: $S(\alpha,\beta)$ built from a free translation and discrete oscillators, whose lines are the modified Bessel functions $I_m$ used today.
- [[ENDF-6]](https://www.nndc.bnl.gov/endfdocs/ENDF-102-2023.pdf), ch. 7, §7.5, "Incoherent Inelastic Scattering", p. 164: the definitions of $\alpha$, $\beta$ and the asymmetric $S$.
- The model itself: M. Nelkin, "Scattering of slow neutrons by water", *Phys. Rev.* 119, 741 (1960). This one is not open access.

## Day 11 · Bound hydrogen: Cadilhac

- [[Cadilhac]](https://www.osti.gov/etdeweb/servlets/purl/20668355): the synthetic model, its functions $G$ and $H$, and the proton gas as an exact case.
- [[Szatmáry]](https://oktatok.reak.bme.hu/kdp/wp-content/uploads/sites/19/2019/09/Bevrf.pdf), Appendix 3, §F3.3, "Cadilhac szintetikus modellje", p. 323: the same model, in our notation.

## Day 12 · Beyond NR

- [[Szatmáry]](https://oktatok.reak.bme.hu/kdp/wp-content/uploads/sites/19/2019/09/Bevrf.pdf), §4.3, "Lassulás az általános esetben", p. 162: the slowing-down equation in lethargy with the kernel $e^{-(u-u')}/(1-\alpha)$, which `slowing_down_exact` solves.
- [[Szatmáry]](https://oktatok.reak.bme.hu/kdp/wp-content/uploads/sites/19/2019/09/Bevrf.pdf), §4.4, "Rezonanciaabszorpció homogén közegben", p. 167: the assumptions behind the narrow-resonance flux.
- The IR flux itself: R. Goldstein, E. R. Cohen, "Theory of resonance absorption of neutrons", *Nucl. Sci. Eng.* 13, 132 (1962). This one is not open access.

## Day 13 · Unresolved resonances

- [[NJOY2016]](https://github.com/njoy/NJOY2016-manual), manual LA-UR-17-20093, chapter 23 "PURR", §23.1 "Sampling from Ladders" (p. 635): Wigner spacings, chi-squared widths and probability tables from ladders, as today; subroutine `ladr2` (p. 645) builds one ladder per spin sequence.
- [[JENDL-3.3 U-238]](https://github.com/njoy/NJOY2016/blob/main/tests/resources/J33U238), file 2 (MT 151), the unresolved range 10–150 keV (LRU = 2, LRF = 2): $D$, reduced $\Gamma_n^0$ and $\Gamma_\gamma$ per spin sequence. Our $D_0 = 20.5$ eV, $\Gamma_\gamma = 23$ meV, $S_0 = \Gamma_n^0/D = 1.09\times10^{-4}$ and $S_1 = 1.54\times10^{-4}$ are its values at 10 keV.
- [[RFP ND07]](https://github.com/ezsolti/RFP/blob/master/NDmodule/ND07_URR_PT.ipynb): the datalab on probability tables that this day follows (Wigner sampling after NJOY's `purr.f90`, Porter–Thomas widths, ladders, binned tables).

## Day 14 · Escape probability

- [[Szatmáry]](https://oktatok.reak.bme.hu/kdp/wp-content/uploads/sites/19/2019/09/Bevrf.pdf), §4.4, "Rezonanciaabszorpció fűtőelemrácsokban", p. 171: the rod's resonance integral with Wigner's rational approximation and the mean chord.
- I. Carlvik, B. Pershagen, *The Dancoff correction in various geometries*, AE-16, AB Atomenergi, Stockholm, 1959. §2 (p. 5), eqs. (4)–(5): the Bickley functions $\mathrm{Ki}_n$ and their recurrences. §3.1.1, "Circular hole" (p. 8), eqs. (12)–(13): $1 - C = 2a\,P_0(a)$ with $C = \frac{4}{\pi}\int_0^{\pi/2}\mathrm{Ki}_3(2a\cos\beta)\cos\beta\,d\beta$, which is our $P = (1-T)/(\Sigma\bar\ell)$ with $a = \Sigma r$; Appendix 1 (p. 17) does the integral in closed form.

## Day 15 · Carlvik two-term

- [[Szatmáry]](https://oktatok.reak.bme.hu/kdp/wp-content/uploads/sites/19/2019/09/Bevrf.pdf), §4.4, "Rezonanciaabszorpció fűtőelemrácsokban", p. 171: the one-term rational approximation and its equivalence with a homogeneous background, which today's two terms generalise.
- I. Carlvik, B. Pershagen, *The Dancoff correction in various geometries*, AE-16, AB Atomenergi, Stockholm, 1959. §3.1.1 (p. 8), eqs. (12)–(13): the exact escape probability of the cylinder that the two-term formula is fitted to (see Day 14).
- [[Gibson]](https://dspace.mit.edu/handle/1721.1/103658) N. A. Gibson, *Novel resonance self-shielding methods for nuclear reactor analysis*, PhD thesis, MIT, 2016. §3.5, "n-Term Rational Approximations" (pp. 55–58): the partial fluxes and the equivalence with homogeneous backgrounds. §3.5.1, "Carlvik Two-Term Rational Approximation" (pp. 58–60), eqs. (3.35)–(3.48): the coefficients from the black limit and the slope at $\Sigma = 0$, with $\beta = 2$ giving $\alpha = (2, 3)$. Carlvik's original (cited there via Stamm'ler and Abbate's book) is not open access.
- [[Scarabee]](https://scarabee.readthedocs.io/en/latest/theory/self_shielding.html), the theory manual of an open lattice code, section "Carvik's and Roman's Two-Term Rational Approximations": the same formula in the notation $\Sigma_e = 1/(2R)$.

## Day 16 · Dancoff

- [[AE-257]](https://inis.iaea.org/records/wy0ap-0ex54) I. Carlvik, *Dancoff correction in square and hexagonal lattices*, AE-257, AB Atomenergi, Stockholm, 1967. Eqs. (2)–(3) (pp. 4–5): $C$ as an average of $\mathrm{Ki}_3$ over the lines leaving a rod, which `lattice_dancoff` computes. Eqs. (6)–(7) (p. 6): the moderator's mean chord $4V_m/S$. Eqs. (10)–(11) (p. 10): Sauer's formula and its $\tau$. Tables 1 and 2: $C$ over $\Sigma d$ and $r/d$; table 5: comparison with Monte Carlo; table 7: Sauer minus Carlvik.

## Day 17 · Stamm'ler equivalence

- [[AE-257]](https://inis.iaea.org/records/wy0ap-0ex54), eqs. (10)–(11) (p. 10): the $C$ that enters the two terms.
- [[Gibson]](https://dspace.mit.edu/handle/1721.1/103658), §3.6.2 (p. 68), eq. (3.83): the escape into the lattice with the black Dancoff factor, $A = (1-C)/C$. §3.6.3, "Dancoff Form of Rational Approximations" (pp. 69–72), eqs. (3.84)–(3.107): the one-term $b^* = (1-C)b/(1-C+Cb)$ and the two-term $\alpha^*_n$, $\beta^*_n$ by partial fractions; with Carlvik's $\alpha$, $\beta$ they reduce to today's roots of $\alpha^2 - (5+C)\alpha + 6(1-C)$.
- [[Scarabee]](https://scarabee.readthedocs.io/en/latest/theory/self_shielding.html), section "Dancoff Factors", "Modifications to the Fuel Escape Probability": Gibson's transformation as a lattice code uses it, together with the group-wise IR $\lambda$ in the background.

- A. Hébert, G. Marleau, *Generalization of the Stamm'ler method for the self-shielding of resonant isotopes in arbitrary geometries*, Proc. Third Int. Conf. on Simulation Methods in Nuclear Engineering, Montréal, 1990, pp. 647–649. [PDF](https://proceedings.cns-snc.ca/index.php/pcns/article/view/1352). The open three-page summary: Stamm'ler's method as a two-term rational approximation of the fuel-to-fuel collision probability, used to interpolate tabulated resonance integrals, and its coefficients by collocation in any geometry. The full paper is *Nucl. Sci. Eng.* 108 (1991) 230–239, [doi:10.13182/NSE90-57](https://doi.org/10.13182/NSE90-57). Both cite R. J. J. Stamm'ler, M. J. Abbate, *Methods of Steady-State Reactor Physics in Nuclear Design*, Academic Press, London, 1983 (not open access).

## Day 18 · The cell library

- [[ENDF-6]](https://www.nndc.bnl.gov/endfdocs/ENDF-102-2023.pdf), ch. 5, "File 5, Secondary energy distributions", the evaporation spectrum (LF=9): $f(E\to E') \propto E'\,e^{-E'/\theta(E)}$, renormalised on $0 \le E' \le E - U$, the form we use for inelastic scattering.
- [[Szatmáry]](https://oktatok.reak.bme.hu/kdp/wp-content/uploads/sites/19/2019/09/Bevrf.pdf), §4.2, "Lassulás rugalmas szóródások útján", eq. (42.14), p. 154: the lab mean cosine for a linearly anisotropic centre-of-mass distribution, $2/(3A) + \bar\mu_c(1 - 3/(5A^2))$, noted there as exact rather than a series in $1/A$.
- [[Gibson]](https://dspace.mit.edu/handle/1721.1/103658), §7.4.1, "Transport Correction" (p. 132): the definitions in use (consistent and inconsistent $P$, out-scatter) and their effect on group-condensed reaction rates.

## Day 19 · Collision probabilities

- [[AE-279]](https://inis.iaea.org/records/bs22q-h0815) I. Carlvik, *Calculations of neutron flux distributions by means of integral transport methods*, AE-279, AB Atomenergi, Stockholm, 1967. §3, "Methods for calculating collision probabilities and transport kernels" (p. 10); §6, "Annular geometry" (p. 20): flat-source collision probabilities of annuli from chords and Bickley functions, as today; §7, "Boundary conditions in annular geometry" (p. 23): the white boundary the k-meter uses; §8, "Anisotropic scattering in annular geometry" (p. 26): transport-corrected cross sections are adequate for practical cell calculations.

## Day 20 · The boundary of the cell

- [[AE-279]](https://inis.iaea.org/records/bs22q-h0815), §7, "Boundary conditions in annular geometry" (p. 23): the white boundary of an annular cell, with the probabilities of an entering neutron from reciprocity, $P_{s,i} = 4V_i\Sigma_iP_{i,\text{esc}}/S$, and the closure $P^w = P + P_\text{esc}P_s/(1 - P_{ss})$, as today.

## Day 21 · Homogenise and collapse

- [[Smith 2017]](https://www.sciencedirect.com/science/article/pii/S0149197017301609) K. Smith, *Nodal diffusion methods and lattice physics data in LWR analyses: understanding numerous subtle details*, Progress in Nuclear Energy (2017): what a core simulator needs from the lattice code (flux-volume homogenised cross sections, two-group constants, diffusion coefficients and their definitions, discontinuity factors), and where the choices matter.

## Day 22 · A real lattice

- [[Risø NSE 119]](https://www.osti.gov/biblio/46150) *Investigation of interface-current solution techniques for coupled heterogeneous cells*, Nucl. Sci. Eng. 119(3), Risø National Laboratory: collision probabilities inside the cells, isotropic (DP0) interface currents between them, solved by iteration, as today.
- [[CEA-CONF-7862]](https://inis.iaea.org/records/2ab89-jpt05) *A transport multicell method for two dimensional lattices of hexagonal cells*, CEA, 1985: the same multicell idea with double-P1 (DP1) currents on the cell boundaries, the next order up from today's.
- [[Marleau and Hébert 1992]](https://www.ans.org/pubs/journals/nse/article-23939/) G. Marleau and A. Hébert, *Analysis of cluster geometries using the DP1 approximation of the J± technique*, Nucl. Sci. Eng. 111(3), 257–270 (1992): the names DP0 and DP1 (double P0, double P1); extends today's DP0 interface currents to linearly anisotropic DP1.

## Day 23 · Leakage

- [[RFP P1]](https://github.com/ezsolti/RFP/blob/master/ExamProjects/P1criticalspectrum/P1criticalspectrum.ipynb): the exam project this day follows: the P1 and B1 equations in multigroup form, after Stamm'ler and Abbate, ch. X, and the critical buckling by iteration on $B^2$.
- [[Duderstadt & Hamilton]](https://deepblue.lib.umich.edu/handle/2027.42/89079) J. J. Duderstadt and L. J. Hamilton, *Nuclear Reactor Analysis*, Wiley, 1976, p. 355: the P1 equations of a fundamental mode and the B1 modification.
- [[Smith 2017]](https://www.sciencedirect.com/science/article/pii/S0149197017301609): why lattice codes collapse with a critical spectrum, and why that is debated.

## Bonus · Moment tables (Ribon)

- [[Ribon & Maillard]](https://www.lptmc.jussieu.fr/files/maillard/Neutronique_CEA_N_2485_1986.pdf) P. Ribon, J. M. Maillard, *Probability tables. Application to cross section processing for neutronic. First part: with the statistical hypothesis* (English title of the report), CEA-N-2485, 1986. §I.4, eq. (10) (p. 7): a table of order $N$ keeps the $2N$ moments $I \le n \le I + 2N - 1$; §II.1, eqs. (12)–(15) (pp. 8–11): the table from the Padé approximant of the moment series; eq. (36) (p. 15): the Hankel determinants that keep the probabilities positive; p. 25: the choice $I = 1 - N$. The abstract gives the mixed moments of the partial cross sections, $m$ from $-N/2$ to $(N-1)/2$.
