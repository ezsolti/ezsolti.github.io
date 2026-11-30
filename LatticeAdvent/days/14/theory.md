# Day 14: Escape probability

## Two regions, one balance

Split the cell into fuel (F) and moderator (M), each flat in space. Above the thermal range the moderator flux is 1/E. The fuel's collision density is fed by both regions:

$$V_F\Sigma_F\varphi_F = (1 - P_{FM})\,V_F\,\frac{q_F}{E} + P_{MF}\,V_M\Sigma_M\,\frac{1}{E}.$$

Collision probabilities obey reciprocity, V\_MΣ\_M P\_MF = V\_FΣ\_F P\_FM, because a straight line from F to M is the same line read backwards. So Σ\_M and V\_M drop out, and for an isolated rod P\_FM is the rod's escape probability, a property of its shape and Σ\_F alone. Using the IR total also in P is part of the IR assumption: a neutron scattered by U-238 in a wide resonance stays at its energy and gets another chance to escape.

## Chords

For a neutron born uniformly and isotropically in a convex body, Dirac's chord method gives

$$P = \frac{1 - T}{\Sigma\bar l},$$

with T the probability that a neutron entering through the surface (a cosine current) crosses without collision. For an infinite cylinder the polar-angle integral is a Bickley–Naylor function:

$$\mathrm{Ki}_3(x) = \int_0^{\pi/2}\cos^2\theta\;e^{-x/\cos\theta}\,d\theta,\qquad T = \frac{4}{\pi}\int_0^{\pi/2}\cos t\;\mathrm{Ki}_3(2\Sigma r\cos t)\,dt.$$

`cylinder_escape` evaluates both by 48-point Gauss–Legendre quadrature and agrees with a 400 000-neutron Monte Carlo. Ki₃ returns on Day 19.

## Wigner's rational approximation

Put into the balance, P\_W turns the rod into a homogeneous mixture with a larger background:

$$\varphi_F = \frac{\lambda\sigma_p + \sigma_b + \sigma_e}{E\,(\sigma_a + \lambda\sigma_s + \sigma_b + \sigma_e)},\qquad \sigma_e = \frac{1}{N_r\bar l}.$$

Every Bondarenko table can then be used for the rod. That is equivalence theory, and it is why lattice codes want rational escape probabilities. For a cylinder Wigner underestimates escape by up to 18 % around Σl̄ = 2, exactly where U-238's resonance wings put our rod. Bell's factor and Carlvik's two terms (Day 15) fix this while keeping the rational form.
