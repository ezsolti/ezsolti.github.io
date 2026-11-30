# Day 4: Group averages

## Why groups

The multigroup method keeps one number per group and reaction, and chooses it so that **reaction rates are preserved**. The difficulty is the flux φ, which we have not calculated yet. Every group method replaces it, inside each group, with a guess.

## The group structure

How to choose the groups depends on the application. Reactor physicists often use the lethargy instead of the energy:

$$u = \ln\frac{E_0}{E},$$

where E₀ is a fixed upper energy, usually 10–20 MeV. In elastic scattering the average change of lethargy per collision is constant. In the slowing-down range, where the flux is 1/E, groups of equal lethargy width therefore hold equal parts of the flux. So most group structures have roughly equal lethargy widths, with extra groups where important resonances are.

## The weight function

Away from resonances the shape of the flux is well known. In the slowing-down range a neutron loses on average the same fraction of its energy in each collision, so the flux per unit lethargy is flat: φ ∝ 1/E. Thermal neutrons in equilibrium with the moderator have a Maxwellian distribution: φ ∝ E e^(−E/k\_BT). At the top of the energy range the neutrons have not slowed down yet, and the flux follows the fission spectrum. Today's weight leaves this piece out and uses 1/E up to 20 MeV, to keep the first version simple. The error stays small, because only a few wide groups lie above 1 MeV and the cross sections there are smooth, so the shape of the weight inside them matters little. Day 6 builds the Watt fission spectrum, and from then on the library weight has a third piece: above 0.82 MeV, 1/E is replaced by a Watt spectrum, scaled so that the two meet at the join. We join the pieces directly, at one energy each; some codes (and some textbooks) use smooth transition functions instead, which change the group constants very little. Processing codes such as GROUPR and FRENDY join such pieces into one weight function. The real spectrum of our cell is different, and that difference is the subject of the coming days.

## Infinite dilution

The smooth weight assumes that the nuclide does not change the flux: one atom in an infinite sea of scattering material. The resonance integral is then the capture rate per atom in a 1/E flux of unit strength per unit lethargy. For U-238 it is about 275 b. Its lower limit, 0.5 eV, is the cadmium cut-off of the activation measurements that first defined it.

## Three ways the flux drops

In a fuel pin U-238 is far from dilute, and the flux drops in three ways:

1. **Inside a group:** the flux has a dip at a resonance peak, so the true σ\_g is lower than the dilute value. Day 5 fixes this with tables.
2. **Between groups:** a resonance group has less flux than its neighbours. The multigroup calculation of Day 20 sees this.
3. **In space:** the flux is lower inside the pellet than in the water. Equivalence theory (Days 14–17) and collision probabilities (Days 19–20) handle this.

How much correction for the dip inside a group (the first point) a group needs depends on its width. Take a group so narrow that it holds only the peak of one strong resonance. In the fuel, almost every neutron that slows down into this group is absorbed there; we say the group is black. Its absorption rate is set by how many neutrons arrive, not by σ\_g: if σ\_g is halved, the group flux doubles and the rate stays the same. So very fine libraries (for example SHEM-281) can skip the tables around the low resonances. Our 38 groups are wide: each low U-238 resonance sits in a group several eV wide. Without tables, they would be badly wrong.
