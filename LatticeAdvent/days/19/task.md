Yesterday's k∞ smeared fuel and water into one mixture. A smeared cell cannot show the main property of a pin cell: neutrons become thermal mostly in the water and are absorbed mostly in the fuel, so the thermal flux is lower in the fuel. Today we model the cell as a 1D lattice code does: the Wigner–Seitz cylinder (radius d/√π = 0.711 cm), cut into rings, three of fuel and three of water. The rings are coupled by the **first-flight collision probability** P\_ij: the probability that a neutron born uniformly and isotropically in ring i makes its first collision in ring j.

Days 14–17 also used an escape probability, but for a narrower purpose. There, the flux in the moderator was assumed to be known (1/E), and the escape probability of the rod only told us how strongly the rod shields its own resonances. It gave one number per energy for one fuel region, and that number picked the background σ₀ at which we read a table. Today nothing is assumed about the flux. We compute the flux in every ring and in every group from the neutron balance itself: where the neutrons are born, by fission and by scattering, and where they collide next. This is what solving the transport equation means here. We need it because the reaction rates in the fuel and in the water depend on how the flux changes across the cell, and Day 21 uses these fluxes to homogenize the cell so that its reaction rates are preserved.

How do we get P\_ij? A neutron born in ring i flies in a straight line until it collides. It survives a flight of optical length τ with probability e^(−τ). So P\_ij is an integral of e^(−τ) over all birth points in ring i, all flight directions, and all collision points in ring j. This is the integral form of the transport equation (Theory). In a long cylinder, every straight flight, seen from above, runs along a chord through the rings. So we compute P\_ij in three steps. Step 1 places a set of chords. Step 2 gives the integral along one chord, including the flight out of the plane. Step 3 adds up the contributions of all chords.

The starter code already imports what you need. The three kernels of Step 2 are one-line formulas, so they are given:

```python
import math
import numpy as np
from advent.helpers import annular_tracks, ki3_fast, cylinder_escape
from advent.library import wigner_seitz_radii

pair_kernel = lambda ta, tb, gap: ki3_fast(gap) - ki3_fast(gap + ta) - ki3_fast(gap + tb) + ki3_fast(gap + ta + tb)   # Step 2
self_kernel = lambda t: np.asarray(t, dtype=float) - (ki3_fast(0.0) - ki3_fast(t))   # Step 2
escape_kernel = lambda t, gap: ki3_fast(gap) - ki3_fast(gap + t)   # Step 2
```

### Step 1: The chords

In a cylinder, all directions in the plane are alike, so one family of parallel chords is enough. `annular_tracks(radii)` places them by Gauss quadrature. For each chord, it lists the rings that the chord crosses and the length in each, with the quadrature weights w (in cm) and the ring areas V\_i. The weight says how much of the cell a chord stands for. Fix the direction of the chords, and let y be the distance of a chord from the centre, measured across the chords. For a source that is uniform in space and isotropic, every value of y between −R and R is equally likely, so no chord is more probable than another per unit of y. Each chord stands for a strip of width w around its y, and w is the Gauss weight of that y. The strip has the area w times the chord length, so the sum of w · ℓ over all segments in ring i gives back the area V\_i. Near the edge of each ring the chord length changes fast with y, so the chords are placed more densely there.

### Step 2: The kernels

A neutron that also moves out of the plane travels a longer path than the chord, so each optical length becomes longer. Averaging the attenuation over the polar angle gives Day 14's Ki₃ (`ki3_fast` is a fast table of it). Take a source segment with optical length t\_a, a gap g, and a target segment t\_b, all along one chord. For a uniform source along the chord, three numbers are needed: K, the neutrons born in a that make their first collision in b; K\_self, the neutrons born in a that collide in a itself; and K\_esc, the neutrons born in a that leave through the end of the chord. They are

$$K(t_a, t_b, g) = \mathrm{Ki}_3(g) - \mathrm{Ki}_3(g + t_a) - \mathrm{Ki}_3(g + t_b) + \mathrm{Ki}_3(g + t_a + t_b),$$

$$K_\text{self}(t_a) = t_a - \big[\mathrm{Ki}_3(0) - \mathrm{Ki}_3(t_a)\big],\qquad K_\text{esc}(t_a, g) = \mathrm{Ki}_3(g) - \mathrm{Ki}_3(g + t_a).$$

These are the one-line `pair_kernel(ta, tb, gap)`, `self_kernel(t)` and `escape_kernel(t, gap)` in the starter code.

### Step 3: The collision probabilities

The energy enters P\_ij only through the total cross sections of the rings. So `collision_probabilities` works on one energy group at a time: `sigma` holds the (transport-corrected) total cross section Σ\_i,g of each ring i in one group g, and the k-meter calls the function once for each of the 38 groups. The chords stay the same in every group; only the optical lengths change.

For each chord k, compute the optical lengths of its segments, τ\_a = Σ\_i,g ℓ\_a, where segment a lies in ring i and has length ℓ\_a. Their running sum gives the gaps: g\_ab is the sum of the τ of all segments between a and b, and g\_a,end the sum from the end of a to the end of the chord. Then add up the kernels of Step 2 over all chords, each multiplied by the chord's weight w\_k, the width of the strip of the cell that the chord stands for (Step 1):

- the pair kernel for every pair of segments, a before b, into A\_ij (i the ring of a, j the ring of b);
- the self kernel of every segment into A\_ii;
- the escape kernel from every segment to the end of the chord into E\_i.

Written out, these sums are

$$A_{ij} = \sum_k w_k \sum_{\substack{a \in i,\ b \in j \\ a \text{ before } b}} K(\tau_a, \tau_b, g_{ab}),\qquad A_{ii} \mathrel{+}= \sum_k w_k \sum_{a \in i} K_\text{self}(\tau_a),\qquad E_i = \sum_k w_k \sum_{a \in i} K_\text{esc}(\tau_a, g_{a,\text{end}}).$$

This counts one direction along the chord. Averaging both directions gives

$$V_i\Sigma_i P_{ij} = \tfrac12\big(A_{ij} + A_{ji}\big)\ (i \ne j),\qquad V_i\Sigma_i P_{ii} = A_{ii},\qquad V_i\Sigma_i P_{i,\text{esc}} = E_i.$$

`np.triu_indices` gives the pairs, and `np.add.at` adds the contributions into the rings. Chords that cross fewer rings are filled up with padding segments, which have ring −1 and length 0.

```python
def collision_probabilities(tracks, sigma):
    """First-flight collision probabilities of an annular cell.

    Parameters
    ----------
    tracks : dict
        Chords from annular_tracks: rings crossed, lengths, weights
        and ring areas.
    sigma : numpy.ndarray
        Total cross section of each ring in one energy group, in 1/cm.

    Returns
    -------
    P : numpy.ndarray
        N x N array, P[i, j] = P_ij.
    P_esc : numpy.ndarray
        Escape probability of each ring through the outer surface.
    """
    pass
```

Three things must hold. Every neutron goes somewhere: Σ\_j P\_ij + P\_i,esc = 1. Reciprocity: V\_iΣ\_iP\_ij = V\_jΣ\_jP\_ji. And for one ring, P\_esc is Day 14's exact escape probability of a cylinder.

### What you should see

The k-meter closes the cell with a white boundary and iterates the multigroup balance with your P\_ij in every group (Day 20 builds both parts). Every ring gets its own flux. The thermal flux in the fuel is 0.891 of that in the water, so f drops. **k∞ = 1.4041**, 318 pcm above Day 18.

With ENDF/B-VIII.0, the same calculation gives **1.3642**.
