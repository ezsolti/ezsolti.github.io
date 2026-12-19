Yesterday, we have tricked you a little, since the k-infinity estimate needed two functions, which were not described, but given. Today we will however explore these. As on Day 19, the cell is the Wigner–Seitz cylinder of radius R, with three fuel rings and three water rings. The first function closes the boundary of the cell. The P\_ij that you computed on Day 19 are first-flight probabilities. They follow a neutron only until its first collision or until it reaches the outer surface, as if the cylinder stood alone. They do not describe what happens to the neutrons that leave. Yesterday's k-meter already closed the boundary with a given function, so no neutron was lost, and today you write that function yourself. In the lattice, a neutron that leaves our cell enters a neighbouring cell. In an infinite lattice of identical cells, as many neutrons enter our cell from its neighbours as leave it, in every energy group. The second function solves the neutron balance of the cell by iteration. The scattering and fission sources depend on the fluxes, and the fluxes depend on the sources. k is the number for which this balance has a non-zero solution.

The starter code already imports what you need. `collision_probabilities` is Day 19's. The one-line formula of Step 1 is given:

```python
import math
import numpy as np
from advent.helpers import annular_tracks
from advent.library import wigner_seitz_radii, micro_ours
from advent.reference.day19 import collision_probabilities
from advent.checks.day19 import regions

surface_collisions = lambda volumes, sigma, P_esc, radius: 4 * np.asarray(volumes) * np.asarray(sigma) * np.asarray(P_esc) / (2 * math.pi * radius)   # Step 1
```

### Step 1: Neutrons that come in

With a **white boundary**, every neutron that leaves the cell comes back in through the surface. It enters at a random point of the surface, with the directions of an isotropic flux: the number of neutrons that enter at an angle θ to the inward normal is proportional to cos θ. In which ring does such a neutron have its first collision? Reciprocity gives the answer from Day 19's escape probabilities, without new chords (Theory). With S = 2πR the perimeter of the cell,

$$P_{s,i} = \frac{4\,V_i\,\Sigma_i\,P_{i,\text{esc}}}{S},\qquad P_{ss} = 1 - \sum_i P_{s,i}.$$

P\_s,i is the probability that a neutron that enters through the surface has its first collision in ring i. P\_ss is the probability that it crosses the cell without a collision and leaves again. V\_i is the area of ring i (its volume per cm of height), Σ\_i its total cross section, and P\_i,esc its escape probability from Day 19. P\_s,i is the one-line `surface_collisions(volumes, sigma, P_esc, radius)` in the starter code.

### Step 2: Close the boundary

A neutron born in ring i can have its first collision in ring j in several ways. It can collide in j on its first flight. It can also escape, come back through the surface and collide in j. It can escape, come back, cross the cell without a collision, escape again, come back and then collide in j, and so on. Each crossing without a collision adds a factor P\_ss. The sum 1 + P\_ss + P\_ss² + … is 1/(1 − P\_ss) = 1/Σ\_k P\_s,k, so the collision probabilities of the closed cell are

$$P^w_{ij} = P_{ij} + \frac{P_{i,\text{esc}}\,P_{s,j}}{\sum_k P_{s,k}}.$$

`np.outer` gives the second term for all i and j at once.

```python
def white_boundary(P, P_esc, volumes, sigma, radius):
    """Collision probabilities of a cell closed by a white surface.

    Parameters
    ----------
    P : numpy.ndarray
        N x N first-flight collision probabilities from Day 19.
    P_esc : numpy.ndarray
        Escape probability of each ring.
    volumes : numpy.ndarray
        Ring areas V_i in cm^2.
    sigma : numpy.ndarray
        Total cross section of each ring in 1/cm.
    radius : float
        Outer radius of the cell in cm.

    Returns
    -------
    numpy.ndarray
        N x N array, P^w[i, j].
    """
    pass
```

Now every neutron collides somewhere in the cell, so Σ\_j P^w\_ij = 1. Reciprocity still holds: V\_i Σ\_i P^w\_ij = V\_j Σ\_j P^w\_ji.

### Step 3: The balance as two operators

In every ring i and group g, the collision rate is built from the neutrons emitted in all rings j of the cell, by scattering or by fission. Ring j emits Q\_j,g V\_j neutrons, and the share P^w\_ji,g of them has its next collision in ring i. The collision rate in ring i is the sum of these contributions over all rings j, including j = i. As on Day 19, the flux is constant inside each ring and every source emits isotropically. The scattering data are transport-corrected (Day 18), so isotropic scattering is a good approximation. Q\_j,g is the number of neutrons emitted per unit volume in ring j and group g, by scattering and by fission:

$$\Sigma_{i,g}V_i\,\phi_{i,g} = \sum_j V_j\,P^w_{ji,g}\,Q_{j,g},\qquad Q_{j,g} = \sum_h \Sigma_{s,j}(h\to g)\,\phi_{j,h} + \frac{\chi_g}{k}\sum_h \nu\Sigma_{f,j,h}\,\phi_{j,h}.$$

Put all the unknowns φ\_i,g into one vector, with index i·G + g. Here G = 38 is the number of groups, and i = 0, …, N − 1 numbers the N = 6 rings. Then the balance reads φ = Mφ + Fφ/k, with M the scattering operator and F the fission operator. The element of M in row (i, g) and column (j, h) is

$$M_{(i,g),(j,h)} = \frac{V_j\,P^w_{ji,g}}{\Sigma_{i,g}\,V_i}\,\Sigma_{s,j}(h\to g),$$

and F is the same with χ\_g νΣ\_f,j,h in place of Σ\_s,j(h→g). The first argument of `cell_operators`, `regions`, carries the cross sections of the cell. It is a Python list with one dict per ring, ordered from the centre outwards, so `regions[j]` holds the data of ring j. The starter builds this list for you with `regions(micro_ours())`: the three fuel rings get Day 18's fuel data and the three water rings get Day 18's water data, both already transport-corrected. Each dict has the keys "total", "nu\_fission" and "absorption", which are arrays of length G in 1/cm, and "scatter", a G × G array whose entry \[h, g\] is Σ\_s(h→g). Call `collision_probabilities` and `white_boundary` once per group. It is easiest to fill M and F as arrays of shape (N, G, N, G) and reshape them at the end. There are N × G = 6 × 38 = 228 unknowns, so dense matrices are fine.

```python
def cell_operators(regions, tracks, chi, collision_probabilities):
    """Scattering and fission operators of the closed cell.

    Parameters
    ----------
    regions : list of dict
        Group data of each ring, as from Day 18's region_library.
    tracks : dict
        Chords from annular_tracks, with "volumes" and "radii".
    chi : numpy.ndarray
        Fission spectrum, one value per group.
    collision_probabilities : callable
        Day 19's function, (tracks, sigma) -> (P, P_esc).

    Returns
    -------
    M : numpy.ndarray
        (N G) x (N G) scattering operator, index i * G + g.
    F : numpy.ndarray
        (N G) x (N G) fission operator, same index.
    """
    pass
```

### Step 4: Power iteration

Solve the scattering part exactly. Let φ⁽ⁿ⁾ be the flux of fission generation n. Its fission source is Fφ⁽ⁿ⁾/k, and the flux of the next generation, after all its scattering, solves (I − M)φ⁽ⁿ⁺¹⁾ = Fφ⁽ⁿ⁾/k. So φ⁽ⁿ⁺¹⁾ = Aφ⁽ⁿ⁾/k, with A = (I − M)⁻¹F. k is the ratio of the neutron production in two successive generations, with the production weights w\_i,g = V\_i νΣ\_f,i,g. Dividing by this k keeps the amplitude of the flux fixed: the total production w·φ is the same in every generation, and only the shape of the flux changes until it converges. Start from a flat flux, φ⁽⁰⁾ = 1, and in each step first compute Aφ⁽ⁿ⁾, then k, then φ⁽ⁿ⁺¹⁾:

$$k = \frac{w\cdot A\phi^{(n)}}{w\cdot \phi^{(n)}},\qquad \phi^{(n+1)} = \frac{A\phi^{(n)}}{k}.$$

Stop when k changes by less than `tol`.

```python
def power_iteration(M, F, w, tol=1e-9, max_it=500):
    """Fundamental mode of phi = M phi + F phi / k.

    Parameters
    ----------
    M, F : numpy.ndarray
        The operators from cell_operators.
    w : numpy.ndarray
        Production weights V_i nuSigma_f,i,g, flattened as i * G + g.
    tol : float, optional
        Stop when k changes by less than this.
    max_it : int, optional
        Largest number of iterations.

    Returns
    -------
    k : float
        The multiplication factor.
    phi : numpy.ndarray
        The flux vector, index i * G + g.
    history : list of float
        k after every iteration.
    """
    pass
```

Each iteration multiplies the error in k by the **dominance ratio**: the second largest eigenvalue of A divided by the largest one. Two checks test your code. First, no neutron leaks out of the closed cell, so k equals production divided by absorption. Second, if all rings hold the same material, the cell is Day 18's infinite medium: k is Day 18's k, and the flux is the same in every ring.

### What you should see

The same k as yesterday, **1.4041** with our data and **1.3642** with ENDF/B-VIII.0, but now you wrote every part. With tol = 10⁻⁹ the iteration stops after four steps: the last step changes k by less than 10⁻¹⁰. Theory explains why one cell converges so fast, and why a whole core would not.
