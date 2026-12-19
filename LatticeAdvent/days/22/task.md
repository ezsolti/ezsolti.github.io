One cell repeated forever is a good model of the middle of an assembly. However, fuel assemblies are typically not uniform. For example, a 17 × 17 PWR assembly has 264 fuel pins and 25 water-filled tubes (24 guide tubes and one instrument tube). The fuel pins next to these tubes get more thermal neutrons. To compute that, the cells must be coupled. Today we couple Day 19's cylinders through their surfaces with **interface currents**, the method of legacy lattice codes, and solve a 3 × 3 cluster. With a reflected outer boundary, the cluster is repeated forever, so it is an infinite lattice. With water in the centre, one position in nine is a water hole.

Each cell is still a Wigner–Seitz cylinder of rings, but the neutrons that leave it are no longer sent back into it. They go into the neighbouring cells. So the rings inside each cell are still a 1D model, and only the coupling between the cells is 2D. In each group, the neutrons that leave a cell are one number for the whole cell. This number differs from cell to cell: the cells next to the water hole send out a different number than the corner cells. The cluster has the symmetry of a square: turning it by 90° or mirroring it on a diagonal or a middle line gives the same cluster. So there are only two kinds of fuel cell, the four cells that share a face with the hole and the four corner cells, and cells of the same kind send out the same number. Our code still solves all nine cells, which is a useful check: the symmetry must come out by itself. But each cell sends the same quarter of its neutrons through each of its four faces, whether the face points towards the hole or away from it. This is the main approximation of today (Theory, What DP0 assumes). In every group, the rings of a cell get neutrons from two kinds of source: neutrons born in its rings, and neutrons that enter through its surface.

The starter code already imports what you need. `cluster_eigenvalue` runs the outer iterations of Step 4. The one-line response of Step 1 is given:

```python
import math
import numpy as np
from advent.helpers import annular_tracks
from advent.reference.day19 import collision_probabilities
from advent.library import cluster_eigenvalue

def cell_response(P, P_esc, volumes, sigma, radius):   # Step 1
    P_s = 4 * np.asarray(volumes) * np.asarray(sigma) * np.asarray(P_esc) / (2 * math.pi * radius)
    return {"P": np.asarray(P), "esc": np.asarray(P_esc), "P_s": P_s, "P_ss": 1 - P_s.sum()}
```

### Step 1: The response of one cell

A neutron born in ring j has its first collision in ring i with probability P\_ji (Day 19), and it leaves the cell without a collision with probability P\_j,esc. A neutron that enters through the surface, with the isotropic inward distribution of Day 20, has its first collision in ring i with probability P\_s,i, or it crosses the cell without a collision with probability P\_ss:

$$P_{s,i} = \frac{4\,V_i\,\Sigma_i\,P_{i,\text{esc}}}{S},\qquad P_{ss} = 1 - \sum_i P_{s,i}.$$

In one group, these four sets of probabilities are all that we need to know about a cell. `cell_response` in the starter code collects them in a dict.

### Step 2: Passing neutrons between cells

The cylinder represents a square cell with four faces. The simplest coupling, **DP0**, shares the outgoing neutrons of a cell equally among its four faces. DP0 is short for double P₀. On each face, the angular flux is assumed to be constant over the face and isotropic, separately for the neutrons that go out and for those that come in. P₀ is the lowest, constant term of an expansion in angle, and "double" means two separate expansions, one for each direction across the face. The names DP0 and DP1 are used, for example, by [Marleau and Hébert (1992)](https://www.ans.org/pubs/journals/nse/article-23939/), who extend the DP0 approximation of the interface-current (J±) technique to DP1. The neutrons that cross a face go into the neighbour behind it. We number the cells of the cluster by their row r and column c, as in the (ny, nx) arrays of the code. The cell above cell (r, c) is (r − 1, c), and the cell to its right is (r, c + 1). Cell (r, c) receives a quarter of what each of its four neighbours sends out. On the edge of the cluster the face reflects, so a missing neighbour is replaced by the cell itself:

$$\text{in}_{r,c} = \tfrac14\big(\text{out}_{r-1,c} + \text{out}_{r+1,c} + \text{out}_{r,c-1} + \text{out}_{r,c+1}\big).$$

At the edge of the cluster the face is a reflected boundary, so the cell gets its own quarter back. `np.pad(..., mode="edge")` applies the reflection.

```python
def incoming(out):
    """Neutrons that enter each cell of a cluster, by DP0.

    Parameters
    ----------
    out : numpy.ndarray
        (ny, nx) array, the outgoing neutrons of each cell.

    Returns
    -------
    numpy.ndarray
        (ny, nx) array, the incoming neutrons of each cell.
    """
    pass
```

When all cells are the same, every cell receives through each face exactly as many neutrons as it sends out through that face: in = out. The net current through every face is then zero. This is the condition of a reflected boundary, which is often called a zero-current boundary. So nine equal cells give back Day 20's single cell with a white boundary.

### Step 3: One group of the cluster

In one group, let s\_j be the within-group scattering cross section of ring j, and q\_j all the other sources of ring j: fission and the scattering from the other groups, in neutrons per cm³ and second. Let in\_r,c and out\_r,c be the numbers of neutrons per second that enter and leave cell (r, c) through its whole surface, per cm of height (like the ring areas V\_i). They are rates through the whole surface, not currents per unit area. Then the balance of cell (r, c) is

$$\Sigma_i V_i\,\phi_i = \sum_j V_j\,(q_j + s_j\phi_j)\,P_{ji} + \text{in}_{r,c}\,P_{s,i},\qquad \text{out}_{r,c} = \sum_j V_j\,(q_j + s_j\phi_j)\,P_{j,\text{esc}} + \text{in}_{r,c}\,P_{ss}.$$

Both equations are linear in the ring fluxes and in the out\_r,c. With nine fuel cells of six rings, the unknowns are 9 × 6 ring fluxes and nine values out\_r,c, 63 in all, so one dense linear solve is enough. `incoming` applied to each column of an identity matrix gives the coupling matrix, in = W·out.

```python
def group_solve(cells, q, nx, ny):
    """Ring fluxes and outgoing currents of the cluster in one group.

    Parameters
    ----------
    cells : list of dict
        One dict per cell, row by row, with "V" (ring areas in cm^2),
        "sigma" (total, 1/cm), "self" (within-group scattering, 1/cm)
        and "resp" (from cell_response), one value per ring.
    q : list of numpy.ndarray
        The other sources of each ring of each cell.
    nx, ny : int
        Size of the cluster.

    Returns
    -------
    phi : list of numpy.ndarray
        Ring fluxes of each cell.
    out : numpy.ndarray
        (ny, nx) array, the outgoing neutrons of each cell.
    """
    pass
```

### Step 4: The outer iterations

`cluster_eigenvalue` calls your `group_solve` for every group, from the fastest down. Each call uses the fission source of the last outer iteration, and the newest fluxes of all the other groups for the scattering into the group. Below 4 eV, neutrons also scatter up in energy, so it solves the groups below 4 eV three more times. This is Gauss–Seidel over the groups, which real codes use when the matrices are too large to invert.

### What you should see

Nine equal pins give back Day 20's **k∞ = 1.4041**, with every pin at the same power. Replace the centre pin by water, and k rises to 1.4315, or +1364 pcm. The four pins next to the hole have 1.7 % more power than the mean of the eight pins (we measure the power of a pin by its production of fission neutrons). The increase in reactivity might seem counterintuitive at first, but remember that this is an infinite lattice, so removing fuel did not reduce the total fuel mass.
