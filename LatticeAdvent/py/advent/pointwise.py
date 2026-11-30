"""Pointwise cross sections of the whole evaluation (provided from Day 4 on).

Days 2 and 3 build the resolved resonances. From Day 4 on the calendar needs
every nuclide over the full energy range, so this module stitches them
together with the smooth tables of the evaluation:

* below ``smooth_from``: SLBW (Day 2 at 0 K, Day 3 when T > 0) with its
  potential scattering and 1/v background; no inelastic scattering;
* from ``smooth_from`` up: the ``smooth`` table, linear in ln E.
"""

import numpy as np

from .helpers import resonance_grid
from .helpers import linearize
from .reference.day02 import slbw
from .reference.day03 import slbw_doppler

REACTIONS = ("capture", "fission", "elastic", "inelastic")


def smooth_xs(nuc, energy):
    """Smooth-table cross sections at ``energy`` (linear in ln E, clamped)."""
    table = np.asarray(nuc["smooth"], dtype=float)
    lne = np.log(np.asarray(energy, dtype=float))
    return {r: np.interp(lne, np.log(table[:, 0]), table[:, k + 1])
            for k, r in enumerate(REACTIONS)}


def pointwise(nuc, energy, temperature=0.0):
    """All reactions of ``nuc`` at ``energy`` (eV) and ``temperature`` (K).

    Returns:
        dict of numpy arrays: capture, fission, elastic, inelastic, total.
    """
    e = np.asarray(energy, dtype=float)
    low = e < nuc["smooth_from"]
    out = {r: np.zeros_like(e) for r in REACTIONS}
    if np.any(low):
        res = (slbw_doppler(e[low], nuc, temperature) if temperature > 0
               else slbw(e[low], nuc))
        for r in ("capture", "fission", "elastic"):
            out[r][low] = res[r]
    if np.any(~low):
        sm = smooth_xs(nuc, e[~low])
        for r in REACTIONS:
            out[r][~low] = sm[r]
    out["total"] = sum(out[r] for r in REACTIONS)
    return out


def fine_grid(data, temperature=0.0, e_min=None, e_max=None, per_decade=200,
              extra=(0.5,), tol=1e-3):
    """Energy grid for every nuclide of ``data``, containing every group
    boundary (and the energies in ``extra``) exactly.

    Group averages on this grid can use plain masks ``lo <= E <= hi``: no
    point has to be interpolated at a boundary. In the resolved range the
    grid is linearized (Day 2): capture, fission and elastic of every
    resonant nuclide at ``temperature`` interpolate linearly to ``tol``
    (None: no linearization).
    """
    bounds = np.asarray(data["groups"], dtype=float)
    e_min = e_min or bounds.min()
    e_max = e_max or bounds.max()
    parts = [bounds, np.asarray(extra, dtype=float),
             np.geomspace(e_min, e_max,
                          int(per_decade * np.log10(e_max / e_min)) + 1)]
    for nuc in data["nuclides"].values():
        if nuc["resonances"]:
            top = min(nuc["smooth_from"], e_max)
            parts.append(resonance_grid(nuc, e_min, top, temperature))
    e = np.unique(np.concatenate(parts))
    e = e[(e >= e_min) & (e <= e_max)]
    if tol:
        for nuc in data["nuclides"].values():
            if not nuc["resonances"]:
                continue
            low = e[e < nuc["smooth_from"]]
            if len(low) < 2:
                continue

            def rows(x, nuc=nuc):
                p = pointwise(nuc, x, temperature)
                return np.vstack([p["capture"], p["fission"], p["elastic"]])
            e = np.union1d(e, linearize(rows, low, tol))
    return e
