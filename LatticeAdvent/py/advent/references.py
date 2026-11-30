"""The two outside answers for our pin cell, and how to compare with them.

``reference_openmc.json`` (tools/openmc_reference.py): continuous-energy
Monte Carlo of exactly our cell, square and reflective, H bound in water.
``reference_openmc_ws.json`` (the same with --wigner-seitz, when present):
the cylinder of equal area with a white boundary, the cell the days use.
The files share one layout: k_inf, four_factors (0.625 eV cut), spectrum,
micro_b, macro_per_cm, ...

Careful with the orders: ``spectrum.g38`` and ``spectrum.fine`` run from
low to high energy (as OpenMC tallies them); ``micro_b`` and ``groups_eV``
run from high to low (as the days do). The functions
here return everything fastest group first, like the days.
"""

import json
import os

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_CACHE = {}

#: Whether a file's spectrum.g38 / spectrum.fine run from low to high E.
_SPECTRUM_ASCENDING = {"openmc": True, "openmc_ws": True}

#: The group whose flux is used to put a reference spectrum on the scale
#: of ours: 1.3-2.1 eV, where every model is still the 1/E slowing down.
NORM_GROUP_TOP = 2.1


def load(code="openmc"):
    """The reference file of ``code`` ("openmc" or "openmc_ws") as a dict,
    or None if it has not been computed (the site then shows no comparison)."""
    if code not in _CACHE:
        path = os.path.join(_HERE, f"reference_{code}.json")
        try:
            with open(path) as f:
                _CACHE[code] = json.load(f)
        except (OSError, ValueError):
            _CACHE[code] = None
    return _CACHE[code]


def factors(ref):
    """The four factors of a reference file plus the product eps * p.

    The files define them with a 0.625 eV cut, counting everything:
    eps = all nu-fissions / thermal nu-fissions (so U-235 fissions above
    0.625 eV are in eps) and p = thermal absorptions / all absorptions (so
    U-235's epithermal absorption is in p). The days use the textbook
    split, eps from fast U-238 fission and p from U-238 resonances only.
    eps and p alone therefore disagree by 20 %; their product, and f and
    eta, compare like with like."""
    f = {k: float(v) for k, v in ref["four_factors"].items()}
    f["eps_p"] = f["epsilon"] * f["p"]
    return f


def k_inf(ref):
    """k-inf of a reference file (a number or {"value", "std"})."""
    k = ref["k_inf"]
    return float(k["value"] if isinstance(k, dict) else k)


def cell_spectrum(code="openmc", fine=False):
    """Flux per unit lethargy of the whole cell, fuel and water averaged by
    area (the days smear the cell into one mixture).

    Args:
        code: "openmc" or "openmc_ws".
        fine: the 600 fine bins instead of the 38 advent groups.

    Returns:
        (bounds, phi): boundaries in eV, high to low, and one value per
        group, or None if the file is missing.
    """
    ref = load(code)
    if ref is None:
        return None
    sp = ref["spectrum"]
    a = ref["areas_cm2"]
    key = "fine" if fine else "g38"
    if key not in sp:
        return None
    phi = ((np.asarray(sp[key]["fuel"]) * a["fuel"]
            + np.asarray(sp[key]["water"]) * a["water"])
           / (a["fuel"] + a["water"]))
    if fine:
        bounds = np.sort(np.asarray(sp["fine_bounds"], dtype=float))
    else:
        bounds = np.sort(np.asarray(ref["groups_eV"], dtype=float))
    if _SPECTRUM_ASCENDING.get(code, True):
        phi = phi[::-1]
    return bounds[::-1], phi


def scaled_spectrum(bounds, phi, code="openmc", fine=False):
    """The reference cell spectrum scaled to agree with ``phi`` (per unit
    lethargy on ``bounds``, high to low) in the 1.3-2.1 eV group.

    Returns (bounds, phi) of the reference, or None if it is missing."""
    got = cell_spectrum(code)
    if got is None:
        return None
    rb, rp = got
    j = int(np.argmin(np.abs(np.asarray(bounds) - NORM_GROUP_TOP)))
    jr = int(np.argmin(np.abs(rb - NORM_GROUP_TOP)))
    scale = float(np.asarray(phi)[j]) / float(rp[jr])
    if fine:
        got = cell_spectrum(code, fine=True)
        if got is None:
            return None
        rb, rp = got
    return rb, rp * scale


def effective_xs(nuclide, reaction, region="fuel", code="openmc"):
    """Effective group cross section (b), reaction rate over flux in
    ``region``, 38 groups fastest first; None if the file is missing.
    Reactions: total, absorption, fission, nu-fission, (n,gamma),
    elastic, scatter."""
    ref = load(code)
    if ref is None:
        return None
    return np.asarray(ref["micro_b"][region][nuclide][reaction], dtype=float)
