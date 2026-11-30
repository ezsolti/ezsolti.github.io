"""Simplified evaluation, physical constants and the default pin cell."""

import copy
import json
import os

#: Avogadro's number in 1/(b*cm) units: atoms/mol * 1e-24 cm^2/b.
AVOGADRO = 0.6022140857
#: Boltzmann constant (eV/K).
K_BOLTZMANN = 8.617333262e-5
#: Wavenumber constant: k[1e12/cm] = C_K * awr/(awr+1) * sqrt(E[eV]).
C_K = 2.196771e-3

_HERE = os.path.dirname(os.path.abspath(__file__))
_CACHE = {}

with open(os.path.join(_HERE, "cell.json")) as _f:
    #: Default cell: VERA-type pellet in a 1.26 cm square pitch, no cladding,
    #: hot full power. Values, units and descriptions live in ``cell.json``
    #: (also read by the site's intro page).
    DEFAULT_CELL = {k: v["value"] for k, v in json.load(_f).items()}


def load_evaluation(path=None):
    """Return the simplified evaluation (dict), cached after the first read.

    Args:
        path: JSON file; defaults to ``evaluation.json`` next to this module.
    """
    path = path or os.path.join(_HERE, "evaluation.json")
    if path not in _CACHE:
        with open(path) as f:
            _CACHE[path] = json.load(f)
    return _CACHE[path]


def default_cell(**changes):
    """Return a fresh copy of :data:`DEFAULT_CELL` with ``changes`` applied."""
    cell = copy.deepcopy(DEFAULT_CELL)
    unknown = set(changes) - set(cell)
    if unknown:
        raise KeyError(f"unknown cell parameters: {sorted(unknown)}")
    cell.update(changes)
    return cell
