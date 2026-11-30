"""Figure specs for the day pages (drawn by site/assets/plot.js).

A spec is a plain dict, JSON-serialisable:
``{title, xlabel, ylabel, logx, logy, xlim, ylim, series: [...]}``; each
series is ``{name, style, x, y}`` (``labels`` for bars, ``z`` for a
heatmap). Long series are
thinned with min-max buckets so resonance peaks survive.
"""

import math
import textwrap

#: At most this many points per line series (after clipping to xlim).
MAX_POINTS = 3000


def _floats(v):
    """Plain floats, 6 significant digits (keeps the JSON small); NaN and
    inf become None (JSON null), which plot.js leaves out as a gap."""
    out = []
    for t in v:
        t = float(t)
        out.append(float(f"{t:.6g}") if math.isfinite(t) else None)
    return out


def _thin(x, y, n=MAX_POINTS):
    """Keep the min and max point of each of n/2 buckets, and both ends."""
    if len(x) <= n:
        return list(x), list(y)
    size = math.ceil(2 * len(x) / n)
    xs, ys = [], []
    for k in range(0, len(x), size):
        idx = range(k, min(k + size, len(x)))
        lo = min(idx, key=lambda i: math.inf if y[i] is None else y[i])
        hi = max(idx, key=lambda i: -math.inf if y[i] is None else y[i])
        for i in sorted({lo, hi}):
            xs.append(x[i])
            ys.append(y[i])
    if xs[-1] != x[-1]:
        xs.append(x[-1])
        ys.append(y[-1])
    return xs, ys


def line(x, y, name=None, xlim=None, dash=False):
    """Line series; with ``xlim`` only the points inside it are kept."""
    try:
        nx, ny = len(x), len(y)
    except TypeError:
        raise ValueError(f"plot: {name!r} needs one y value per x value, "
                         f"got {type(y).__name__}") from None
    if nx != ny:
        raise ValueError(f"plot: {name!r} has {ny} y values for {nx} x values")
    x, y = _floats(x), _floats(y)
    if xlim:
        keep = [i for i, v in enumerate(x)
                if v is not None and xlim[0] <= v <= xlim[1]]
        x, y = [x[i] for i in keep], [y[i] for i in keep]
    x, y = _thin(x, y)
    return {"name": name, "style": "line", "x": x, "y": y, "dash": dash}


def steps(bounds, values, name=None, dash=False):
    """Group data as a staircase: ``bounds`` has one more entry than values."""
    return {"name": name, "style": "step", "x": _floats(bounds),
            "y": _floats(values), "dash": dash}


def dots(x, y, name=None):
    """Markers only."""
    return {"name": name, "style": "dots", "x": _floats(x), "y": _floats(y)}


def bars(labels, values, name=None):
    """Categorical bars (one series per figure)."""
    return {"name": name, "style": "bars", "labels": [str(s) for s in labels],
            "x": list(range(len(values))), "y": _floats(values)}


def heatmap(matrix, name=None, decades=6, mark=None, unit=""):
    """A matrix as a grid of cells, row 0 at the top (a transfer matrix:
    row = from group, column = to group). Colour is log10 of the value over
    ``decades`` decades below the largest; zero entries stay blank.
    ``mark``: an index drawn as a dashed line across rows and columns (e.g.
    the first thermal group); ``unit`` labels the colour bar."""
    rows = [_floats(r) for r in matrix]
    if len({len(r) for r in rows}) > 1:
        raise ValueError(f"heatmap {name!r}: rows of different length")
    rows = [[v if v is not None and v > 0 else None for v in r] for r in rows]
    return {"name": name, "style": "heatmap", "z": rows, "x": [], "y": [],
            "decades": int(decades), "mark": mark, "unit": unit}


def figure(title, xlabel, ylabel, series, logx=False, logy=False, xlim=None,
           ylim=None, about=None, recipe=None):
    """Assemble a figure spec.

    ``about``: one or two sentences (Markdown) on what is plotted and what
    to look for, shown under the figure. ``recipe``: a few lines of code
    that compute the same quantities from the reader's functions and draw
    them with ``plot``, meant to be pasted into the Try-it part (styling
    stays out of it).
    """
    return {"title": title, "xlabel": xlabel, "ylabel": ylabel,
            "logx": bool(logx), "logy": bool(logy),
            "xlim": _floats(xlim) if xlim else None,
            "ylim": _floats(ylim) if ylim else None, "series": series,
            "about": about,
            "recipe": textwrap.dedent(recipe).strip() if recipe else None}


def _is_matrix(c):
    """True for a list of lists or a 2-D array."""
    try:
        return len(c) > 0 and hasattr(c[0], "__len__")
    except TypeError:
        return False


def reader_plot(x, curves, logx=False, logy=False, title=None, xlabel=None,
                ylabel=None, xlim=None, ylim=None):
    """The ``plot`` of the code box, as a figure spec.

    ``curves`` maps a label to y values against ``x``, or to an (x, y)
    pair of its own, so different grids share one figure. y with one value
    fewer than x is group data (x = boundaries), drawn as steps; x made of
    strings gives bars. A 2-D array (a matrix) is drawn as a heatmap,
    row = from, column = to; x is then ignored.
    """
    series = []
    for name, c in curves.items():
        if not isinstance(c, tuple) and _is_matrix(c):
            series.append(heatmap(c, name))
            continue
        xs, ys = c if isinstance(c, tuple) else (x, c)
        xs, ys = list(xs), list(ys)
        if xs and isinstance(xs[0], str):
            series.append(bars(xs, ys, name))
        elif len(xs) == len(ys) + 1:
            series.append(steps(xs, ys, name))
        else:
            series.append(line(xs, ys, name))
    return figure(title, xlabel, ylabel, series, logx=logx, logy=logy,
                  xlim=xlim, ylim=ylim)


def reference_spectrum(bounds, phi):
    """Dashed steps of the outside answers for the cell spectrum (OpenMC
    on the real cell and on the Wigner-Seitz cylinder), scaled to agree with ``phi`` (per
    unit lethargy on ``bounds``, high to low) at 1.3-2.1 eV. Empty when
    no reference file is present, so a figure never depends on one."""
    from . import references
    out = []
    for code, label in (("openmc", "OpenMC (real cell)"),
                        ("openmc_ws", "OpenMC (Wigner–Seitz cell)")):
        got = references.scaled_spectrum(bounds, phi, code)
        if got is not None:
            out.append(steps(*got, label, dash=True))
    return out
