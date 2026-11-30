"""Checks run on the reader's functions.

Each ``dayNN`` module exposes ``run(ns)`` and ``kmeter(ns)``. ``ns`` maps
function names to the reader's callables (their notebook namespace). A check
is a property the correct implementation must have (a conservation law, a
limit, a closed-form value) or a comparison with the reference solution on
inputs the reader does not see.
"""

import functools
import traceback


class CheckFailed(AssertionError):
    """A check's condition does not hold; the message says what was seen."""


def require(cond, message):
    """Raise :class:`CheckFailed` with ``message`` unless ``cond``."""
    if not cond:
        raise CheckFailed(message)


def close(a, b, rtol, what):
    """Require |a-b| <= rtol |b| elementwise; the message names ``what``.

    Scalars are compared without numpy (Day 1 runs before numpy is needed).
    """
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        err = abs(a - b) / max(abs(b), 1e-300)
        require(err <= rtol, f"{what}: {a:.8g} vs expected {b:.8g} "
                f"(relative error {err:.1e} > {rtol:.0e})")
        return
    import numpy as np
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    if a.shape != b.shape:
        raise CheckFailed(f"{what}: shape {a.shape}, expected {b.shape}")
    err = np.abs(a - b) / np.maximum(np.abs(b), 1e-300)
    i = int(np.argmax(err))
    require(err.flat[i] <= rtol,
            f"{what}: {a.flat[i]:.8g} vs expected {b.flat[i]:.8g} "
            f"(relative error {err.flat[i]:.1e} > {rtol:.0e})")


def run_all(checks, ns):
    """Run ``checks`` [(title, fn(ns))] and collect results.

    Returns:
        list of ``{"name", "ok", "detail"}``; ``detail`` is the failure
        message, or the last line of an unexpected exception.
    """
    returned_none = []
    ns = _watch_none(ns, returned_none)
    out = []
    for title, fn in checks:
        returned_none.clear()
        try:
            fn(ns)
            out.append({"name": title, "ok": True, "detail": ""})
            continue
        except CheckFailed as exc:
            detail = str(exc)
        except Exception as exc:  # reader's code raised
            tb = traceback.format_exception_only(type(exc), exc)[-1].strip()
            detail = f"your code raised {tb}"
        if returned_none:
            # The usual cause on a fresh starter: a stub still ends in pass.
            detail = (f"{returned_none[0]}() returned None "
                      f"(not written yet, or a missing return)")
        out.append({"name": title, "ok": False, "detail": detail})
    return out


def _watch_none(ns, log):
    """Copy of ``ns`` whose reader-defined functions append their name to
    ``log`` when they return None, so a failure can name the unfinished
    function instead of the TypeError it causes downstream."""
    def wrap(name, f):
        @functools.wraps(f)
        def watched(*args, **kwargs):
            result = f(*args, **kwargs)
            if result is None and name not in log:
                log.append(name)
            return result
        return watched
    return {name: wrap(name, f)
            if callable(f) and getattr(f, "__module__", None) == "__reader__"
            else f for name, f in ns.items()}


def missing(ns, names):
    """Names in ``names`` that the reader has not defined (or not callable)."""
    return [n for n in names if not callable(ns.get(n))]
