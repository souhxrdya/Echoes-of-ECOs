"""Small compatibility helpers (the library pins NumPy 1.26, where ``numpy.trapezoid`` does not exist)."""
from __future__ import annotations

import numpy as np

_TRAPEZOID = getattr(np, "trapezoid", None) or np.trapz


def trapezoid(y, x=None, dx=1.0, axis=-1):
    """``numpy.trapezoid`` on NumPy >= 2, ``numpy.trapz`` before."""
    return _TRAPEZOID(y, x=x, dx=dx, axis=axis)
