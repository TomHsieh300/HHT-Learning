"""Where outside data enters the library.

Every public function runs its signal (and sample times) through these two
helpers once; everything behind them trusts what it gets.
"""

from __future__ import annotations

import numpy as np


def as_signal(x, *, min_samples: int = 0) -> np.ndarray:
    """Return x as a finite 1-D float array of at least ``min_samples`` samples."""
    x = np.asarray(x, dtype=float)
    if x.ndim != 1:
        raise ValueError("x must be 1-D")
    if x.size < min_samples:
        raise ValueError(f"x needs at least {min_samples} samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("x contains NaN or inf")
    return x


def as_times(t, x: np.ndarray) -> np.ndarray:
    """Return the sample times of x: 0, 1, 2, ... when t is None, else t as finite, strictly increasing floats."""
    t = np.arange(x.size, dtype=float) if t is None else np.asarray(t, dtype=float)
    if t.shape != x.shape:
        raise ValueError("t and x must have the same shape")
    if not np.all(np.isfinite(t)):
        raise ValueError("t contains NaN or inf")
    if np.any(np.diff(t) <= 0.0):
        raise ValueError("t must be strictly increasing")
    return t
