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
    spacing = np.diff(t)
    if np.any(spacing <= 0.0):
        raise ValueError("t must be strictly increasing")
    if not np.all(np.isfinite(spacing)):
        raise ValueError("t spans more than the float64 range")
    return t


def unit_exponent(size: float) -> int:
    """The e for which size * 2**-e lies in [1, 2); 0 when size is 0.

    Multiplying by a power of two is exact, so a decomposition run on x * 2**-e and scaled back by 2**e gives
    the same bits as one run on x wherever x neither overflows nor underflows, and also works where it would.
    """
    return 0 if size == 0.0 else int(np.frexp(size)[1]) - 1


def in_units(x: np.ndarray, t: np.ndarray) -> tuple[np.ndarray, np.ndarray, int]:
    """x scaled to a peak in [1, 2) and t to a median spacing in [1, 2), both by powers of two; and the exponent
    that scales the IMFs of the scaled x back. EMD does not depend on these units, its arithmetic does."""
    ex = unit_exponent(float(np.max(np.abs(x)))) if x.size else 0
    et = unit_exponent(float(np.median(np.diff(t)))) if t.size > 1 else 0
    return np.ldexp(x, -ex), np.ldexp(t, -et), ex
