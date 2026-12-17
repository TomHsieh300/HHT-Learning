"""Natural cubic spline, written from scratch with NumPy only.

EMD builds its upper/lower envelopes by interpolating the local extrema with a
cubic spline. SciPy is deliberately not used so that every step is visible.

The one Python loop that dominates the cost on noisy signals, the tridiagonal
solve, can optionally be compiled with numba: set the environment variable
HHT_NUMBA=1. The compiled function is the same code, compiled without
fastmath so floating-point operations keep their order. That is a property of
the compiler, not a guarantee of this package: tests/test_spline_accel.py
asserts array_equal between the two paths, so run it on a platform you rely
on. The path is opt-in because importing numba and compiling take about a
second, which is more than a short decomposition costs.
"""

from __future__ import annotations

import os

import numpy as np

_compiled = None  # the numba-compiled _thomas, built on first use when HHT_NUMBA=1


def _thomas(a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray) -> np.ndarray:
    """Thomas algorithm for a tridiagonal system (the reference implementation).

    Row i reads  a[i]*x[i-1] + b[i]*x[i] + c[i]*x[i+1] = d[i].
    a[0] and c[-1] are ignored.
    """
    n = b.size
    cp = np.empty(n)
    dp = np.empty(n)
    cp[0] = c[0] / b[0]
    dp[0] = d[0] / b[0]
    for i in range(1, n):
        denom = b[i] - a[i] * cp[i - 1]
        cp[i] = c[i] / denom
        dp[i] = (d[i] - a[i] * dp[i - 1]) / denom
    x = np.empty(n)
    x[-1] = dp[-1]
    for i in range(n - 2, -1, -1):
        x[i] = dp[i] - cp[i] * x[i + 1]
    return x


def _solve_tridiagonal(a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray) -> np.ndarray:
    """Solve a tridiagonal system with _thomas, compiled by numba when HHT_NUMBA=1."""
    global _compiled
    if os.environ.get("HHT_NUMBA") != "1":
        return _thomas(a, b, c, d)
    if _compiled is None:
        try:
            from numba import njit
        except ImportError as exc:
            raise ImportError("HHT_NUMBA=1 needs numba: pip install numba") from exc
        _compiled = njit(cache=True)(_thomas)
    return _compiled(a, b, c, d)


def natural_cubic_spline(xk, yk, xq) -> np.ndarray:
    """Evaluate the natural cubic spline through (xk, yk) at xq.

    "Natural" means the second derivative is zero at both end knots. Outside
    [xk[0], xk[-1]] the end segments are extended (callers should avoid that
    by padding the knots, which is what the EMD boundary extension does).

    Parameters
    ----------
    xk : strictly increasing knot positions, at least 2.
    yk : knot values.
    xq : query positions.
    """
    xk = np.asarray(xk, dtype=float)
    yk = np.asarray(yk, dtype=float)
    xq = np.asarray(xq, dtype=float)
    n = xk.size
    if n < 2 or yk.size != n:
        raise ValueError("need at least 2 knots and len(xk) == len(yk)")

    h = np.diff(xk)
    if np.any(h <= 0):
        raise ValueError("knot positions must be strictly increasing")

    # M[i] = second derivative at knot i; natural ends: M[0] = M[-1] = 0.
    m = np.zeros(n)
    if n >= 3:
        slope = np.diff(yk) / h
        sub = h[:-1].copy()
        diag = 2.0 * (h[:-1] + h[1:])
        sup = h[1:].copy()
        rhs = 6.0 * (slope[1:] - slope[:-1])
        m[1:-1] = _solve_tridiagonal(sub, diag, sup, rhs)

    i = np.clip(np.searchsorted(xk, xq, side="right") - 1, 0, n - 2)
    hi = h[i]
    a = (xk[i + 1] - xq) / hi
    b = (xq - xk[i]) / hi
    return a * yk[i] + b * yk[i + 1] + ((a**3 - a) * m[i] + (b**3 - b) * m[i + 1]) * hi**2 / 6.0
