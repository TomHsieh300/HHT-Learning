"""Natural cubic spline, written from scratch with NumPy only.

EMD builds its upper/lower envelopes by interpolating the local extrema with a
cubic spline. SciPy is deliberately not used so that every step is visible.

The two steps that dominate the cost, the tridiagonal solve (a Python loop) and
the evaluation of the spline at every sample, can optionally be compiled with
numba: set the environment variable HHT_NUMBA=1. The compiled function is the same code, compiled without
fastmath so floating-point operations keep their order. That is a property of
the compiler, not a guarantee of this package: the two paths agree to
rounding everywhere tested, and bit for bit on the development machine but not
on the GitHub runner (the evaluation differs in the last bit or two), so
tests/test_spline_accel.py demands only agreement to rounding unless
HHT_ACCEL_EXACT=1 is set, which is the test to run on a platform you rely on. The path is opt-in because importing numba and compiling take about a
second, which is more than a short decomposition costs.
"""

from __future__ import annotations

import math
import os

import numpy as np
from numpy.typing import ArrayLike

from ._input import as_signal
from ._kernels import KNOTS_COUNT, KNOTS_ORDER, open_kernels

_compiled = None  # the numba-compiled _thomas, built on first use when HHT_NUMBA=1
_compiled_eval = None  # the numba-compiled _eval_sorted, likewise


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


def _numba_requested() -> bool:
    return os.environ.get("HHT_NUMBA") == "1"


def _njit():
    """numba.njit, or an ImportError that says why numba was needed."""
    try:
        from numba import njit
    except ImportError as exc:
        raise ImportError("HHT_NUMBA=1 needs numba: pip install numba") from exc
    return njit


def _solve_tridiagonal(a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray) -> np.ndarray:
    """Solve a tridiagonal system with _thomas, compiled by numba when HHT_NUMBA=1."""
    global _compiled
    if not _numba_requested():
        return _thomas(a, b, c, d)
    if _compiled is None:
        _compiled = _njit()(cache=True)(_thomas)
    return _compiled(a, b, c, d)


def _second_derivatives(yk: np.ndarray, h: np.ndarray) -> np.ndarray:
    """M[i], the second derivative of the natural spline at knot i (zero at both ends)."""
    n = yk.size
    m = np.zeros(n)
    if n >= 3:
        slope = np.diff(yk) / h
        sub = h[:-1].copy()
        diag = 2.0 * (h[:-1] + h[1:])
        sup = h[1:].copy()
        rhs = 6.0 * (slope[1:] - slope[:-1])
        m[1:-1] = _solve_tridiagonal(sub, diag, sup, rhs)
    return m


def _evaluate(xk, yk, m, h, xq) -> np.ndarray:
    """The spline at xq, given the knots, their second derivatives m and the knot spacings h."""
    i = np.clip(np.searchsorted(xk, xq, side="right") - 1, 0, xk.size - 2)
    hi = h[i]
    a = (xk[i + 1] - xq) / hi
    b = (xq - xk[i]) / hi
    return a * yk[i] + b * yk[i + 1] + ((a**3 - a) * m[i] + (b**3 - b) * m[i + 1]) * hi**2 / 6.0


def _eval_sorted(xk, yk, m, h, xq):
    """_evaluate as one loop, for queries in increasing order (what numba compiles).

    The interval of each query is found by moving on from the previous one instead
    of searching, and a**3 is math.pow(a, 3.0): that is what NumPy computes for
    `a**3`, whereas a*a*a rounds differently in the last bit.
    """
    n = xk.size
    out = np.empty(xq.size)
    i = 0
    for j in range(xq.size):
        q = xq[j]
        while i < n - 2 and xk[i + 1] <= q:
            i += 1
        hh = h[i]
        a = (xk[i + 1] - q) / hh
        b = (q - xk[i]) / hh
        out[j] = (
            a * yk[i]
            + b * yk[i + 1]
            + ((math.pow(a, 3.0) - a) * m[i] + (math.pow(b, 3.0) - b) * m[i + 1]) * (hh * hh) / 6.0
        )
    return out


def _evaluate_compiled(xk, yk, m, h, xq):
    global _compiled_eval
    if _compiled_eval is None:
        _compiled_eval = _njit()(cache=True)(_eval_sorted)
    return _compiled_eval(xk, yk, m, h, xq)


def natural_cubic_spline(xk: ArrayLike, yk: ArrayLike, xq: ArrayLike) -> np.ndarray:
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
    xk = as_signal(xk, name="xk")
    yk = as_signal(yk, name="yk")
    xq = np.asarray(xq, dtype=float)
    if not np.all(np.isfinite(xq)):
        raise ValueError("xq contains NaN or inf")
    if xk.size < 2 or yk.size != xk.size:
        raise ValueError(KNOTS_COUNT)
    if np.any(np.diff(xk) <= 0.0):
        raise ValueError(KNOTS_ORDER)
    return open_kernels().spline(xk, yk, xq)


def reference_spline(xk: np.ndarray, yk: np.ndarray, xq: np.ndarray) -> np.ndarray:
    """natural_cubic_spline in NumPy (the reference kernel); raises ValueError for knots that do not increase."""
    h = np.diff(xk)
    if np.any(h <= 0):
        raise ValueError(KNOTS_ORDER)

    m = _second_derivatives(yk, h)
    if _numba_requested() and xq.ndim == 1 and bool(np.all(xq[1:] >= xq[:-1])):
        return _evaluate_compiled(xk, yk, m, h, xq)  # sorted 1-D queries, which is what EMD passes
    return _evaluate(xk, yk, m, h, xq)
