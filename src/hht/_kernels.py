"""The narrow interface between the Python layer and the numerical kernels, and the choice of implementation.

The public functions validate their input, build option objects and shape results; the arithmetic that
dominates the run time sits behind :class:`Kernels`. There are two implementations: the NumPy code of the
package (``_reference.py``, always available, the definition of correct) and the compiled core
(``_core.py``, built by ``python -m hht._build_core``).

``HHT_CORE`` selects, per call: ``auto`` (default) uses the core when it is built, ``0`` never does,
``1`` requires it and raises when it is missing (what a test run that must exercise it sets).
"""

from __future__ import annotations

import os
from contextlib import AbstractContextManager
from dataclasses import dataclass
from typing import NamedTuple, Protocol

import numpy as np

from ._input import as_count
from .options import EMDOptions


KNOTS_COUNT = "need at least 2 knots and len(xk) == len(yk)"  # the errors of a spline, whichever implementation finds them
KNOTS_ORDER = "knot positions must be strictly increasing"


@dataclass(frozen=True)
class SiftSettings:
    """Everything that decides how an IMF is sifted: the option object plus the two numbers kept apart from it."""

    options: EMDOptions
    sd_threshold: float
    max_sifts: int

    def __post_init__(self) -> None:
        if not 0.0 <= self.sd_threshold < float("inf"):  # also false for NaN
            raise ValueError("sd_threshold must be finite and non-negative")
        object.__setattr__(self, "max_sifts", as_count(self.max_sifts, "max_sifts", 1))  # 0 sifts is no IMF at all


class RowsResult(NamedTuple):
    """EMD of several signals at once, every array padded with zeros up to k_max IMFs."""

    imfs: np.ndarray  # (rows, k_max, n)
    residue: np.ndarray  # (rows, n)
    counts: np.ndarray  # (rows,) IMFs found in each row
    n_sifts: np.ndarray  # (rows, k_max)
    energy: np.ndarray  # (rows,) energy of the original signal of each row, to pass back when resuming


FOLLOW_RULES = ("continuity", "energy")


class FollowSettings(NamedTuple):
    """How the IMF to follow is chosen among the components of a repeat, and how its frequency is read."""

    dt: float  # sample spacing
    reference: float  # frequency the choice stays close to ("continuity"), in the unit of 1 / dt
    band: tuple[float, float]  # a component is a candidate when its median frequency lies in [band[0], band[1]]
    rule: str  # "continuity": nearest to reference; "energy": the most energetic; anything else is refused
    lag: int  # samples of the difference quotient that gives the frequency from the phase; at least 2


class FollowResult(NamedTuple):
    """The IMF followed in every repeat of a batch. Where ``found`` is False the other entries of the repeat are zero."""

    found: np.ndarray  # (repeats,) bool: some component has its median frequency in the band
    component: np.ndarray  # (repeats,) int64: the chosen component (not `index`, which would hide tuple.index)
    freq: np.ndarray  # (repeats, n) frequency of the chosen component
    amp: np.ndarray  # (repeats, n) its amplitude
    medians: np.ndarray  # (repeats,) median of freq


class Kernels(Protocol):
    """What the Python layer asks of an implementation. All arrays are float64 and validated by the caller."""

    def find_extrema(self, x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """(maxima_idx, minima_idx) of the interior local extrema of x."""

    def spline(self, xk: np.ndarray, yk: np.ndarray, xq: np.ndarray) -> np.ndarray:
        """The natural cubic spline through (xk, yk) at xq."""

    def sift_rows(self, rows: np.ndarray, t: np.ndarray, settings: SiftSettings) -> tuple[np.ndarray, np.ndarray]:
        """First IMF of every row, and the number of sifts it took: ((rows, n), (rows,))."""

    def emd_rows(self, rows: np.ndarray, t: np.ndarray, k_max: int, settings: SiftSettings,
                 energy: np.ndarray | None = None) -> RowsResult:
        """At most k_max IMFs of every row. ``energy`` (from an earlier result) resumes a decomposition on its residue."""

    def analytic_rows(self, rows: np.ndarray) -> np.ndarray:
        """The analytic signal of every row of a 2-D array, n >= 1 samples each: complex128, same shape."""

    def follow_rows(self, rows: np.ndarray, settings: FollowSettings) -> FollowResult:
        """The IMF to follow in every repeat of a (repeats, components, n) batch, with its frequency and amplitude."""


class KernelSession(Kernels, AbstractContextManager, Protocol):
    """Kernels plus the workers that a call with n_jobs > 1 needs; leaving the ``with`` block releases them."""


def sum_squares(v: np.ndarray) -> np.ndarray:
    """Sum of v * v over the last axis, added from the first sample to the last, as hht_sum_squares does in the core.

    np.sum adds in pairs of blocks, which differs from the core in the last bit; the stopping rules compare these
    sums with thresholds, so a last-bit difference can change a decision. Both implementations use this order.
    """
    squares = v * v
    if squares.shape[-1] == 0:
        return np.zeros(squares.shape[:-1])
    return np.add.accumulate(squares, axis=-1)[..., -1]


def core_mode() -> str:
    """The value of HHT_CORE: "auto", "0" or "1"."""
    mode = os.environ.get("HHT_CORE", "auto")
    if mode not in ("auto", "0", "1"):
        raise ValueError(f"HHT_CORE must be 'auto', '0' or '1', not {mode!r}")
    return mode


def use_core() -> bool:
    """Whether the compiled core serves this call (see the module docstring)."""
    from . import _core

    mode = core_mode()
    if mode == "0":
        return False
    if mode == "1" and not _core.available():
        raise RuntimeError(f"HHT_CORE=1 but the compiled core is unavailable: {_core.unavailable_reason()}")
    return _core.available()


def backend() -> str:
    """"core" or "reference": the implementation the next call of the public functions will use."""
    return "core" if use_core() else "reference"


def open_kernels(n_jobs: int = 1) -> KernelSession:
    """The kernels of the selected implementation, with n_jobs workers (threads on the core, processes otherwise)."""
    if use_core():
        from ._core import CoreKernels

        return CoreKernels(n_jobs)
    from ._reference import ReferenceKernels

    return ReferenceKernels(n_jobs)


def checked_follow_input(rows, settings: FollowSettings) -> np.ndarray:
    """rows as a contiguous float64 (repeats, components, n) array, or ValueError: what both implementations need of it."""
    rows = np.ascontiguousarray(rows, dtype=np.float64)
    if rows.ndim != 3 or rows.shape[1] < 1 or rows.shape[2] < 2:
        raise ValueError("rows must be 3-D (repeats, components, n) with at least one component and 2 samples")
    if settings.lag < 2:
        raise ValueError("lag must be at least 2 samples")
    if settings.rule not in FOLLOW_RULES:
        raise ValueError(f"rule must be one of {FOLLOW_RULES}, not {settings.rule!r}")
    if not (0.0 < settings.dt < float("inf")):  # also false for NaN
        raise ValueError("dt must be positive and finite")
    return rows


def checked_analytic_input(rows) -> np.ndarray:
    """rows as a contiguous float64 (rows, n) array with n >= 1, or ValueError."""
    rows = np.ascontiguousarray(rows, dtype=np.float64)
    if rows.ndim != 2 or rows.shape[1] < 1:
        raise ValueError("rows must be 2-D (rows, n) with n >= 1")
    return rows
