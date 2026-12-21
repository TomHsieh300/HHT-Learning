"""The reference implementation of the kernels: the NumPy code of the package behind the Kernels interface.

Every function here is a thin adapter over code that lives where the algorithm is documented
(decomposition.py, spline.py); this module only fits it to the row-batch shape of the interface and
spreads rows over worker processes when asked to.
"""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
from functools import partial

import numpy as np

from ._follow import follow_rows
from ._kernels import (
    FollowResult,
    FollowSettings,
    RowsResult,
    SiftSettings,
    checked_analytic_input,
    checked_follow_input,
    sum_squares,
)
from .analytic import analytic_rows
from .decomposition import _is_exhausted, _made_no_progress, _sift, reference_find_extrema
from .spline import reference_spline


def _emd_row(row: np.ndarray, energy: float | None, t, k_max: int, settings: SiftSettings):
    """EMD of one signal, at most k_max IMFs: (imfs, residue, n_sifts, energy). ``energy`` None means that of ``row``."""
    total = float(sum_squares(row)) if energy is None else energy
    residue = row.copy()
    imfs: list[np.ndarray] = []
    n_sifts: list[int] = []
    while len(imfs) < k_max and not _is_exhausted(residue, total):
        imf, done = _sift(t, residue, settings.sd_threshold, settings.max_sifts, settings.options)
        if _made_no_progress(imf, residue):
            break
        imfs.append(imf)
        n_sifts.append(done)
        residue = residue - imf
    return imfs, residue, n_sifts, total


def _sift_row(row: np.ndarray, t, settings: SiftSettings):
    imf, done = _sift(t, row, settings.sd_threshold, settings.max_sifts, settings.options)
    return imf, done


def _pad(rows: list, k_max: int, n: int) -> RowsResult:
    """Collect the per-row results of _emd_row into the zero-padded arrays of a RowsResult."""
    imfs = np.zeros((len(rows), k_max, n))
    n_sifts = np.zeros((len(rows), k_max), dtype=np.int64)
    for r, (found, _, sifts, _) in enumerate(rows):
        if found:
            imfs[r, : len(found)] = found
        n_sifts[r, : len(sifts)] = sifts
    counts = np.array([len(found) for found, *_ in rows], dtype=np.int64)
    residue = np.array([res for _, res, _, _ in rows]).reshape(len(rows), n)
    energy = np.array([e for *_, e in rows], dtype=float)
    return RowsResult(imfs, residue, counts, n_sifts, energy)


class ReferenceKernels:
    """Kernels in NumPy; with n_jobs > 1 the rows of a batch are spread over worker processes, in order."""

    def __init__(self, n_jobs: int = 1) -> None:
        self._jobs = n_jobs
        self._pool: ProcessPoolExecutor | None = None
        self._stack = ExitStack()

    def __enter__(self) -> ReferenceKernels:
        if self._jobs > 1:
            self._pool = self._stack.enter_context(ProcessPoolExecutor(max_workers=self._jobs))
        return self

    def __exit__(self, *exc) -> None:
        self._stack.close()
        self._pool = None

    def _require_started(self) -> None:
        """Workers asked for with n_jobs > 1 exist only inside the `with` block; outside it a call is an error, not a serial run."""
        if self._jobs > 1 and self._pool is None:
            raise RuntimeError(f"ReferenceKernels({self._jobs}) has no workers until it is entered: use it in a `with` block")

    def _map(self, fn, items) -> list:
        """fn over items, in order, in the pool or in this process."""
        return list(map(fn, items) if self._pool is None else self._pool.map(fn, items))

    def find_extrema(self, x):
        return reference_find_extrema(x)

    def spline(self, xk, yk, xq):
        return reference_spline(xk, yk, xq)

    def sift_rows(self, rows, t, settings):
        self._require_started()
        done = self._map(partial(_sift_row, t=t, settings=settings), rows)
        imfs = np.array([imf for imf, _ in done]).reshape(rows.shape)
        return imfs, np.array([d for _, d in done], dtype=np.int64)

    def analytic_rows(self, rows):
        self._require_started()
        return analytic_rows(checked_analytic_input(rows))

    def follow_rows(self, rows, settings):
        self._require_started()
        return follow_rows(checked_follow_input(rows, settings), settings)

    def emd_rows(self, rows, t, k_max, settings, energy=None):
        self._require_started()
        energies = [None] * len(rows) if energy is None else list(energy)
        done = self._map(partial(_emd_row_args, t=t, k_max=k_max, settings=settings), zip(rows, energies))
        return _pad(done, k_max, rows.shape[1])


def _emd_row_args(pair, t, k_max, settings):
    return _emd_row(pair[0], pair[1], t, k_max, settings)
