"""The compiled core (``_c/``) and the only place that talks to it through ctypes.

Ownership rule for every buffer that crosses the boundary: NumPy allocates it, NumPy frees it, the C code
only reads or writes inside the sizes this module passes. The C code never allocates, so it has nothing to
free and cannot leak; a failing call leaves nothing behind but the arrays that Python collects as usual.
Scratch space is sized by ``hht_scratch_doubles/ints`` and owned by exactly one call at a time.

Build the library with ``python -m hht._build_core``. An installation without a compiler simply does not
have it, and :func:`available` says so.
"""

from __future__ import annotations

import ctypes
import functools
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from ._kernels import FollowResult, FollowSettings, RowsResult, SiftSettings, checked_analytic_input, checked_follow_input
from ._library import LIBRARY, source_digest, stamp_of

ABI_VERSION = 2  # of the header this module was written for (hht_core.h)
_STOPPING = {"sd": 0, "rilling": 1}
_BOUNDARY = {"mirror": 0, "none": 1}
_INTERPOLATION = {"cubic": 0, "linear": 1}
_RULE = {"continuity": 0, "energy": 1}  # the rules checked_follow_input lets through
_MAX_SIFTS = 2**31 - 1  # the C field is 32 bits; no sifting runs that long, so a larger cap means "never reached"
_BLOCKS_PER_THREAD = 4  # a batch is cut into this many blocks per thread
_MIN_BLOCK_SAMPLES = 16000  # no block holds less work than this (rows x samples): handing one to a thread costs about 1 ms
_I64, _F64 = ctypes.c_int64, ctypes.c_double
_PF = ctypes.POINTER(_F64)
_PI = ctypes.POINTER(_I64)


class _Options(ctypes.Structure):
    """hht_options of hht_core.h."""

    _fields_ = [
        ("stopping", ctypes.c_int32), ("boundary", ctypes.c_int32), ("interpolation", ctypes.c_int32),
        ("max_sifts", ctypes.c_int32), ("sd_threshold", _F64), ("theta1", _F64), ("theta2", _F64), ("alpha", _F64),
    ]


class _FollowOptions(ctypes.Structure):
    """hht_follow_options of hht_core.h."""

    _fields_ = [("dt", _F64), ("reference", _F64), ("band_low", _F64), ("band_high", _F64), ("lag", _I64), ("rule", _I64)]


_SIGNATURES = {
    "hht_abi_version": ([], ctypes.c_int32),
    "hht_scratch_doubles": ([_I64], _I64),
    "hht_scratch_ints": ([_I64], _I64),
    "hht_find_extrema": ([_PF, _I64, _PI, _PI, _PI], ctypes.c_int),
    "hht_spline": ([_PF, _PF, _I64, _PF, _I64, _PF, _PF], ctypes.c_int),
    "hht_sift_rows": ([_PF, _I64, _I64, _PF, ctypes.POINTER(_Options), _PF, _PI, _PF, _PI], ctypes.c_int),
    "hht_plan_doubles": ([_I64], _I64),
    "hht_plan_build": ([_I64, _PF], ctypes.c_int),
    "hht_analytic_scratch_doubles": ([_I64], _I64),
    "hht_follow_scratch_doubles": ([_I64], _I64),
    "hht_analytic_rows": ([_PF, _I64, _I64, _PF, _PF, _PF], ctypes.c_int),
    "hht_follow_rows": (
        [_PF, _I64, _I64, _I64, ctypes.POINTER(_FollowOptions), _PF, _PI, _PI, _PF, _PF, _PF, _PF], ctypes.c_int
    ),
    "hht_emd_rows": (
        [_PF, _I64, _I64, _PF, _I64, ctypes.POINTER(_Options), _PF, _PF, _PF, _PI, _PI, _PF, _PI], ctypes.c_int
    ),
}

_ERRORS = {  # status -> message of the ValueError the NumPy reference raises for the same input
    -1: "need at least 2 knots and len(xk) == len(yk)",
    -2: "knot positions must be strictly increasing",
    -3: "too few samples or a lag below 2",
}


def _bind(lib: ctypes.CDLL) -> ctypes.CDLL:
    for name, (argtypes, restype) in _SIGNATURES.items():
        fn = getattr(lib, name)
        fn.argtypes, fn.restype = argtypes, restype
    return lib


@functools.cache
def _open() -> tuple[ctypes.CDLL | None, str]:
    """(library with its signatures set, "") or (None, why it cannot be used)."""
    if not LIBRARY.exists():
        return None, f"not built ({LIBRARY.name} is missing): python -m hht._build_core"
    try:
        lib = _bind(ctypes.CDLL(str(LIBRARY)))
    except (OSError, AttributeError) as exc:
        return None, f"{LIBRARY.name} could not be loaded ({exc}): rebuild it with python -m hht._build_core"
    found = lib.hht_abi_version()
    if found != ABI_VERSION:
        return None, f"{LIBRARY.name} has ABI version {found}, expected {ABI_VERSION}: rebuild it with python -m hht._build_core"
    stamp = stamp_of(LIBRARY)  # only the build script writes one; a library built by hand has nothing to compare
    if stamp.exists() and stamp.read_text().strip() != source_digest():
        return None, f"{LIBRARY.name} was built from other sources than these: rebuild it with python -m hht._build_core"
    return lib, ""


def available() -> bool:
    """True when the shared library is built, loads and matches this module."""
    return _open()[0] is not None


def unavailable_reason() -> str:
    """Why the core cannot be used ("" when it can)."""
    return _open()[1]


def _check(status: int) -> None:
    if status != 0:
        raise ValueError(_ERRORS.get(status, f"the compiled core failed with status {status}"))


def _f(a: np.ndarray):
    return a.ctypes.data_as(_PF)


def _i(a: np.ndarray):
    return a.ctypes.data_as(_PI)


def _options(settings: SiftSettings) -> _Options:
    o = settings.options
    return _Options(_STOPPING[o.stopping], _BOUNDARY[o.boundary], _INTERPOLATION[o.interpolation],
                    min(max(settings.max_sifts, 0), _MAX_SIFTS), settings.sd_threshold, o.theta1, o.theta2, o.alpha)


def _signals(rows, t) -> tuple[np.ndarray, np.ndarray]:
    """The rows (2-D) and times as contiguous float64; the sizes are what the C code relies on, so they are checked."""
    rows = np.ascontiguousarray(rows, dtype=np.float64)
    t = np.ascontiguousarray(t, dtype=np.float64)
    if rows.ndim != 2 or t.shape != (rows.shape[1],):
        raise ValueError("rows must be 2-D (rows, n) and t must have n entries")
    return rows, t


class _Scratch:
    """The scratch buffers of one call, sized for signals of n samples."""

    def __init__(self, lib, n: int) -> None:
        self.doubles = np.empty(lib.hht_scratch_doubles(n))
        self.ints = np.empty(lib.hht_scratch_ints(n), dtype=np.int64)


class CoreKernels:
    """The Kernels interface on the compiled core; with n_jobs > 1 blocks of rows run on that many threads.

    Rows are independent and each is written to its own place in the output, so the result does not depend
    on the number of threads or on how the rows are split.
    """

    def __init__(self, n_jobs: int = 1) -> None:
        lib = _open()[0]
        if lib is None:
            raise RuntimeError(f"the compiled core is unavailable: {unavailable_reason()}")
        self._lib = lib
        self._jobs = n_jobs
        self._pool: ThreadPoolExecutor | None = None

    def __enter__(self) -> CoreKernels:
        if self._jobs > 1:
            self._pool = ThreadPoolExecutor(max_workers=self._jobs)
        return self

    def __exit__(self, *exc) -> None:
        if self._pool is not None:
            self._pool.shutdown()
            self._pool = None

    def _blocks(self, rows: int, n: int) -> list[slice]:
        """Slices of the row range of rows of n samples: one without a pool, else about four blocks per thread so that the
        load evens out, but none (the last excepted) with less than _MIN_BLOCK_SAMPLES of work, which a thread would take
        longer to be given than to run.

        Rows are independent and each is written to its own place, so any split gives the same result.
        """
        if self._pool is None:
            return [slice(0, rows)]
        least = -(-_MIN_BLOCK_SAMPLES // max(n, 1))
        step = max(least, -(-rows // (_BLOCKS_PER_THREAD * self._jobs)))
        return [slice(a, min(a + step, rows)) for a in range(0, rows, step)]

    def _run(self, blocks: list[slice], work) -> None:
        """work(block) for every block, on the pool when there is one; the first error is raised."""
        if self._jobs > 1 and self._pool is None:
            raise RuntimeError(f"CoreKernels({self._jobs}) has no workers until it is entered: use it in a `with` block")
        if self._pool is None:
            for b in blocks:
                work(b)
        else:
            for future in [self._pool.submit(work, b) for b in blocks]:
                future.result()

    def find_extrema(self, x):
        x = np.ascontiguousarray(x, dtype=np.float64)
        if x.ndim != 1:
            raise ValueError("x must be 1-D")
        maxima = np.empty(x.size, dtype=np.int64)
        minima = np.empty(x.size, dtype=np.int64)
        counts = np.empty(2, dtype=np.int64)
        _check(self._lib.hht_find_extrema(_f(x), x.size, _i(maxima), _i(minima), _i(counts)))
        return maxima[: counts[0]].astype(np.intp), minima[: counts[1]].astype(np.intp)

    def spline(self, xk, yk, xq):
        xk = np.ascontiguousarray(xk, dtype=np.float64)
        yk = np.ascontiguousarray(yk, dtype=np.float64)
        xq = np.asarray(xq, dtype=np.float64)
        if xk.ndim != 1 or yk.shape != xk.shape:
            raise ValueError("need at least 2 knots and len(xk) == len(yk)")
        queries = np.ascontiguousarray(xq.ravel())
        out = np.empty(queries.size)
        scratch = np.empty(4 * xk.size)
        _check(self._lib.hht_spline(_f(xk), _f(yk), xk.size, _f(queries), queries.size, _f(out), _f(scratch)))
        return out.reshape(xq.shape)

    def sift_rows(self, rows, t, settings):
        rows, t = _signals(rows, t)
        opts = _options(settings)
        out = np.empty_like(rows)
        n_sifts = np.empty(rows.shape[0], dtype=np.int64)

        def work(b: slice) -> None:
            s = _Scratch(self._lib, rows.shape[1])
            block = rows[b]
            _check(self._lib.hht_sift_rows(_f(block), block.shape[0], block.shape[1], _f(t), opts, _f(out[b]),
                                           _i(n_sifts[b]), _f(s.doubles), _i(s.ints)))

        self._run(self._blocks(*rows.shape), work)
        return out, n_sifts

    def emd_rows(self, rows, t, k_max, settings, energy=None):
        rows, t = _signals(rows, t)
        count, n = rows.shape
        opts = _options(settings)
        k_max = max(int(k_max), 0)
        energy = np.full(count, -1.0) if energy is None else np.array(energy, dtype=np.float64)  # in/out: a copy
        if energy.shape != (count,):
            raise ValueError("energy must have one value per row")
        result = RowsResult(np.empty((count, k_max, n)), np.empty((count, n)), np.empty(count, dtype=np.int64),
                            np.empty((count, k_max), dtype=np.int64), energy)

        def work(b: slice) -> None:
            s = _Scratch(self._lib, n)
            block = rows[b]
            _check(self._lib.hht_emd_rows(
                _f(block), block.shape[0], n, _f(t), k_max, opts, _f(result.energy[b]), _f(result.imfs[b]),
                _f(result.residue[b]), _i(result.counts[b]), _i(result.n_sifts[b]), _f(s.doubles), _i(s.ints)))

        self._run(self._blocks(count, n), work)
        return result

    def _plan(self, n: int) -> np.ndarray:
        """The tables of the FFT for rows of n samples, built once per call and only read by the threads."""
        plan = np.empty(self._lib.hht_plan_doubles(n))
        _check(self._lib.hht_plan_build(n, _f(plan)))
        return plan

    def analytic_rows(self, rows):
        rows = checked_analytic_input(rows)
        count, n = rows.shape
        z = np.empty((count, n), dtype=np.complex128)
        plan = self._plan(n)

        def work(b: slice) -> None:
            scratch = np.empty(self._lib.hht_analytic_scratch_doubles(n))
            block = rows[b]
            _check(self._lib.hht_analytic_rows(_f(block), block.shape[0], n, _f(plan), _f(z[b].view(np.float64)), _f(scratch)))

        self._run(self._blocks(count, n), work)
        return z

    def follow_rows(self, rows, settings):
        rows = checked_follow_input(rows, settings)
        repeats, components, n = rows.shape
        opts = _FollowOptions(settings.dt, settings.reference, settings.band[0], settings.band[1], settings.lag,
                              _RULE[settings.rule])
        plan = self._plan(n)
        result = FollowResult(np.empty(repeats, dtype=np.int64), np.empty(repeats, dtype=np.int64),
                              np.empty((repeats, n)), np.empty((repeats, n)), np.empty(repeats))

        def work(b: slice) -> None:
            scratch = np.empty(self._lib.hht_follow_scratch_doubles(n))
            block = rows[b]
            _check(self._lib.hht_follow_rows(
                _f(block), block.shape[0], components, n, opts, _f(plan), _i(result.found[b]), _i(result.index[b]),
                _f(result.freq[b]), _f(result.amp[b]), _f(result.medians[b]), _f(scratch)))

        self._run(self._blocks(repeats, components * n), work)
        return result._replace(found=result.found.astype(bool))
