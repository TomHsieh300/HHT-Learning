"""The optional compiled core (``_core.c``) and how Python reaches it.

The C file is a transcription of the EMD sift loop and of the CEEMD of one window; the Python code of the package
stays the reference. Build it with ``python -m hht._build_core`` (any C compiler, no other dependency). The
shared library is looked up next to this file, so an installation without a compiler simply does not have it.

``HHT_CORE`` decides whether callers that can use it do: unset or ``auto`` uses it when it is built, ``0`` never
does, ``1`` requires it and raises when it is missing (what a test run that must exercise it sets).
``HHT_THREADS`` is the number of threads for the callers that spread work over them (default: all cores).
"""

from __future__ import annotations

import ctypes
import os
import pathlib
import sys
from typing import NamedTuple

import numpy as np

from .options import DEFAULT_MAX_SIFTS, DEFAULT_SD_THRESHOLD

_HERE = pathlib.Path(__file__).resolve().parent
_SUFFIX = {"win32": ".dll", "darwin": ".dylib"}.get(sys.platform, ".so")
# in a folder of its own, not a package: next to the modules a ".so" would be listed as a module by pkgutil
LIBRARY = _HERE / "_lib" / f"hhtcore{_SUFFIX}"

_lib = None
_loaded = False
_DP = ctypes.POINTER(ctypes.c_double)


class CoreResult(NamedTuple):
    imfs: np.ndarray  # (n_imfs, n_samples)
    residue: np.ndarray  # (n_samples,)


def _load():
    global _lib, _loaded
    if _loaded:
        return _lib
    _loaded = True
    if LIBRARY.exists():
        try:
            lib = ctypes.CDLL(str(LIBRARY))
        except OSError:
            return None
        lib.hht_emd.argtypes = [_DP, _DP, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int, _DP, _DP]
        lib.hht_emd.restype = ctypes.c_int
        lib.hht_ceemd.argtypes = [
            _DP, _DP, ctypes.c_int, _DP, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
            ctypes.c_double, ctypes.c_int, _DP,
        ]
        lib.hht_ceemd.restype = ctypes.c_int
        _lib = lib
    return _lib


def available() -> bool:
    """True when the shared library is built and loads."""
    return _load() is not None


def wanted() -> bool:
    """Whether callers that can use the core should (see HHT_CORE in the module docstring)."""
    mode = os.environ.get("HHT_CORE", "auto")
    if mode == "0":
        return False
    if mode == "1" and not available():
        raise RuntimeError("HHT_CORE=1 but the compiled core is not built: python -m hht._build_core")
    return available()


def threads() -> int:
    """Threads for the callers that use several: HHT_THREADS, else all cores."""
    n = int(os.environ.get("HHT_THREADS", "0"))
    return n if n >= 1 else max(1, os.cpu_count() or 1)


def _ptr(a: np.ndarray):
    return a.ctypes.data_as(_DP)


def _need():
    lib = _load()
    if lib is None:
        raise RuntimeError("the compiled core is not built: python -m hht._build_core")
    return lib


def emd(x, t=None, max_imfs: int | None = None, sd_threshold: float = DEFAULT_SD_THRESHOLD,
        max_sifts: int = DEFAULT_MAX_SIFTS) -> CoreResult:
    """hht.emd with the default options, in C."""
    lib = _need()
    x = np.ascontiguousarray(x, dtype=float)
    t = np.arange(x.size, dtype=float) if t is None else np.ascontiguousarray(t, dtype=float)
    k_max = max(1, int(np.floor(np.log2(x.size))) - 1) if max_imfs is None else int(max_imfs)
    imfs = np.zeros((k_max, x.size))
    res = np.zeros(x.size)
    k = lib.hht_emd(_ptr(x), _ptr(t), x.size, k_max, sd_threshold, max_sifts, _ptr(imfs), _ptr(res))
    if k < 0:
        raise MemoryError("hht_emd")
    return CoreResult(imfs[:k], res)


def ceemd(x, t, noise, k_max: int, post: bool = True, sd_threshold: float = DEFAULT_SD_THRESHOLD,
          max_sifts: int = DEFAULT_MAX_SIFTS) -> np.ndarray:
    """CEEMDs of x for every row group of `noise`, with the post-processing EMD when `post`.

    noise has shape (count, pairs, n): the scaled white-noise draws of each CEEMD, each used as +w and -w.
    Returns (count, k_max + 1, n) with post (the last row is what the components leave over), else (count, k_max, n).
    """
    lib = _need()
    x = np.ascontiguousarray(x, dtype=float)
    t = np.ascontiguousarray(t, dtype=float)
    noise = np.ascontiguousarray(noise, dtype=float)
    count, pairs, n = noise.shape
    if n != x.size or t.size != x.size:
        raise ValueError("noise, x and t must have the same number of samples")
    out = np.empty((count, k_max + 1 if post else k_max, n))
    if lib.hht_ceemd(_ptr(x), _ptr(t), n, _ptr(noise), count, pairs, k_max, int(post), sd_threshold, max_sifts, _ptr(out)) != 0:
        raise MemoryError("hht_ceemd")
    return out
