"""Timings quoted in docs/user_guide.md: n_jobs for the ensemble methods, and HHT_NUMBA.

Run:  python docs/bench_parallel.py            both parts (about 6 minutes)
      python docs/bench_parallel.py jobs       only the n_jobs table
      python docs/bench_parallel.py numba      only the numba on/off table (needs numba)
      python docs/bench_parallel.py spectrum   only the Hilbert-spectrum grid table

The numbers depend on the machine. Not named demo_*.py on purpose: it is a
benchmark, not a tutorial experiment, so the slow smoke test does not run it.
The ``__main__`` guard is required whenever n_jobs > 1 is used with the "spawn"
or "forkserver" start methods, which are the defaults on Windows and macOS and,
from Python 3.14, on Linux: the worker processes re-import this file.
"""

from __future__ import annotations

import os
import pathlib
import sys
import time

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from hht import ceemdan, eemd  # noqa: E402

N_ENSEMBLE = 100
# (method, record length) -> the n_jobs values to time (-1 = every core)
GRID = {
    ("eemd", 2000): (1, 2, 4, 8, 16, -1),
    ("ceemdan", 2000): (1, 2, 4, 8, 16, -1),
    ("eemd", 20000): (1, 2, 4, 8, 16, -1),
    ("ceemdan", 20000): (1, 8),  # the serial run alone takes about a minute
}
METHODS = {"eemd": eemd, "ceemdan": ceemdan}


def signal(n: int) -> np.ndarray:
    t = np.arange(n) / 100.0
    noise = 0.3 * np.random.default_rng(0).standard_normal(n)
    return np.sin(2 * np.pi * 5 * t) + 1.5 * np.sin(2 * np.pi * 0.7 * t) + noise


def bench_jobs() -> None:
    print(f"== n_jobs: logical cores {os.cpu_count()}, n_ensemble={N_ENSEMBLE}, seed=0")
    for (name, n), jobs in GRID.items():
        x = signal(n)
        base = ref = None
        for j in jobs:
            t0 = time.perf_counter()
            r = METHODS[name](x, n_ensemble=N_ENSEMBLE, seed=0, n_jobs=j)
            dt = time.perf_counter() - t0
            base = base or dt
            ref = r.imfs if ref is None else ref
            same = np.array_equal(ref, r.imfs)
            print(f"n={n:6d} {name:8s} n_jobs={j:3d}: {dt:6.2f} s  speed-up {base / dt:5.2f}x  identical to serial: {same}", flush=True)


def _timed(fn):
    t0 = time.perf_counter()
    r = fn()
    return time.perf_counter() - t0, r


def bench_numba() -> None:
    """The same calls with HHT_NUMBA unset and set to 1; the IMFs must be identical."""
    try:
        import numba  # noqa: F401
    except ImportError:
        print("== numba: not installed, skipped")
        return
    from hht import emd

    cases = {
        "emd, 20000 samples": lambda: emd(signal(20000)).imfs,
        "emd, 1000000 samples, 4 IMFs": lambda: emd(signal(1000000), max_imfs=4).imfs,
        "eemd, 2000 samples, 30 draws": lambda: eemd(signal(2000), n_ensemble=30, seed=0).imfs,
        "ceemdan, 2000 samples, 30 draws": lambda: ceemdan(signal(2000), n_ensemble=30, seed=0).imfs,
        "eemd, 20000 samples, 30 draws": lambda: eemd(signal(20000), n_ensemble=30, seed=0).imfs,
        "ceemdan, 20000 samples, 30 draws": lambda: ceemdan(signal(20000), n_ensemble=30, seed=0).imfs,
    }
    print(f"== numba {numba.__version__}: HHT_NUMBA unset vs 1 (compiled once before timing)")
    os.environ["HHT_NUMBA"] = "1"
    emd(signal(2000))  # compile
    for name, run in cases.items():
        out = {}
        for flag in ("0", "1"):
            os.environ["HHT_NUMBA"] = flag
            out[flag] = _timed(run)
        (t0, a), (t1, b) = out["0"], out["1"]
        print(f"{name:34s} {t0:7.2f} s -> {t1:6.2f} s  speed-up {t0 / t1:4.2f}x  identical: {np.array_equal(a, b)}", flush=True)
    os.environ.pop("HHT_NUMBA", None)


def bench_spectrum() -> None:
    """hilbert_spectrum with the grid filled densely (one pass over the whole grid per IMF) and as the package does it."""
    from hht import emd, hilbert_spectrum, spectrum

    print("== hilbert_spectrum: dense grid fill vs the default (identical fields required)")
    for n in (20000, 200000):
        imfs = emd(signal(n)).imfs
        for label, kw in (("n_time=None", {}),):
            run = lambda: hilbert_spectrum(imfs, 100.0, fmax=25.0, trim=n // 100, **kw)  # noqa: E731
            out = {}
            for name, ratio in (("dense", 10**9), ("default", spectrum._SPARSE_RATIO)):
                saved = spectrum._SPARSE_RATIO
                spectrum._SPARSE_RATIO = ratio
                try:
                    out[name] = min((_timed(run) for _ in range(3)), key=lambda p: p[0])
                finally:
                    spectrum._SPARSE_RATIO = saved
            (t0, a), (t1, b) = out["dense"], out["default"]
            same = all(np.array_equal(getattr(a, f), getattr(b, f)) for f in ("spectrum", "freq", "time", "dt"))
            print(f"n={n:6d} {label:12s} {len(imfs)} IMFs  dense {t0:6.3f} s -> default {t1:6.3f} s  speed-up {t0 / t1:4.2f}x  identical: {same}", flush=True)


def main(argv: list[str]) -> None:
    part = argv[1] if len(argv) > 1 else "all"
    if part in ("all", "jobs"):
        bench_jobs()
    if part in ("all", "numba"):
        bench_numba()
    if part in ("all", "spectrum"):
        bench_spectrum()


if __name__ == "__main__":
    main(sys.argv)
