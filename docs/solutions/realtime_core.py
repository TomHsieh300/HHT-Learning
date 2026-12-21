"""Reproduces the timings of the compiled-core section of docs/realtime_hht.md (and its zh-TW translation).

The repeated CEEMD of a window of about ten cycles of a 4 Hz oscillation in noise, as a Hz-range QPO of 0.01 s bins
(Su et al. 2015) or 0.001 s bins would give it, timed in the Python reference and on the compiled core with one and
with several threads.

The band of the tracker (docs/_realtime.py) is that of the 8 mHz QPO, so the time axis is stretched by 500: 4 Hz at 0.01 s
becomes 8 mHz at 5 s. Nothing in the EMD, the CEEMD or the selection depends on the unit of time, so the timings are those
of the real window; only the band and the nominal frequency of the tracker need that stretch.

Needs the compiled core:  python -m hht._build_core   Run:  python docs/solutions/realtime_core.py

"Python" below is HHT_CORE=0, the NumPy reference, one repeat after the other (repeat_ceemd_each); "core" is repeat_ceemd on the
compiled core, HHT_THREADS threads. "Hilbert stage in NumPy" is the same call with the Hilbert transform and the choice of the
IMF (Kernels.follow_rows) done by the NumPy code in the calling thread, as repeat_ceemd did before that stage moved into C;
the two variants are timed in alternating rounds in one process, so that the load of the machine falls on both.
"""

from __future__ import annotations

import contextlib
import os
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "docs"))

from _realtime import BAND, START, repeat_ceemd, repeat_ceemd_each  # noqa: E402
from hht import _core, emd  # noqa: E402
from hht._follow import follow_rows  # noqa: E402
from hht._kernels import FollowSettings, checked_follow_input, open_kernels  # noqa: E402
from hht._reference import ReferenceKernels  # noqa: E402
from hht._noise import default_max_imfs as _default_max_imfs  # noqa: E402
from hht.tracking import _ceemd_rows, _postprocess_rows  # noqa: E402

STRETCH = 500.0
PAIRS = 10  # noise draws per CEEMD, as in the tutorial: 20 EMDs
REPEATS = 1000
CASES = ((250, 0.01), (500, 0.01), (844, 0.01), (2500, 0.001))  # samples, bin width in seconds (windows of 2.5 s, 5 s, 8.4 s, 2.5 s)
QPO_PERIOD = 0.25  # s, one cycle of 4 Hz


def window(n, dt, seed=0):
    """About ten (n=250, 2500), twenty (n=500) or thirty-four (n=844) cycles of 4 Hz with a second harmonic and Gaussian noise, in stretched time."""
    t = np.arange(n) * dt * STRETCH
    rng = np.random.default_rng(seed)
    f = 4.0 / STRETCH
    return t, np.cos(2 * np.pi * f * t) + 0.5 * np.cos(4 * np.pi * f * t + 0.7) + rng.normal(0, 0.8, n)


@contextlib.contextmanager
def with_env(**env):
    old = {k: os.environ.get(k) for k in env}
    os.environ.update({k: str(v) for k, v in env.items()})
    try:
        yield
    finally:
        for k, v in old.items():
            os.environ.pop(k, None) if v is None else os.environ.__setitem__(k, v)


@contextlib.contextmanager
def hilbert_stage_in_numpy():
    """CoreKernels.follow_rows replaced by the NumPy code, run in the calling thread: repeat_ceemd as it was before the stage moved into C."""
    original = _core.CoreKernels.follow_rows
    _core.CoreKernels.follow_rows = lambda self, rows, settings: follow_rows(checked_follow_input(rows, settings), settings)
    try:
        yield
    finally:
        _core.CoreKernels.follow_rows = original


def best(fn, runs):
    """(shortest, median) of `runs` timings of fn(), in seconds; the first call is a warm-up and is not counted."""
    fn()
    out = []
    for _ in range(runs):
        t0 = time.perf_counter()
        fn()
        out.append(time.perf_counter() - t0)
    return min(out), float(np.median(out))


def alternating(variants, rounds):
    """{name: (median, lowest, highest)} of `rounds` timings of each fn in `variants`, taken in alternating order."""
    fns = list(variants.items())
    for _, fn in fns:
        fn()  # warm-up
    seen = {name: [] for name, _ in fns}
    for r in range(rounds):
        for name, fn in (fns if r % 2 == 0 else fns[::-1]):
            t0 = time.perf_counter()
            fn()
            seen[name].append(time.perf_counter() - t0)
    return {name: (float(np.median(v)), min(v), max(v)) for name, v in seen.items()}


def ceemd_post(kernels, x, t, children):
    """The post-processed CEEMD of every child seed, as hht.repeat_ceemd computes it: (repeats, components, n)."""
    return _postprocess_rows(kernels, _ceemd_rows(kernels, x, t, children, PAIRS, 0.2), t)


def one_emd(x, t, k_max):
    with with_env(HHT_CORE=0):
        py = best(lambda: emd(x, t=t, max_imfs=k_max), 5)[0]
    with with_env(HHT_CORE=1):
        c = best(lambda: emd(x, t=t, max_imfs=k_max), 50)[0]
    print(f"  one EMD:  Python {1e3 * py:.2f} ms,  C {1e6 * c:.0f} us  ({py / c:.0f} times)")


def stage_times(x, t, rows, settings, children):
    """Milliseconds per repeat, on one thread: the noise, the CEEMD with its noise, the Hilbert stage in NumPy and in C (alternating rounds)."""
    n = len(x)
    scale = 0.2 * float(np.std(x))
    t0 = time.perf_counter()
    for ch in children:
        scale * np.random.default_rng(ch).standard_normal((PAIRS, n))
    t_noise = (time.perf_counter() - t0) / len(children)
    with with_env(HHT_CORE=1), open_kernels(1) as kernels:
        t0 = time.perf_counter()
        ceemd_post(kernels, x, t, children)
        t_core = (time.perf_counter() - t0) / len(children)
        both = alternating({"numpy": lambda: ReferenceKernels().follow_rows(rows, settings), "C": lambda: kernels.follow_rows(rows, settings)}, 15)
    per = len(rows)
    print(f"  one repeat on the core, one thread, by stage: noise {1e3 * t_noise:.3f} ms, CEEMD + post-processing (with its noise) {1e3 * t_core:.2f} ms")
    for name, (med, lo, hi) in both.items():
        print(f"    Hilbert transform and selection in {name:5s}: {1e3 * med / per:.3f} ms ({1e3 * lo / per:.3f}-{1e3 * hi / per:.3f})")
    return both["numpy"][0] / both["C"][0]


def thread_scaling(x, t, cores, rounds):
    """1000 repeats by the number of threads, with the Hilbert stage in NumPy and in C, in alternating rounds."""
    for threads in sorted({1, 2, 4, 8, 12, cores}):
        if threads > cores:
            continue
        with with_env(HHT_CORE=1, HHT_THREADS=threads):
            r = repeat_ceemd(x, t, 50, PAIRS)
            assert r.failed < 50, "no repeat found an IMF in the band"

            def in_numpy():
                with hilbert_stage_in_numpy():
                    repeat_ceemd(x, t, REPEATS, PAIRS)

            both = alternating({"Hilbert stage in NumPy": in_numpy, "Hilbert stage in C": lambda: repeat_ceemd(x, t, REPEATS, PAIRS)}, rounds)
        line = ";  ".join(f"{name} {med:6.3f} s ({lo:.3f}-{hi:.3f})" for name, (med, lo, hi) in both.items())
        gain = both["Hilbert stage in NumPy"][0] / both["Hilbert stage in C"][0]
        print(f"  {REPEATS} repeats, {threads:2d} thread{'s' if threads > 1 else ' '}: {line};  {gain:.2f} times")


def fewer_repeats(x, t, cores, runs):
    """The same call on all threads at fewer repeats: what fits in a QPO period or a bin is measured, not scaled."""
    with with_env(HHT_CORE=1, HHT_THREADS=cores):
        for m in (10, 30, 50, 100, 300, 1000):
            sec, med = best(lambda: repeat_ceemd(x, t, m, PAIRS), 2 * runs)
            print(f"  {m:4d} repeats, {cores} threads: shortest {sec:6.3f} s, median {med:6.3f} s")


def main():
    if not _core.available():
        print("the compiled core is not built (python -m hht._build_core): nothing to time")
        return
    cores = os.cpu_count()
    print(f"machine: {cores} logical cores; {PAIRS} noise draws per CEEMD ({2 * PAIRS} EMDs) plus post-processing; {REPEATS} repeats")
    print("times in alternating rounds: median (lowest-highest)")
    for n, dt in CASES:
        t, x = window(n, dt)
        k_max = _default_max_imfs(n)
        print(f"\n== window of {n} samples at {dt} s ({n * dt:.2f} s, {n * dt / QPO_PERIOD:.0f} cycles of 4 Hz)")
        one_emd(x, t, k_max)

        n_py = 6
        with with_env(HHT_CORE=0):
            t_py = best(lambda: repeat_ceemd_each(x, t, n_py, PAIRS), 1)[0] / n_py
        print(f"  one repeat in Python: {1e3 * t_py:.1f} ms  ->  {REPEATS} repeats {t_py * REPEATS:.0f} s on one core")

        children = np.random.SeedSequence(0).spawn(16)
        with with_env(HHT_CORE=1), open_kernels(1) as kernels:
            rows = ceemd_post(kernels, x, t, children)
        stage_times(x, t, rows, FollowSettings(t[1] - t[0], START, BAND, "continuity", 48), children)

        rounds = 7 if n < 500 else 5 if n < 844 else 3
        thread_scaling(x, t, cores, rounds)
        fewer_repeats(x, t, cores, 2 if n < 2000 else 1)


if __name__ == "__main__":
    main()
