"""Reproduces the timings of the compiled-core section of docs/realtime_hht.md (and its zh-TW translation).

The repeated CEEMD of a window of about ten cycles of a 4 Hz oscillation in noise, as a Hz-range QPO of 0.01 s bins
(Su et al. 2015) or 0.001 s bins would give it, timed in the Python reference and on the compiled core with one and
with several threads.

The band of the tracker (docs/_realtime.py) is that of the 8 mHz QPO, so the time axis is stretched by 500: 4 Hz at 0.01 s
becomes 8 mHz at 5 s. Nothing in the EMD, the CEEMD or the selection depends on the unit of time, so the timings are those
of the real window; only the band and the nominal frequency of the tracker need that stretch.

Needs the compiled core:  python -m hht._build_core   Run:  python docs/solutions/realtime_core.py
"""

from __future__ import annotations

import os
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "docs"))

from _realtime import _follow_rows, repeat_ceemd  # noqa: E402
from hht import _core, emd  # noqa: E402
from hht.ensemble import _default_max_imfs  # noqa: E402

STRETCH = 500.0
PAIRS = 10  # noise draws per CEEMD, as in the tutorial: 20 EMDs
REPEATS = 1000
CASES = ((250, 0.01), (500, 0.01), (2500, 0.001))  # samples, bin width in seconds (windows of 2.5 s, 5 s, 2.5 s)
QPO_PERIOD = 0.25  # s, one cycle of 4 Hz


def window(n, dt, seed=0):
    """About ten (n=250, 2500) or twenty (n=500) cycles of 4 Hz with a second harmonic and Gaussian noise, in stretched time."""
    t = np.arange(n) * dt * STRETCH
    rng = np.random.default_rng(seed)
    f = 4.0 / STRETCH
    return t, np.cos(2 * np.pi * f * t) + 0.5 * np.cos(4 * np.pi * f * t + 0.7) + rng.normal(0, 0.8, n)


def best(fn, runs):
    """The shortest of `runs` timings of fn(), in seconds (the first call is a warm-up and is not counted; the machine is shared, so the shortest is the best estimate)."""
    fn()
    out = []
    for _ in range(runs):
        t0 = time.perf_counter()
        fn()
        out.append(time.perf_counter() - t0)
    return min(out)


def with_env(**env):
    class Ctx:
        def __enter__(self):
            self.old = {k: os.environ.get(k) for k in env}
            os.environ.update({k: str(v) for k, v in env.items()})

        def __exit__(self, *exc):
            for k, v in self.old.items():
                os.environ.pop(k, None) if v is None else os.environ.__setitem__(k, v)

    return Ctx()


def main():
    if not _core.available():
        print("the compiled core is not built (python -m hht._build_core): nothing to time")
        return
    cores = os.cpu_count()
    print(f"machine: {cores} logical cores; {PAIRS} noise draws per CEEMD ({2 * PAIRS} EMDs) plus post-processing; {REPEATS} repeats")
    for n, dt in CASES:
        t, x = window(n, dt)
        k_max = _default_max_imfs(n)
        print(f"\n== window of {n} samples at {dt} s ({n * dt:.2f} s, {n * dt / QPO_PERIOD:.0f} cycles of 4 Hz)")

        py = best(lambda: emd(x, t=t, max_imfs=k_max), 5)
        c = best(lambda: _core.emd(x, t=t, max_imfs=k_max), 50)
        print(f"  one EMD:  Python {1e3 * py:.2f} ms,  C {1e6 * c:.0f} us  ({py / c:.0f} times)")

        n_py = 6
        with with_env(HHT_CORE=0):
            t_py = best(lambda: repeat_ceemd(x, t, n_py, PAIRS), 1) / n_py
        print(f"  one repeat in Python: {1e3 * t_py:.1f} ms  ->  {REPEATS} repeats {t_py * REPEATS:.0f} s on one core")

        # the stages of one repeat on one thread
        scale = 0.2 * float(np.std(x))
        children = np.random.SeedSequence(0).spawn(16)
        t0 = time.perf_counter()
        noise = np.array([scale * np.random.default_rng(ch).standard_normal((PAIRS, n)) for ch in children])
        t_noise = (time.perf_counter() - t0) / len(children)
        t0 = time.perf_counter()
        rows = _core.ceemd(x, t, noise, k_max, True)
        t_core = (time.perf_counter() - t0) / len(children)
        t0 = time.perf_counter()
        _follow_rows(rows, t[1] - t[0], None, "continuity", 48)
        t_follow = (time.perf_counter() - t0) / len(children)
        print(f"  one repeat on the core, by stage: noise {1e3 * t_noise:.2f} ms, CEEMD + post-processing {1e3 * t_core:.2f} ms, "
              f"Hilbert transform and selection {1e3 * t_follow:.2f} ms")

        one = None
        for threads in sorted({1, 2, 4, 8, 12, cores}):
            if threads > cores:
                continue
            with with_env(HHT_CORE=1, HHT_THREADS=threads):
                r = repeat_ceemd(x, t, 50, PAIRS)
                assert r.failed < 50, "no repeat found an IMF in the band"
                sec = best(lambda: repeat_ceemd(x, t, REPEATS, PAIRS), 5 if n < 2000 else 3)
            one = sec if threads == 1 else one
            print(f"  {REPEATS} repeats, {threads:2d} thread{'s' if threads > 1 else ' '}: {sec:6.3f} s"
                  f"  ({one / sec:4.1f} times one thread; {REPEATS * QPO_PERIOD / sec:5.0f} repeats fit in one QPO period of {QPO_PERIOD} s,"
                  f" {REPEATS * dt / sec:5.0f} in one bin of {dt} s)")
        print(f"  {REPEATS} repeats: Python on one core {t_py * REPEATS:.0f} s, the core on {cores} threads {sec:.3f} s ({t_py * REPEATS / sec:.0f} times)")


if __name__ == "__main__":
    main()
