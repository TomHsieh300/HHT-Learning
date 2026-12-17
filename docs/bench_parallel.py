"""Timing of eemd and ceemdan against n_jobs, quoted in docs/user_guide.md.

Run:  python docs/bench_parallel.py        (about 5 minutes; the numbers depend on the machine)

Not named demo_*.py on purpose: it is a benchmark, not a tutorial experiment, so
the slow smoke test does not run it. The ``__main__`` guard is required on
Windows and macOS, where worker processes re-import this file.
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


def main() -> None:
    print(f"logical cores: {os.cpu_count()}, n_ensemble={N_ENSEMBLE}, seed=0")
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


if __name__ == "__main__":
    main()
