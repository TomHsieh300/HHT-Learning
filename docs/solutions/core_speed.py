"""Timings of the public functions on the Python reference and on the compiled core.

Run:  python docs/solutions/core_speed.py             table of every function, both columns
      python docs/solutions/core_speed.py demos       the tutorial demo scripts end to end
      python docs/solutions/core_speed.py one HHT_CORE=1   (internal) one column, as JSON

Each column runs in its own process with HHT_CORE=0 (reference) or HHT_CORE=1 (core), so the two never
share a warm cache. A function is timed by repeating it until 0.3 s have passed and taking the median
of the repeats; the table prints milliseconds per call. HHT_THREADS / n_jobs are left at their defaults
except where the row says otherwise. The numbers depend on the machine.
"""

from __future__ import annotations

import json
import os
import pathlib
import statistics
import subprocess
import sys
import time

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

import numpy as np  # noqa: E402

import hht  # noqa: E402


def signal(n: int, seed: int = 0) -> tuple[np.ndarray, np.ndarray]:
    t = np.arange(n) / 100.0
    noise = 0.3 * np.random.default_rng(seed).standard_normal(n)
    return t, np.sin(2 * np.pi * 5 * t) + 1.5 * np.sin(2 * np.pi * 0.7 * t) + noise


def cases() -> dict:
    """name -> zero-argument callable, on inputs built once."""
    _, x2k = signal(2000)
    _, x20k = signal(20000)
    imfs2k = hht.emd(x2k).imfs
    imfs20k = hht.emd(x20k).imfs
    knots = np.linspace(0.0, 1999.0, 200)
    values = np.sin(knots / 9.0)
    queries = np.arange(2000.0)
    spec = hht.hilbert_spectrum(imfs2k, 100.0)
    return {
        "find_extrema (n=2000)": lambda: hht.find_extrema(x2k),
        "natural_cubic_spline (200 knots, 2000 queries)": lambda: hht.natural_cubic_spline(knots, values, queries),
        "emd (n=2000)": lambda: hht.emd(x2k),
        "emd (n=20000)": lambda: hht.emd(x20k),
        "emd, rilling/none/linear (n=2000)": lambda: hht.emd(x2k, stopping="rilling", boundary="none", interpolation="linear"),
        "eemd (n=2000, 20 draws)": lambda: hht.eemd(x2k, n_ensemble=20, seed=0),
        "eemd complementary (n=2000, 20 draws)": lambda: hht.eemd(x2k, n_ensemble=20, seed=0, complementary=True),
        "ceemdan (n=2000, 20 draws)": lambda: hht.ceemdan(x2k, n_ensemble=20, seed=0),
        "decompose method=ceemd (n=2000, 20 draws)": lambda: hht.decompose(x2k, method="ceemd", n_ensemble=20, seed=0),
        "analytic_signal (n=2000)": lambda: hht.analytic_signal(x2k),
        "instantaneous_frequency (n=2000)": lambda: hht.instantaneous_frequency(imfs2k[0], 100.0),
        "hilbert_spectrum (6 IMFs, n=20000)": lambda: hht.hilbert_spectrum(imfs20k, 100.0),
        "marginal_spectrum (n_freq=128)": lambda: hht.marginal_spectrum(spec),
    }


def time_call(fn, budget: float = 0.3) -> float:
    """Median seconds per call over repeats that fill `budget` seconds (at least 3 repeats)."""
    fn()  # warm-up: imports, first-use costs
    runs, start = [], time.perf_counter()
    while time.perf_counter() - start < budget or len(runs) < 3:
        t0 = time.perf_counter()
        fn()
        runs.append(time.perf_counter() - t0)
    return statistics.median(runs)


def column() -> dict:
    return {name: time_call(fn) for name, fn in cases().items()}


def run_column(mode: str) -> dict | None:
    env = dict(os.environ, HHT_CORE=mode)
    r = subprocess.run([sys.executable, __file__, "one"], capture_output=True, text=True, env=env)
    if r.returncode != 0:
        print(f"HHT_CORE={mode}: {r.stderr.strip().splitlines()[-1] if r.stderr.strip() else 'failed'}", file=sys.stderr)
        return None
    return json.loads(r.stdout)


def print_table(ref: dict, core: dict | None) -> None:
    print(f"| function | reference ms | core ms | speed-up |\n|---|---:|---:|---:|")
    for name, t_ref in ref.items():
        if core is None:
            print(f"| {name} | {t_ref * 1e3:.3f} | - | - |")
        else:
            t_core = core[name]
            print(f"| {name} | {t_ref * 1e3:.3f} | {t_core * 1e3:.3f} | {t_ref / t_core:.1f}x |")


DEMOS = ["demo_emd_algorithms.py", "demo_ensemble.py", "demo_realtime.py", "demo_hilbert_spectrum.py", "demo_user_guide.py"]


def time_demo(script: str, mode: str) -> float | None:
    env = dict(os.environ, HHT_CORE=mode, MPLBACKEND="Agg")
    t0 = time.perf_counter()
    r = subprocess.run([sys.executable, str(ROOT / "docs" / script)], capture_output=True, text=True, env=env, cwd=ROOT)
    return time.perf_counter() - t0 if r.returncode == 0 else None


def demos_table() -> None:
    print("| demo | reference s | core s | speed-up |\n|---|---:|---:|---:|")
    for script in DEMOS:
        ref, core = time_demo(script, "0"), time_demo(script, "1")
        if ref is None or core is None:
            print(f"| {script} | {'failed' if ref is None else f'{ref:.1f}'} | {'failed' if core is None else f'{core:.1f}'} | - |")
        else:
            print(f"| {script} | {ref:.1f} | {core:.1f} | {ref / core:.1f}x |")


if __name__ == "__main__":
    arg = sys.argv[1] if len(sys.argv) > 1 else ""
    if arg == "one":
        print(json.dumps(column()))
    elif arg == "demos":
        demos_table()
    else:
        print_table(run_column("0"), run_column("1"))
