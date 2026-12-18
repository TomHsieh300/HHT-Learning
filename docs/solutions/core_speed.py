"""Timings of the public functions on the Python reference and on the compiled core.

Run:  python docs/solutions/core_speed.py [rounds]   table of every function, both columns (default 3 rounds)
      python docs/solutions/core_speed.py big        the sizes of bench_parallel.py, on both columns
      python docs/solutions/core_speed.py hilbert    the Hilbert stage of the repeated CEEMD (Kernels.analytic_rows, follow_rows)
      python docs/solutions/core_speed.py demos      the tutorial demo scripts end to end
      python docs/solutions/core_speed.py spectrum   where the time of a Hilbert spectrum goes
      python docs/solutions/core_speed.py one        (internal) one column, as JSON; HHT_CORE says which

Each column runs in its own process with HHT_CORE=0 (reference) or HHT_CORE=1 (core), so the two never
share a warm cache, and the columns are interleaved over several rounds because the speed of a shared
machine drifts. A function is timed by repeating it until 0.3 s have passed and taking the median of the
repeats; a round gives one such number per function and column; the table prints the median over the rounds
in milliseconds per call and, after it, the range over the rounds. The numbers depend on the machine.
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
        "eemd (n=2000, 20 draws, n_jobs=1)": lambda: hht.eemd(x2k, n_ensemble=20, seed=0, n_jobs=1),
        "ceemdan (n=2000, 20 draws, n_jobs=1)": lambda: hht.ceemdan(x2k, n_ensemble=20, seed=0, n_jobs=1),
        "decompose method=ceemd (n=2000, 20 draws)": lambda: hht.decompose(x2k, method="ceemd", n_ensemble=20, seed=0),
        "analytic_signal (n=2000)": lambda: hht.analytic_signal(x2k),
        "instantaneous_frequency (n=2000)": lambda: hht.instantaneous_frequency(imfs2k[0], 100.0),
        "hilbert_spectrum (6 IMFs, n=20000)": lambda: hht.hilbert_spectrum(imfs20k, 100.0),
        "marginal_spectrum (n_freq=128)": lambda: hht.marginal_spectrum(spec),
    }


def big_cases() -> dict:
    """The sizes of bench_parallel.py: 100 draws, records of 2000 and 20000 samples (a call takes seconds on the reference)."""
    _, x2k = signal(2000)
    _, x20k = signal(20000)
    return {
        "eemd (n=2000, 100 draws)": lambda: hht.eemd(x2k, n_ensemble=100, seed=0),
        "ceemdan (n=2000, 100 draws)": lambda: hht.ceemdan(x2k, n_ensemble=100, seed=0),
        "eemd (n=20000, 100 draws)": lambda: hht.eemd(x20k, n_ensemble=100, seed=0),
    }


def hilbert_cases() -> dict:
    """The kernels of the Hilbert stage of the repeated CEEMD, on one thread, per repeat: 9 components of n samples (the 5 s grid of the tutorial)."""
    from hht._kernels import FollowSettings, open_kernels

    settings = FollowSettings(5.0, 0.008, (0.004, 0.014), "continuity", 48)
    out = {}
    for n in (250, 500, 844, 2500):
        rows = np.random.default_rng(n).normal(size=(64, 9, n))

        def follow(rows=rows):
            with open_kernels(1) as kernels:
                kernels.follow_rows(rows, settings)

        def analytic(rows=rows):
            with open_kernels(1) as kernels:
                kernels.analytic_rows(rows.reshape(-1, rows.shape[-1]))

        out[f"follow_rows (64 repeats of 9 components, n={n})"] = follow
        out[f"analytic_rows (576 rows, n={n})"] = analytic
    return out


def time_call(fn, budget: float = 0.3) -> float:
    """Median seconds per call over repeats that fill `budget` seconds (at least 3 repeats)."""
    fn()  # warm-up: imports, first-use costs
    runs, start = [], time.perf_counter()
    while time.perf_counter() - start < budget or len(runs) < 3:
        t0 = time.perf_counter()
        fn()
        runs.append(time.perf_counter() - t0)
    return statistics.median(runs)


def column(chosen: dict) -> dict:
    return {name: time_call(fn) for name, fn in chosen.items()}


def run_column(mode: str, what: str = "one") -> dict | None:
    env = dict(os.environ, HHT_CORE=mode)
    r = subprocess.run([sys.executable, __file__, what], capture_output=True, text=True, env=env)
    if r.returncode != 0:
        print(f"HHT_CORE={mode}: {r.stderr.strip().splitlines()[-1] if r.stderr.strip() else 'failed'}", file=sys.stderr)
        return None
    return json.loads(r.stdout)


def rounds_of(rounds: int, what: str = "one") -> tuple[list[dict], list[dict]]:
    """Interleaved columns: reference, core, reference, core, ..."""
    ref, core = [], []
    for _ in range(rounds):
        ref.append(run_column("0", what))
        core.append(run_column("1", what))
    return [r for r in ref if r], [c for c in core if c]


def summary(runs: list[dict], name: str) -> tuple[float, float, float]:
    """(median, lowest, highest) of one function over the rounds."""
    values = [r[name] for r in runs]
    return statistics.median(values), min(values), max(values)


def print_table(ref: list[dict], core: list[dict]) -> None:
    print("| function | reference ms | core ms | speed-up | range over the rounds, reference / core ms |\n|---|---:|---:|---:|---|")
    for name in ref[0]:
        r, c = summary(ref, name), (summary(core, name) if core else None)
        if c is None:
            print(f"| {name} | {r[0] * 1e3:.3f} | - | - | {r[1] * 1e3:.3f}-{r[2] * 1e3:.3f} / - |")
        else:
            print(f"| {name} | {r[0] * 1e3:.3f} | {c[0] * 1e3:.3f} | {r[0] / c[0]:.1f}x | "
                  f"{r[1] * 1e3:.3f}-{r[2] * 1e3:.3f} / {c[1] * 1e3:.3f}-{c[2] * 1e3:.3f} |")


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


def spectrum_profile() -> None:
    """Share of the time of hilbert_spectrum (6 IMFs, n=20000) spent in each step, by cProfile (NumPy's FFT is compiled)."""
    import cProfile
    import pstats

    _, x = signal(20000)
    imfs = hht.emd(x).imfs
    hht.hilbert_spectrum(imfs, 100.0)
    profiler = cProfile.Profile()
    profiler.enable()
    for _ in range(10):
        hht.hilbert_spectrum(imfs, 100.0)
    profiler.disable()
    stats = pstats.Stats(profiler)
    total = stats.total_tt
    print("| step | share of the call |\n|---|---:|")
    for key, (_, _, tottime, _, _) in sorted(stats.stats.items(), key=lambda kv: -kv[1][2])[:6]:
        print(f"| {key[2]} | {tottime / total:.0%} |")


if __name__ == "__main__":
    arg = sys.argv[1] if len(sys.argv) > 1 else ""
    if arg == "one":
        print(json.dumps(column(cases())))
    elif arg == "bigcolumn":
        print(json.dumps(column(big_cases())))
    elif arg == "hilbertcolumn":
        print(json.dumps(column(hilbert_cases())))
    elif arg == "hilbert":
        print_table(*rounds_of(5, "hilbertcolumn"))
    elif arg == "big":
        print_table(*rounds_of(2, "bigcolumn"))
    elif arg == "demos":
        demos_table()
    elif arg == "spectrum":
        spectrum_profile()
    else:
        print_table(*rounds_of(int(arg) if arg.isdigit() else 3))
