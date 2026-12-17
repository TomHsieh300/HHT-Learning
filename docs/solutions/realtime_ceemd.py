"""Reproduces the numbers of the CEEMD-repeated-1000-times section of docs/realtime_hht.md (and its zh-TW translation).

The pipeline of Hsieh & Chou (2020) and Su et al. (2015): a complete CEEMD with post-processing EMD, repeated with
different white noise, the QPO IMF followed in each repeat, mean and standard deviation of the instantaneous
frequency and amplitude over the repeats.

Run:  python docs/solutions/realtime_ceemd.py     (about fifteen minutes on four or more cores)
"""

from __future__ import annotations

import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "docs"))

from _realtime import DT, realtime_errors, repeat_ceemd, repeat_stats, repeat_updates, run_parallel  # noqa: E402
from demo_realtime import LAGS, STRIDE, WINDOW, records  # noqa: E402

PAIRS = 10  # noise draws per CEEMD (each used as +w and -w, so 20 EMDs), a choice made here: the papers do not give it
REPEATS = 100  # repeats per window in the lag tables
FULL = 1000  # the repeats of the papers
RS = (1, 10, 30, 100)  # repeat counts compared in the lag table (prefixes of the REPEATS repeats)
BIG_WINDOWS = (4500, 8800)  # newest samples of the two windows decomposed 1000 times, on record 0


def counts(a):
    """{value: how many} of an integer array, as plain ints."""
    values, n = np.unique(a, return_counts=True)
    return {int(v): int(c) for v, c in zip(values, n)}


def rms(a):
    return 1e3 * float(np.sqrt(np.mean(np.square(a))))


def main():
    sigs = records(1.0)
    w = int(round(WINDOW / DT))

    print("== Section A: cost of the repeats")
    t0 = time.perf_counter()
    sig0 = sigs[0]
    repeat_ceemd(sig0[1][4500 - w : 4500], sig0[0][4500 - w : 4500], 10, PAIRS, previous=0.0075, seed=0)
    one = (time.perf_counter() - t0) / 10
    print(f"  one repeat (CEEMD of {PAIRS} pairs = {2 * PAIRS} EMDs + post-processing) of a window of {w} samples: {one:.3f} s")
    print(f"  {FULL} repeats in one process: {one * FULL:.0f} s; the bin width is {DT:.2f} s, so one update takes {one * FULL / DT:.0f} bins")

    print(f"== Section B: {FULL} repeats on two windows, and how the mean and the spread depend on the number of repeats")
    jobs = [(repeat_ceemd, (sig0[1][e - w : e], sig0[0][e - w : e], FULL, PAIRS), {"previous": 0.0075, "seed": [0, e]}) for e in BIG_WINDOWS]
    t0 = time.perf_counter()
    big = run_parallel(jobs)
    print(f"  wall time of the two windows in two processes: {time.perf_counter() - t0:.0f} s")
    for e, r in zip(BIG_WINDOWS, big):
        f_true = sig0[2][e - w : e]
        m_full, _ = r.mean_std("freq")
        print(f"  window ending at sample {e}: {len(r.freq)} repeats found an IMF in the band, {r.failed} did not; chosen IMF (0 = fastest) "
              f"counts {counts(r.indices)}; median frequency of the repeats {1e3 * np.median(r.medians):.2f} mHz")
        for n in (1, 10, 30, 100, 300, 1000):
            sub = r.head(n)
            m, sd = sub.mean_std("freq")
            err = lambda lag_s: 1e3 * (m[w - 1 - int(round(lag_s / DT))] - f_true[w - 1 - int(round(lag_s / DT))])
            print(f"    n={n:5d}: mean-frequency change from n=1000 (rms over the window) {rms(m - m_full):.3f} mHz;"
                  f" error at the newest sample {err(0):+.2f}, at 125 s {err(125):+.2f} mHz;"
                  f" sigma at the newest sample {1e3 * sd[-1]:.2f}, at 125 s {1e3 * sd[w - 1 - int(round(125 / DT))]:.2f} mHz")
        sig_flag = r.significant()
        print(f"    significant (mean amplitude above the time average of its 3-sigma lower limit): {100 * sig_flag.mean():.0f}% of the samples,"
              f" {100 * sig_flag[-int(round(125 / DT)):].mean():.0f}% in the last 125 s")

    print(f"== Section C: the four records, {REPEATS} repeats per window, window {WINDOW:g} s every {STRIDE:g} s")
    jobs = [(repeat_updates, (sig, WINDOW, REPEATS, STRIDE), {"n_ensemble": PAIRS}) for sig in sigs]
    t0 = time.perf_counter()
    all_runs = run_parallel(jobs)
    print(f"  {sum(len(r) for r in all_runs)} windows, wall time {time.perf_counter() - t0:.0f} s")
    print(f"  rms error (mHz) of the mean frequency at the lags {LAGS} s behind the newest sample")
    for n in RS:
        errs = [repeat_stats(s, r, LAGS, n) for s, r in zip(sigs, all_runs)]
        row = [rms(np.concatenate([e[lag][0] for e in errs])) for lag in LAGS]
        print(f"  CEEMD + post-processing, {n:3d} repeats: " + " ".join(f"{x:5.2f}" for x in row))
    cdn = realtime_errors(sigs, WINDOW, LAGS, "CEEMDAN", stride_s=STRIDE)
    print("  CEEMDAN, one run of 30 members (the tracker of the tables): " + " ".join(f"{x:5.2f}" for x in cdn["rms"]))
    jobs = [(repeat_updates, (sig, WINDOW, 30, STRIDE), {"n_ensemble": PAIRS, "post": False}) for sig in sigs]
    no_post = run_parallel(jobs)
    errs = [repeat_stats(s, r, LAGS) for s, r in zip(sigs, no_post)]
    print("  CEEMD without post-processing, 30 repeats: " + " ".join(f"{rms(np.concatenate([e[lag][0] for e in errs])):5.2f}" for lag in LAGS))

    print(f"== Section D: does the spread over the repeats say how wrong the mean is? ({REPEATS} repeats)")
    errs = [repeat_stats(s, r, LAGS) for s, r in zip(sigs, all_runs)]
    for lag in LAGS:
        err = np.concatenate([e[lag][0] for e in errs])
        sd = np.concatenate([e[lag][1] for e in errs])
        flag = np.concatenate([e[lag][2] for e in errs])
        inside = np.abs(err) <= 3 * sd
        print(f"  lag {lag:5.0f} s: rms error {rms(err):5.2f} mHz, median sigma {1e3 * np.median(sd):5.2f} mHz, "
              f"|error| <= 3 sigma in {100 * inside.mean():3.0f}% of the windows; "
              f"significant in {100 * flag.mean():3.0f}%, rms error where significant {rms(err[flag]) if flag.any() else float('nan'):5.2f}, "
              f"where not {rms(err[~flag]) if (~flag).any() else float('nan'):5.2f}")

    print("== Section E: which IMF is followed, and how often none lies in the band")
    idx = np.concatenate([r.indices for runs in all_runs for _, r, _ in runs if r is not None])
    failed = sum(r.failed for runs in all_runs for _, r, _ in runs if r is not None)
    none = sum(r is None for runs in all_runs for _, r, _ in runs)
    print(f"  chosen IMF (0 = fastest) over all repeats: {counts(idx)}; repeats without an IMF in the band: {failed}; windows without any: {none}")


if __name__ == "__main__":
    main()
