"""Reproduces the numbers quoted in docs/realtime_hht.md (and its zh-TW translation).

Run:  python docs/solutions/realtime_hht.py     (about ten minutes; the timings depend on the machine)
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

from _realtime import DT, decompose, phase_only_errors, realtime_errors, simulate  # noqa: E402
from demo_realtime import LAGS, SEEDS, STRIDE, WINDOW, example_runs, method_table, records  # noqa: E402
from hht import emd, instantaneous_frequency  # noqa: E402

print("== The simulated record: Poisson counts, frequency 9.5 mHz down to 6 mHz, harmonic 0.6 of the fundamental")
for ratio in (0.5, 1.0, 2.0):
    t, rate, f, clean = simulate(ratio=ratio)
    print(f"  sigma/a = {ratio}: {len(t)} bins of {DT:.4f} s, mean rate {rate.mean():.0f} counts/s, "
          f"peak-to-peak of the noise-free rate {np.ptp(clean):.0f} counts/s")

print("== Section 2: the instantaneous amplitude and frequency of the last window of the example record (CEEMDAN)")
sig_ex, runs_ex = example_runs()
e_ex, f_ex, a_ex, _ = runs_ex[-1]
t_ex, f_true_ex = sig_ex[0], sig_ex[2]
w_ex = int(round(WINDOW / DT))
cyc = int(round(125.0 / DT))
f_win = f_ex[: w_ex] * 1e3
tr_win = f_true_ex[e_ex - w_ex : e_ex] * 1e3
print(f"  amplitude: median {np.median(a_ex):.1f}, at the newest sample {a_ex[-1]:.1f}, at the oldest {a_ex[0]:.1f} counts/s")
print(f"  frequency error (mHz): at the newest sample {f_win[-1] - tr_win[-1]:+.2f}; rms over the last cycle {np.sqrt(np.mean((f_win[-cyc:] - tr_win[-cyc:]) ** 2)):.2f}; "
      f"rms over the rest of the window {np.sqrt(np.mean((f_win[:-cyc] - tr_win[:-cyc]) ** 2)):.2f}")
n_late = sum(1 for e, fr, *_ in runs_ex if fr is not None)
newest = np.array([fr[w_ex - 1] * 1e3 - f_true_ex[e - 1] * 1e3 for e, fr, *_ in runs_ex if fr is not None])
print(f"  over the {n_late} windows: rms error at the newest sample {np.sqrt(np.mean(newest ** 2)):.2f} mHz")

print(f"== Section 4: rms error (mHz) of the frequency at the lags {LAGS} s behind the newest sample (window {WINDOW:g} s, sigma/a = 1)")
table = method_table()
for m, r in table.items():
    print(f"  {m:8s} real time", np.round(r["rms"], 2), f"  whole record", np.round(r["offline"], 2),
          f"  windows without an IMF in the band: {r['failed']:.0%}   {1e3 * r['seconds']:.0f} ms per update")

print("== Section 4, where the error at the newest sample comes from: records without harmonic")
plain = [simulate(ratio=1.0, seed=s, harmonic=0.0) for s in SEEDS]
clean = [(t, c, f, c) for t, _, f, c in plain]  # the noise-free rate as the signal
print("  Hilbert transform alone on the noise-free rate (FFT)      ", np.round(phase_only_errors(plain, WINDOW, LAGS), 2))
for m in ("EMD", "CEEMDAN"):
    print(f"  {m:8s} on the noise-free rate                          ", np.round(realtime_errors(clean, WINDOW, LAGS, m, stride_s=STRIDE)["rms"], 2))
for m in ("EMD", "CEEMDAN"):
    print(f"  {m:8s} on the noisy rate, sigma/a = 1                  ", np.round(realtime_errors(plain, WINDOW, LAGS, m, stride_s=STRIDE)["rms"], 2))
print("  FIR quadrature of 2 taps + 1 coefficients: latency taps samples; read at the lag (taps + 24) samples, 250 s and 500 s")
for taps in (24, 47, 94):
    lags = [round((taps + 24) * DT), 250.0, 500.0]
    alone = phase_only_errors(plain, WINDOW, lags, taps=taps)
    noisy = realtime_errors(plain, WINDOW, lags, "CEEMDAN", stride_s=STRIDE, taps=taps)["rms"]
    print(f"  taps {taps:2d} ({taps * DT:3.0f} s), lags {lags}: noise-free rate alone {np.round(alone, 2)}, CEEMDAN on the noisy rate {np.round(noisy, 2)}")

print("== Section 4, the spread between records: CEEMDAN, sigma/a = 1, lags", LAGS)
for h in (0.6, 0.0):
    for s in SEEDS:
        r = realtime_errors([simulate(ratio=1.0, seed=s, harmonic=h)], WINDOW, LAGS, "CEEMDAN", stride_s=STRIDE)["rms"]
        print(f"  harmonic {h}, seed {s}:", np.round(r, 2))

print("== Section 5: CEEMDAN, noise and window length")
for ratio in (0.5, 1.0, 2.0):
    print(f"  sigma/a = {ratio}:", np.round(realtime_errors(records(ratio), WINDOW, LAGS, "CEEMDAN", stride_s=STRIDE)["rms"], 2))
for win in (750.0, 1125.0, 2250.0):
    print(f"  window {win:g} s:", np.round(realtime_errors(records(1.0), win, LAGS, "CEEMDAN", stride_s=STRIDE)["rms"], 2))

print("== Section 6: which IMF to follow (CEEMDAN, sigma/a = 1)")
sigs = records(1.0)
for rule in ("energy", "continuity"):
    res = realtime_errors(sigs, WINDOW, LAGS, "CEEMDAN", stride_s=STRIDE, rule=rule)
    print(f"  {rule:10s}", np.round(res["rms"], 2), f"failed {res['failed']:.0%}")

print("== Section 6: the phase difference lag L (samples), CEEMDAN, continuity rule")
for lag in (24, 48, 94):
    print(f"  L = {lag}:", np.round(realtime_errors(sigs, WINDOW, LAGS, "CEEMDAN", stride_s=STRIDE, lag=lag)["rms"], 2))

print("== Section 6: one window (CEEMDAN, no harmonic, sigma/a = 1, window ending at bin 5000): median frequency of each IMF and its correlation with the noise-free rate")
t, rate, _, clean = simulate(ratio=1.0, harmonic=0.0)
w = int(round(WINDOW / DT))
imfs = decompose(rate[5000 - w : 5000], t[5000 - w : 5000], "CEEMDAN")
for k, imf in enumerate(imfs):
    med = 1e3 * np.median(instantaneous_frequency(imf, 1 / DT).frequency)
    r = np.corrcoef(imf, clean[5000 - w : 5000])[0, 1] if imf.std() > 0 else float("nan")
    print(f"  IMF {k}: median {med:.1f} mHz, correlation {r:.2f}")

print("== Section 7: time of one EMD of a window of 1125 s against the bin width")
for dt in (4 / 3, 0.1, 0.01, 0.001):
    n = int(round(1125.0 / dt))  # the window of the tracker: 844 samples at 1.333 s
    t, rate, _, _ = simulate(duration=1125.0 + 2 * dt, dt=dt, ratio=1.0)
    t, rate = t[:n], rate[:n]
    t0 = time.perf_counter()
    emd(rate, t=t)
    print(f"  bin {dt:.4g} s: {len(t)} samples, {time.perf_counter() - t0:.4f} s")

print("== Exercise 1: rms error (mHz) of guessing the mean frequency of the record for every window")
f = simulate()[2]
print(f"  {1e3 * np.std(f):.2f}   (a straight drift from {f[0] * 1e3:.2f} to {f[-1] * 1e3:.2f} mHz: width / sqrt(12) = {(f[0] - f[-1]) * 1e3 / np.sqrt(12):.2f})")
# the same guess scored where the tables score: window ends every STRIDE from the first full window, at each lag
w, st = int(round(WINDOW / DT)), int(round(STRIDE / DT))
ends = range(w, len(f) + 1, st)
base = np.array([1e3 * np.sqrt(np.mean([(f[e - 1 - int(round(s / DT))] - f.mean()) ** 2 for e in ends])) for s in LAGS])
print(f"  at the scored times (window ends every {STRIDE:g} s, lags {LAGS} s):", np.round(base, 3))
lag0 = [table[m]["rms"][0] / base[0] for m in table]
print("  lag-0 rms error over this baseline: " + ", ".join(f"{m} {x:.2f}" for m, x in zip(table, lag0))
      + f"  (from {min(lag0):.2f} to {max(lag0):.2f})")
