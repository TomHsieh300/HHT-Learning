"""Reproduces the numbers quoted in the Solutions section of docs/hilbert_transform.md.

Run:

    python docs/solutions/hilbert_transform.py

NumPy only (no figures are written).  Choices not stated in the text:
Exercise 1 distance bins are |i + 0.5 - 100 k| samples from the nearest jump;
Exercise 4 uses beta = r f0 / fm - 1 for the ratio r = (beta+1) fm / f0 and a
10 s record at 100 Hz; Exercise 5 uses standard-normal random data (seed 0) with
mean 3 for the non-zero-mean case.
"""

from __future__ import annotations

import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from hht import hilbert  # noqa: E402

print("== Exercise 1: square wave ==")
N = 1000
t = (np.arange(N) + 0.5) / N
x = np.sign(np.sin(2 * np.pi * 5 * t))
ideal = (2 / np.pi) * np.log(np.abs(np.tan(np.pi * 5 * t)))
err = np.abs(hilbert(x) - ideal)
pos = np.arange(N) + 0.5
d = np.abs(pos - 100 * np.round(pos / 100))
for lo, hi in [(0, 2), (2, 5), (5, 10), (10, 20), (20, 50)]:
    m = (d >= lo) & (d < hi) if hi < 50 else (d >= lo) & (d <= hi)
    print(f"Ex1 distance {lo}-{hi}: max error = {err[m].max():.3f}")
print(f"Ex1 median error = {np.median(err):.3f}")
print(f"Ex1 largest error = {err.max():.3f} at distance {d[np.argmax(err)]} samples")

print("== Exercise 2: 52 vs 52.5 cycles ==")
fs, n = 100.0, 1000
t = np.arange(n) / fs
for cycles in (52, 52.5):
    f0 = cycles / 10.0
    x = np.cos(2 * np.pi * f0 * t)
    e = np.abs(hilbert(x) - np.sin(2 * np.pi * f0 * t))
    print(f"Ex2 {cycles} cycles: x[0]={x[0]:.3f} x[N-1]={x[-1]:.3f} "
          f"max err={e.max():.3g} at index {np.argmax(e)} err[0]={e[0]:.3g} "
          f"count>1e-3={int((e > 1e-3).sum())} of {n} "
          f"mean err samples 250..750={e[250:750].mean():.4f} "
          f"max err 250..750={e[250:750].max():.4f}")
    print(f"Ex2 {cycles} cycles: wrap jump x[0]-x[N-1] = {x[0]-x[-1]:.3f}")

print("== Exercise 3: 63-tap FIR ==")
taps, m = 63, 31
k = np.arange(-m, m + 1)
h = np.zeros(taps)
odd = k % 2 != 0
h[odd] = 2 / (np.pi * k[odd])
h *= np.hamming(taps)
fs, n = 100.0, 4000
t = np.arange(n) / fs
freqs = np.linspace(0.5, 49.5, 40)
gain = []
for f in freqs:
    y = np.convolve(np.cos(2 * np.pi * f * t), h, mode="same")
    gain.append(np.sqrt(2 * np.mean(y[200:-200] ** 2)))
gain = np.array(gain)
mid = (freqs >= 3.0) & (freqs <= 47.0)
print(f"Ex3 gain range for 3.0..47.0 Hz: {gain[mid].min():.3f} .. {gain[mid].max():.3f}")
low = gain < 0.99
print(f"Ex3 tones below 0.99: {int(low.sum())}")
for f, g in zip(freqs[low], gain[low]):
    print(f"Ex3   f = {f:.2f} Hz gain = {g:.3f}")
ff = np.linspace(0, 50, 200001)
w = 2 * np.pi * ff / fs
resp = np.abs(np.exp(-1j * np.outer(w, k)) @ h)
ok = ff[resp >= 0.99]
print(f"Ex3 exact band gain>=0.99: {ok.min():.2f} Hz to {ok.max():.2f} Hz; "
      f"as fraction of fs: {ok.min()/fs*100:.2f} percent; peak gain {resp.max():.3f}")

print("== Exercise 4: FM carrier ==")
f0, T = 20.0, 10.0
t = np.arange(int(T * 100)) / 100.0
ratios = [0.3, 0.5, 0.7, 0.8, 0.9, 1.0, 1.1, 1.3, 1.6]
for fm in (1, 2, 5):
    row = []
    for r in ratios:
        beta = r * f0 / fm - 1
        ph = 2 * np.pi * f0 * t + beta * np.sin(2 * np.pi * fm * t)
        row.append(np.max(np.abs(hilbert(np.cos(ph)) - np.sin(ph))))
    print(f"Ex4 fm={fm}: " + "  ".join(f"{r}:{e:.3g}" for r, e in zip(ratios, row)))

print("== Exercise 5: discrete checks ==")
rng = np.random.default_rng(0)
for N in (1024, 1001):
    x = rng.standard_normal(N) + 3.0
    print(f"Ex5 N={N}: sum(x*H x) = {np.sum(x*hilbert(x)):.2g}, sum x^2 = {np.sum(x**2):.3g}")
for N in (1001, 1024):
    x = rng.standard_normal(N)
    x -= x.mean()
    print(f"Ex5 N={N} zero-mean: sum x^2 - sum y^2 = {np.sum(x**2)-np.sum(hilbert(x)**2):.3g}")
    X = np.fft.fft(x)
    if N % 2 == 0:
        print(f"Ex5   Nyquist bin energy |X[N/2]|^2/N = {abs(X[N//2])**2/N:.3g}")
