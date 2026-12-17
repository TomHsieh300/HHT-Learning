"""Reproduces the numbers quoted in docs/wavelet_analysis.md (and its zh-TW translation).

Run:  python docs/solutions/wavelet_analysis.py
"""

from __future__ import annotations

import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "docs"))

from _tfr import cwt, morlet_hat, stft  # noqa: E402
from demo_wavelet import FS, W0, centre_frequency, bank_moduli, coefficient, haar_decompose, haar_reconstruct, morlet, one_measurement_cases, rebuild_rows, rebuild_signal, test_signal, widths  # noqa: E402

print("== Ex 1: the Morlet wavelet's frequency response peaks at w0 / (2 pi s)")
for f in (0.5, 1.0, 2.0, 4.0):
    s = W0 / (2 * np.pi * f)
    om = np.linspace(0.01, 2 * np.pi * 10, 200000)
    peak = om[np.argmax(morlet_hat(om, s))] / (2 * np.pi)
    print(f"  f = {f} Hz: scale {s:.4f} s, peak of the response at {peak:.4f} Hz")

print("== Ex 2: widths of the Morlet wavelet (sigma_t, sigma_f, their product 2 pi sigma_t sigma_f, sigma_f / f)")
for f in (0.5, 1.0, 2.0, 4.0, 8.0):
    st, sf = widths(f)
    print(f"  f = {f:4.1f} Hz: sigma_t {st:.4f} s, sigma_f {sf:.4f} Hz, 2 pi product {2 * np.pi * st * sf:.4f}, sigma_f/f {sf / f:.4f}")

print("== Ex 3: size of the response to a click at t = 10 s, as the standard deviation in time of |W|^2 at each frequency")
t, x = test_signal()
click = np.zeros_like(t)
click[int(10 * FS)] = 1.0
for f in (1.0, 2.0, 4.0, 8.0):
    w = cwt(click, FS, np.array([f]))[0] ** 2
    st = np.sqrt(np.sum(w * (t - 10) ** 2) / np.sum(w))
    print(f"  Morlet at {f} Hz: {st:.3f} s")
for win in (0.25, 1.0, 4.0):
    f_, tt, S = stft(click, FS, win, hop_s=0.01)
    p = S[np.argmin(np.abs(f_ - 4.0))] ** 2
    print(f"  STFT window {win} s, at 4 Hz: {np.sqrt(np.sum(p * (tt - 10) ** 2) / np.sum(p)):.3f} s")
for f in (1.0, 2.0, 4.0, 8.0):
    f_, tt, S = stft(click, FS, 1.0, hop_s=0.01)
    p = S[np.argmin(np.abs(f_ - f))] ** 2
    print(f"  STFT window 1 s, at {f} Hz: {np.sqrt(np.sum(p * (tt - 10) ** 2) / np.sum(p)):.3f} s")

print("== Ex 4: Haar transform (n = 64): orthonormality and perfect reconstruction")
rng = np.random.default_rng(0)
x = rng.standard_normal(64)
det, a = haar_decompose(x, 4)
print("  energy of x:", float(np.sum(x**2)), " energy of the coefficients:", float(sum(np.sum(d**2) for d in det) + np.sum(a**2)))
print("  max reconstruction error:", float(np.max(np.abs(haar_reconstruct(det, a) - x))))
step = np.where(np.arange(64) < 21, 0.0, 1.0)
det, a = haar_decompose(step, 3)
print("  step at sample 21: nonzero detail coefficients per level:", [int(np.sum(np.abs(d) > 1e-12)) for d in det], "of", [len(d) for d in det])

print("== Ex 5: edge effect: |W| at 1.37 Hz of a unit tone of that frequency (30 s), zero-padded by 10 s each side")
tt = np.arange(0, 30, 1 / FS)
xx = np.cos(2 * np.pi * 1.37 * tt)
w = cwt(xx, FS, np.array([1.37]), edge=1000)[0]
mid = w[len(w) // 2]
s_ = W0 / (2 * np.pi * 1.37)
print("  scale s =", round(s_, 3), "s")
for sec in (0.0, 0.25, 0.5, 1.0, 1.5, 2.0, 3.0):
    print(f"  {sec} s from the start: {w[int(sec * FS)] / mid:.3f}")

print("== Ex 6: coefficients by the definition, for x(t) = cos(2 pi t) sampled at 100 Hz for 30 s")
tt = np.arange(0, 30, 1 / FS)
xc = np.cos(2 * np.pi * tt)
s1 = W0 / (2 * np.pi * 1.0)
print("  the 1 Hz wavelet (s = %.4f s) at tau = 10, 10.25, 10.5, 10.75 s:" % s1)
for tau in (10.0, 10.25, 10.5, 10.75):
    w = coefficient(xc, tt, tau, s1)
    print(f"    tau = {tau}: W = {w.real:+.4f} {w.imag:+.4f} i, |W| = {abs(w):.4f}")
print("  |W| at tau = 15 s for wavelets of other frequencies:")
for f in (0.5, 1.0, 2.0, 4.0):
    print(f"    {f} Hz: {abs(coefficient(xc, tt, 15.0, W0 / (2 * np.pi * f))):.2e}")
print("  a constant signal, 1 Hz wavelet:", f"{abs(coefficient(np.ones_like(tt), tt, 15.0, s1)):.2e}")
fast = cwt(xc, FS, [1.0, 2.0])[:, 1500]
print("  FFT computation vs the definition at tau = 15 s (1 Hz, 2 Hz):", [f"{v:.6f}" for v in fast],
      [f"{abs(coefficient(xc, tt, 15.0, W0 / (2 * np.pi * f))):.6f}" for f in (1.0, 2.0)])
print("  sqrt(2) pi^(1/4) / 2 =", round(float(np.sqrt(2) * np.pi**0.25 / 2), 4))
print("  one measurement, the 1 Hz wavelet at tau = 10 s: a (cosine packet) and b (sine packet) for four signals:")
t10, cases10 = one_measurement_cases()
for label, x10 in cases10:
    w10 = coefficient(x10, t10, 10.0, s1)
    print(f"    {label}: a = {w10.real + 0.0:+.4f}, b = {w10.imag + 0.0:+.4f}")

print("== Ex 7: the signal as the sum of its rows (82 frequencies from 0.25 to 15 Hz, 5 % steps)")
tr, xr = rebuild_signal()
wr, yr = rebuild_rows(xr)
inner = (tr > 3) & (tr < 37)
print(f"  rms of the signal {np.sqrt(np.mean(xr[inner] ** 2)):.4f}, rms of the rebuilt minus the signal {np.sqrt(np.mean((yr - xr)[inner] ** 2)):.5f},"
      f" largest difference {np.max(np.abs((yr - xr)[inner])):.5f}")
wc, yc = rebuild_rows(xr + 1.0)
print(f"  the same signal plus a constant 1: mean of the signal {np.mean((xr + 1.0)[inner]):.3f}, mean of the rebuilt {np.mean(yc[inner]):.5f}")
print("== reading the frequency: |W| of a 1 Hz cosine at tau = 10 s for the wavelets of 0.5, 1, 2 and 4 Hz")
print(" ", {f: f"{v:.4g}" for f, v in bank_moduli().items()})
