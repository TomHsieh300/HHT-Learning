"""Reproduces the numbers quoted in docs/fourier_analysis.md (and its zh-TW translation).

Run:  python docs/solutions/fourier_analysis.py
"""

from __future__ import annotations

import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "docs"))

from demo_fourier import (  # noqa: E402
    FS, aliased_frequency, amplitude, far_leakage_db, gaussian_uncertainty, gibbs_overshoot,
    hann_uncertainty, peak_amplitude, peak_count, resolved, square_partial_sum, tone,
)

print("== Ex 1: square-wave coefficients b_k = 4/(pi k) for odd k, by numerical integration")
n = 200000
t = (np.arange(n) + 0.5) / n  # one period, midpoint rule
sq = np.sign(np.sin(2 * np.pi * t))
for k in (1, 2, 3, 5, 7):
    bk = 2 * np.mean(sq * np.sin(2 * np.pi * k * t))
    print(f"  k = {k}: numerical {bk:.6f}   4/(pi k) = {4 / (np.pi * k) if k % 2 else 0.0:.6f}")

print("== Ex 2: Gibbs overshoot above the level 1 (jump of 2)")
for k in (9, 49, 199, 999):
    print(f"  harmonics up to {k}: overshoot {gibbs_overshoot(k):.5f}")
u = (np.arange(2000000) + 0.5) * np.pi / 2000000  # Si(pi) = integral of sin(u)/u over 0..pi, midpoint rule
print("  limit (2/pi) Si(pi) - 1 =", 2 / np.pi * float(np.sum(np.sin(u) / u) * np.pi / 2000000) - 1)

print("== Ex 3: peak of the amplitude spectrum of a unit tone (4 s at 100 Hz, no zero padding)")
for name in ("rect", "hann"):
    print(f"  {name}: tone on a bin {peak_amplitude(5.0, name):.4f}, between two bins {peak_amplitude(5.125, name):.4f}")
print("  level at 30 Hz relative to the peak, tone at 5.125 Hz:",
      {name: round(far_leakage_db(name), 1) for name in ("rect", "hann")}, "dB")

print("== Ex 4: two equal tones at 5.0 and 5.4 Hz, are there two peaks? (Hann window, zero-padded x16)")
for secs in (1.0, 1.5, 1.75, 2.0, 2.5, 4.0):
    print(f"  {secs:g} s: rect {resolved(5.0, 5.4, secs, 'rect')}, Hann {resolved(5.0, 5.4, secs, 'hann')}")

print("  number of local maxima for 1.5 s of data when the second tone's phase is 0, pi/2, pi (rectangular window):",
      [peak_count(5.0, 5.4, 1.5, ph) for ph in (0.0, np.pi / 2, np.pi)])

print("== Ex 5: aliasing")
for f, fs in ((9.0, 10.0), (4.0, 10.0), (13.0, 10.0), (60.0, 100.0)):
    print(f"  {f} Hz sampled at {fs} Hz appears at {aliased_frequency(f, fs)} Hz")
x = np.cos(2 * np.pi * 9.0 * np.arange(100) / 10.0)
y = np.cos(2 * np.pi * 1.0 * np.arange(100) / 10.0)
print("  samples of the 9 Hz and the 1 Hz tone at 10 Hz differ by", float(np.max(np.abs(x - y))))

print("== Ex 6: time-frequency product (standard deviations of |g|^2 and |G|^2)")
print("  Gaussian:", round(gaussian_uncertainty(), 4), " Hann window:", round(hann_uncertainty(), 4), " bound 0.5")
