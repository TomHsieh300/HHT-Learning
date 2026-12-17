"""Reproduces the numbers quoted in docs/fourier_wavelet_hht.md (and its zh-TW translation).

Run:  python docs/solutions/fourier_wavelet_hht.py     (about a minute)
"""

from __future__ import annotations

import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "docs"))

from demo_fourier_wavelet_hht import (  # noqa: E402
    FS, T, close_tone_errors, crossing_chirps, crossing_summary, exact_frequencies, jump_errors, noise_errors, ridge_errors, rms,
)
from demo_nonlinear_nonstationary import linear_nonstationary, nonlinear_nonstationary, nonlinear_stationary  # noqa: E402
from hht import emd, instantaneous_frequency  # noqa: E402

print("== Ex 1: rms error (Hz) of the frequency ridge, 5 s to 15 s")
signals = {"B": linear_nonstationary(), "C": nonlinear_stationary(), "D": nonlinear_nonstationary()}
exact = exact_frequencies()
for name, x in signals.items():
    print(f"  {name}:", {k: round(v, 3) for k, v in ridge_errors(x, exact[name]).items()})

print("== Ex 2: a tone that jumps from 1 Hz to 3 Hz at t = 10 s; rms error (Hz) over 8 s to 12 s")
print(" ", {k: round(v, 3) for k, v in jump_errors().items()})
print("  outside the jump (5 s to 8 s):", {k: round(v, 3) for k, v in jump_errors(5.0, 8.0).items()})

print("== Ex 3: chirp B plus white noise of standard deviation s: ridge error (Hz), median over 10 trials (5 for EEMD and CEEMDAN)")
print("   each entry is (rms error, median |error|); HHT uses the most energetic IMF unless stated")
for sd in (0.0, 0.3, 1.0, 2.0):
    res = noise_errors(sd, trials=10 if sd else 3)
    print(f"  s = {sd}:", {k: (round(a, 3), round(b, 3)) for k, (a, b) in res.items()})

x = linear_nonstationary() + 0.3 * np.random.default_rng(5).standard_normal(len(T))
imfs = emd(x, t=T).imfs
print("  chirp B + noise 0.3 (seed 5): per IMF, energy and median instantaneous frequency (Hz):")
for k, imf in enumerate(imfs, start=1):
    print(f"    IMF {k}: {np.sum(imf**2):8.1f}  {np.median(instantaneous_frequency(imf, FS).frequency):6.2f}")

print("== Ex 4: two tones, 1 Hz and r Hz, equal amplitude, 60 s")
t60 = np.arange(0, 60, 1 / FS)
for r in (0.35, 0.6, 0.8):
    x1, x2 = np.cos(2 * np.pi * t60), np.cos(2 * np.pi * r * t60)
    res = emd(x1 + x2, t=t60)
    f, a_ = np.fft.rfftfreq(len(t60), 1 / FS), np.abs(np.fft.rfft((x1 + x2) * np.hanning(len(t60))))
    band = (f > 0.2) & (f < 1.5)
    s_ = a_[band]
    n_peaks = sum(1 for i in range(1, len(s_) - 1) if s_[i] > s_[i - 1] and s_[i] >= s_[i + 1] and s_[i] > 0.5 * s_.max())
    print(f"  r = {r}: EMD IMF 1 differs from the 1 Hz tone by rms {rms((res.imfs[0] - x1)[1000:-1000]):.3f}"
          f" (the tone's own rms is {rms(x1):.3f}); Fourier spectrum (Hann, 60 s) has {n_peaks} peaks")
print("  EMD, EEMD and CEEMDAN (50 members, noise 0.2): rms difference from the 1 Hz tone of (IMF 1, best IMF)")
for r in (0.35, 0.6, 0.8):
    print(f"  r = {r}:", {k: (round(a, 3), round(b, 3)) for k, (a, b) in close_tone_errors(r).items()})
sp = np.fft.rfft(np.cos(2 * np.pi * t60) + np.cos(2 * np.pi * 0.8 * t60))
print("  additivity of the Fourier transform: max |F(x1+x2) - F(x1) - F(x2)| =",
      float(np.max(np.abs(sp - np.fft.rfft(np.cos(2 * np.pi * t60)) - np.fft.rfft(np.cos(2 * np.pi * 0.8 * t60))))))

print("== Ex 5: crossing chirps (0.5 + 0.2 t Hz and 5.5 - 0.2 t Hz, unit amplitudes, crossing at 12.5 s): what EMD does")
for k, (energy, before, after) in enumerate(crossing_summary(), start=1):
    print(f"  IMF {k}: energy {energy:.0f}; share of time its frequency is nearer the rising chirp: {before:.2f} before the crossing (3-10 s), {after:.2f} after (15-18 s)")
x1, x2, _, _ = crossing_chirps()
print("  energy of each chirp (interior):", round(float(np.sum(x1[500:-500] ** 2)), 0), round(float(np.sum(x2[500:-500] ** 2)), 0))
