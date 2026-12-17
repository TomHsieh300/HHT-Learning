"""Reproduces the numbers quoted in docs/nonlinear_nonstationary.md (and its zh-TW translation).

Run:  python docs/solutions/nonlinear_nonstationary.py

Signals are those of docs/demo_nonlinear_nonstationary.py (20 s at 100 Hz).
Interior = the record without 5 s at each end.
"""

from __future__ import annotations

import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "docs"))

from hht import emd, instantaneous_frequency  # noqa: E402
from demo_nonlinear_nonstationary import (  # noqa: E402
    EPS, FS, SIGNALS, breaks_hilbert, linear_nonstationary as _b, nonlinear_nonstationary as _d, T, amplitude_spectrum, harmonic_fractions, linear_nonstationary,
    linear_stationary, nonlinear_stationary, peak_frequency, predicted_harmonics,
    true_frequency_nonlinear, window_summary,
)

core = slice(500, -500)


def rms(v):
    return float(np.sqrt(np.mean(np.asarray(v) ** 2)))


print("== Ex 1: rms and dominant frequency in 4 consecutive 5 s windows")
for name, fn in SIGNALS.items():
    print(f"  {name:30s}", [(round(r, 2), round(p, 2)) for r, p in window_summary(fn())])

print("== Ex 2: time reversal of B")
x = linear_nonstationary()
_, a = amplitude_spectrum(x)
_, b = amplitude_spectrum(x[::-1])
print("  max |difference| of the Fourier amplitudes:", float(np.max(np.abs(a - b))))
for label, y in (("B", x), ("B reversed", x[::-1])):
    imf = emd(y, t=T).imfs[0]
    f = instantaneous_frequency(imf, FS).frequency
    print(f"  {label:10s} IMF 1 IF at t = 2, 10, 18 s:", [round(float(f[int(s * FS)]), 2) for s in (2, 10, 18)])

print("== Ex 3: harmonics of C, measured and predicted (relative to the fundamental)")
print("  eps = 0.5 measured :", np.round(harmonic_fractions(nonlinear_stationary()), 4))
print("  eps = 0.5 predicted:", np.round(predicted_harmonics(0.5), 4))
for eps in (0.2, 0.5, 0.9):
    print(f"  eps = {eps}  measured :", np.round(harmonic_fractions(nonlinear_stationary(eps=eps)), 4))
    print(f"  eps = {eps}  predicted:", np.round(predicted_harmonics(eps), 4))

print("== Ex 4: instantaneous frequency of the raw record vs of the IMFs (A, interior)")
xa = linear_stationary()
raw = instantaneous_frequency(xa, FS).frequency[core]
print("  raw record: IF min/max", round(float(raw.min()), 2), round(float(raw.max()), 2),
      " samples below 0:", round(100 * float(np.mean(raw < 0)), 1), "%")
for k, imf in enumerate(emd(xa, t=T).imfs[:2], start=1):
    f = instantaneous_frequency(imf, FS).frequency[core]
    print(f"  IMF {k}: IF mean {f.mean():.3f}  std {f.std():.3f}")

print("== Ex 5: increasing the distortion eps")
for eps in (0.5, 0.9, 1.0, 1.2):
    x = nonlinear_stationary(eps=eps)
    res = emd(x, t=T)
    f = instantaneous_frequency(res.imfs[0], FS).frequency[core]
    true = true_frequency_nonlinear(T, eps=eps)[core]
    print(f"  eps = {eps}: true IF min {true.min():6.2f} max {true.max():5.2f} | #IMFs {len(res.imfs)}"
          f" | IMF 1 IF min {f.min():6.2f} max {f.max():5.2f} | rms error {rms(f - true):.3f}")

print("== Section 4 numbers: IMF 1 against the exact instantaneous frequency (interior)")
for name, fn, drift in (("C", nonlinear_stationary, 0.0), ("D", lambda: SIGNALS["D. nonlinear, non-stationary"](), 0.1)):
    res = emd(fn(), t=T)
    f = instantaneous_frequency(res.imfs[0], FS).frequency[core]
    true = true_frequency_nonlinear(T, drift=drift)[core]
    print(f"  {name}: #IMFs {len(res.imfs)}, rms error {rms(f - true):.3f} Hz, correlation {np.corrcoef(f, true)[0, 1]:.4f}")

print("== Ex 6: the Hilbert transform of the raw record, for single oscillations and for E, F, G (interior)")
for name, x, true in (("B", linear_nonstationary(), 1 + 0.2 * T),
                      ("C", nonlinear_stationary(), true_frequency_nonlinear(T)),
                      ("D", _d(), true_frequency_nonlinear(T, drift=0.1))):
    f = instantaneous_frequency(x, FS).frequency
    print(f"  {name} raw: rms error {rms((f - true)[core]):.3f} Hz, negative {100 * np.mean(f[core] < 0):.1f} %")
for name, x, true in breaks_hilbert():
    f = instantaneous_frequency(x, FS).frequency
    res = emd(x, t=T)
    g = instantaneous_frequency(res.imfs[0], FS).frequency
    print(f"  {name}: raw rms error {rms((f - true)[core]):.3f} Hz, range {f[core].min():.1f} to {f[core].max():.1f}, "
          f"negative {100 * np.mean(f[core] < 0):.1f} % | EMD IMF 1 rms error {rms((g - true)[core]):.3f} Hz ({len(res.imfs)} IMFs)")

print("== Section 8: two equal-amplitude tones, 1 Hz and r Hz, 60 s at 100 Hz (interior 10 s trimmed each end)")
t60 = np.arange(0, 60, 1 / FS)
mid = slice(1000, -1000)
for r in (0.35, 0.6, 0.8, 0.9):
    x = np.cos(2 * np.pi * t60) + np.cos(2 * np.pi * r * t60)
    res = emd(x, t=t60)
    e = np.array([np.sum(i[mid] ** 2) for i in res.imfs])
    f = instantaneous_frequency(res.imfs[0], FS).frequency[mid]
    print(f"  r = {r}: {len(res.imfs)} IMFs, energy of IMFs 1-2: {100 * e[:2] / e.sum()} %, IMF 1 frequency mean {f.mean():.3f} std {f.std():.3f} Hz")
