"""Reproduces the numbers quoted in the Solutions section of docs/hilbert_transform_basics.md.

Run:

    python docs/solutions/hilbert_transform_basics.py

NumPy only (no figures are written).  Conventions follow docs/demo_hilbert_theory.py:
grid(L, fs) is the time grid [-L, L) with step 1/fs.  Choices not stated in the
text are noted at each exercise.
"""

from __future__ import annotations

import pathlib
import sys

import numpy as np

_trapezoid = getattr(np, "trapezoid", None) or np.trapz  # np.trapezoid needs NumPy >= 2.0

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from hht import hilbert as H  # noqa: E402

FS = 20.0


def grid(L, fs=FS):
    return np.arange(-L * fs, L * fs) / fs


# ------------------------------------------------------------------ Exercise 1
print("== Exercise 1: H{-2t/(1+t^2)^2} and H{(1-t^2)/(1+t^2)^2}, fs=20, L=400, |t|<=5")
t = grid(400)
core = np.abs(t) <= 5
e1 = np.max(np.abs(H(-2 * t / (1 + t**2) ** 2) - (1 - t**2) / (1 + t**2) ** 2)[core])
e2 = np.max(np.abs(H((1 - t**2) / (1 + t**2) ** 2) - 2 * t / (1 + t**2) ** 2)[core])
print(f"Ex1 error first = {e1:.2g}, second = {e2:.2g}")

# ------------------------------------------------------------------ Exercise 2
print("== Exercise 2: x = 2 + cos(2 pi 120 n/N) + 0.5 sin(2 pi 280 n/N), N = 16000")
N = 16000
n = np.arange(N)
x = 2 + np.cos(2 * np.pi * 120 * n / N) + 0.5 * np.sin(2 * np.pi * 280 * n / N)
r = H(H(x)) + x
print(f"Ex2 min/max of H(Hx)+x = {r.min():.6f} / {r.max():.6f}")
print(f"Ex2 sum (Hx)^2 = {np.sum(H(x)**2):.1f}, sum x^2 = {np.sum(x**2):.1f}, "
      f"sum (x-2)^2 = {np.sum((x-2)**2):.1f}")
print(f"Ex2 by hand: cosine N/2 = {N/2:.0f}, sine N/8 = {N/8:.0f}, total {N/2+N/8:.0f}, DC 4N = {4*N}")

# ------------------------------------------------------------------ Exercise 3
print("== Exercise 3: H{1/(a^2+t^2)} = t/(a(a^2+t^2)), L=400, |t|<=5")
for a in (0.5, 2.0, 3.0):
    err = np.max(np.abs(H(1 / (a**2 + t**2)) - t / (a * (a**2 + t**2)))[core])
    print(f"Ex3 a={a}: max error = {err:.2g}")

# ------------------------------------------------------------------ Exercise 4
print("== Exercise 4: Kramers-Kronig for x = t exp(-t) u(t)")
# omega in [-400, 400) with 40 points per unit; error evaluated on |omega| <= 20.
w = np.arange(-400 * 40, 400 * 40) / 40.0
R = (1 - w**2) / (1 + w**2) ** 2
I = -2 * w / (1 + w**2) ** 2
c = np.abs(w) <= 20
print(f"Ex4 max|I + H{{R}}| = {np.max(np.abs(I + H(R))[c]):.2g}, "
      f"max|R - H{{I}}| = {np.max(np.abs(R - H(I))[c]):.2g}")
tt = np.arange(0, 60 + 1e-9, 1 / 40)  # step 1/40 (the text's 5e-5 trapezoid error implies it)
integrand = tt * np.exp(-tt) * np.exp(-2j * tt)
X2 = _trapezoid(integrand, tt)
ex = 1 / (1 + 2j) ** 2
print(f"Ex4 X(2) trapezoid = {X2.real:.5f}{X2.imag:+.5f}i ; exact {ex.real:.5f}{ex.imag:+.5f}i")

# ------------------------------------------------------------------ Exercise 5
print("== Exercise 5: integrals (rectangle rule, window [-L, L), fs = 20)")
print(f"pi = {np.pi:.5f}")
for L in (25, 100, 400, 1600):
    t = grid(L)
    with np.errstate(invalid="ignore", divide="ignore"):
        s = np.where(t == 0, 1.0, np.sin(t) / t)
        hh = np.where(t == 0, 0.0, (1 - np.cos(t)) / t)
    print(f"Ex5 L={L}: int (sin t/t)^2 = {np.sum(s**2)/FS:.5f}, "
          f"int ((1-cos t)/t)^2 = {np.sum(hh**2)/FS:.5f}")
    if L == 1600:
        print(f"Ex5 L=1600: int (H sinc)^2 with hht.hilbert = {np.sum(H(s)**2)/FS:.5f}")

# ------------------------------------------------------------------ Exercise 6
print("== Exercise 6: gain of the naive kernel 1/(pi k), K = 4000, record of 32768 samples")
# Gain by projection onto sin(w n) over the middle half of the record (choice not
# stated in the text); omega as printed in the text's table.
K, M = 4000, 32768
k = np.arange(-K, K + 1)
kernel = np.zeros(k.size)
kernel[k != 0] = 1 / (np.pi * k[k != 0])
n = np.arange(M)
mid = slice(M // 4, 3 * M // 4)
for w0 in (0.1256, 0.3141, 0.6284, 1.5708):
    y = np.convolve(np.cos(w0 * n), kernel)[K : K + M]
    s = np.sin(w0 * n[mid])
    gain = np.sum(y[mid] * s) / np.sum(s * s)
    print(f"Ex6 omega={w0:.4f}: measured gain {gain:.4f}, 1 - omega/pi = {1 - w0/np.pi:.4f}")
