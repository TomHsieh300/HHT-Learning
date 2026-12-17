"""Reproduces the numbers quoted in the Solutions section of docs/analytic_signal.md.

Run:

    python docs/solutions/analytic_signal.py

NumPy only (no figures are written).  Seeds and parameters follow
docs/demo_analytic_signal.py (S1 for Exercise 1, S6, S4, S7, S8, S9); the random
streams are consumed in the same order as there.
"""

from __future__ import annotations

import math
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from hht import analytic_signal, hilbert, instantaneous_frequency  # noqa: E402


def neg_energy_fraction(z):
    n = len(z)
    Z = np.fft.fft(z)
    k = np.arange(n)
    neg = k > n // 2 if n % 2 == 0 else k > (n - 1) // 2
    return float(np.sum(np.abs(Z[neg]) ** 2) / np.sum(np.abs(Z) ** 2))


# ------------------------------------------------------------------ Exercise 1
print("== Exercise 1: |z| versus |x|")
n = 2048
x = np.random.default_rng(1).standard_normal(n)  # white noise, seed 1
d = np.abs(analytic_signal(x)) - np.abs(x)
print(f"Ex1 noise N=2048: min(|z|-|x|) = {d.min():.1e}; samples with |z|-|x| < 1e-3: "
      f"{int(np.sum(d < 1e-3))} of {n}; all >= 0: {bool(np.all(d >= -1e-12))}")
t = np.arange(n) / 256.0
c = np.cos(2 * np.pi * 8 * t)
zc = analytic_signal(c)
idx = np.argmin(np.abs(zc.imag))
print(f"Ex1 cos 8 Hz: |z| = {np.abs(zc).min():.6f}..{np.abs(zc).max():.6f}; at t={t[idx]:.4f} s "
      f"Hx = {zc.imag[idx]:.1e}, |z|-|x| = {np.abs(zc[idx]) - abs(c[idx]):.1e}")

# ------------------------------------------------------------------ Exercise 2
print("== Exercise 2: other amplitude/phase representations of cos(2 pi t)")
fs = 100.0
t = np.arange(0, 10, 1 / fs)
x = np.cos(2 * np.pi * t)
a = 1.5 + 0.4 * np.cos(2 * np.pi * 3 * t)
phi = np.arccos(x / a)
u = a * np.exp(1j * phi)
f = np.gradient(phi) * fs / (2 * np.pi)
print(f"Ex2 max|a cos phi - x| = {np.max(np.abs(u.real - x)):.1e}; a range {a.min():.2f}..{a.max():.2f}")
print(f"Ex2 'frequency' min/max/mean = {f.min():.2f} / {f.max():.2f} / {f.mean():.3f}; "
      f"phi in [{phi.min():.3f}, {phi.max():.3f}]")
print(f"Ex2 negative-frequency energy fraction = {neg_energy_fraction(u):.3f}")
v = np.exp(-2j * np.pi * t)
print(f"Ex2 sign flip (1, -2 pi t): error {np.max(np.abs(v.real - x)):.1e}, "
      f"negative-frequency fraction {neg_energy_fraction(v):.2f}")
print(f"Ex2 canonical pair: |z| = {np.abs(analytic_signal(x)).min():.6f}..{np.abs(analytic_signal(x)).max():.6f}, "
      f"negative-frequency fraction {neg_energy_fraction(analytic_signal(x)):.1e}")

# ------------------------------------------------------------------ Exercise 3
print("== Exercise 3: two tones, fs = 1000 Hz, T = 20 s, 1 s trimmed, f1 = 10, f2 = 12")
fs = 1000.0
t = np.arange(0, 20, 1 / fs)
f1, f2 = 10.0, 12.0
core = slice(1000, -1000)
for b in (0.25, 0.5, 0.9, 1.1, 2.0, 4.0):
    x = np.cos(2 * np.pi * f1 * t) + b * np.cos(2 * np.pi * f2 * t)
    r = instantaneous_frequency(x, fs)
    fr, am = r.frequency[core], r.amplitude[core]
    hi = (f1 + b * f2) / (1 + b)
    lo = (f1 - b * f2) / (1 - b)
    print(f"Ex3 b={b}: |z| {am.min():.3f}..{am.max():.3f} (pred {abs(1-b):.3f}..{1+b:.3f}); "
          f"IF min {fr.min():.2f} max {fr.max():.2f} (pred {min(hi, lo):.2f}..{max(hi, lo):.2f}); "
          f"mean IF {fr.mean():.3f}")

# ------------------------------------------------------------------ Exercise 4
print("== Exercise 4: x = exp(-t) u(t), fs = 50, window |t| < 400")
fs = 50.0
t = np.arange(-400, 400, 1 / fs)
x = np.where(t > 0, np.exp(-np.abs(t)), 0.0)
x[t == 0] = 0.5
hx = hilbert(x)


def e1_term(tau):
    # exp(tau) E1(tau) = int_0^inf exp(-s)/(s+tau) ds by quadrature on s = u^2
    uu = np.linspace(0, 12, 240001)
    g = np.exp(-(uu**2)) * 2 * uu / (uu**2 + tau)
    return float(np.sum((g[:-1] + g[1:]) * 0.5) * (uu[1] - uu[0]))


for tt in (-1.0, -2.0, -4.0, -8.0):
    i = int(np.argmin(np.abs(t - tt)))
    print(f"Ex4 t={tt:.0f}: measured {hx[i]:.5f}, formula -(1/pi) e^tau E1(tau) = {-e1_term(-tt) / math.pi:.5f}")
print(f"Ex4 E1(1) = {e1_term(1.0) * math.exp(-1.0):.6f}")
neg = t < 0
print(f"Ex4 fraction of the energy of z at t<0 = {np.sum(hx[neg]**2) / (np.sum(x**2) + np.sum(hx**2)):.4f}")

# ------------------------------------------------------------------ Exercise 5
print("== Exercise 5: energy identity and wrong DC/Nyquist weights")
rng = np.random.default_rng(5)
for n in (2048, 2047):
    x = rng.standard_normal(n)
    X = np.fft.fft(x)
    z = analytic_signal(x)
    lhs = np.sum(np.abs(z) ** 2)
    rhs = 2 * np.sum(x**2) - X[0].real ** 2 / n - (X[n // 2].real ** 2 / n if n % 2 == 0 else 0.0)
    print(f"Ex5 N={n}: sum|z|^2 = {lhs:.6f}, 2 sum x^2 - ... = {rhs:.6f}")
n = 2048
x = rng.standard_normal(n)
X = np.fft.fft(x)
for name, dc, ny in (("correct", 1, 1), ("DC weight 2", 2, 1), ("Nyquist weight 2", 1, 2), ("both 2", 2, 2)):
    h = np.zeros(n)
    h[0] = dc
    h[n // 2] = ny
    h[1 : n // 2] = 2
    zz = np.fft.ifft(h * X)
    print(f"Ex5 {name}: max|Re z - x| = {np.max(np.abs(zz.real - x)):.3f}")

# ------------------------------------------------------------------ Exercise 6
print("== Exercise 6: Hamming-windowed FIR Hilbert transformer")


def fir_kernel(L):
    D = (L - 1) // 2
    k = np.arange(-D, D + 1)
    h = np.zeros(L)
    odd = (k % 2) != 0
    h[odd] = 2.0 / (np.pi * k[odd])
    return h * np.hamming(L)


n = 4096
Ls = (15, 31, 63, 127, 255)
errs = {}
for L in Ls:
    h = fir_kernel(L)
    for f in (0.02, 0.05, 0.49):
        ff = int(round(f * n)) / n  # whole number of cycles: no FFT wrap error
        xx = np.cos(2 * np.pi * ff * np.arange(n))
        zf = xx + 1j * np.convolve(xx, h, mode="same")
        errs[(L, f)] = np.max(np.abs(zf - analytic_signal(xx))[L : n - L])
for f in (0.05, 0.02, 0.49):
    dist = min(f, 0.5 - f)
    good = [L for L in Ls if errs[(L, f)] < 0.01][0]
    bad = Ls[Ls.index(good) - 1]
    print(f"Ex6 f={f}: smallest L = {good} (error {errs[(good, f)]:.4f}, L*dist = {good * dist:.2f}); "
          f"L={bad} fails (error {errs[(bad, f)]:.4f}, L*dist = {bad * dist:.2f})")
print(f"Ex6 f=0.02 error at L=127, 255: {errs[(127, 0.02)]:.4f}, {errs[(255, 0.02)]:.4f}")
h15 = fir_kernel(15)
k15 = np.arange(-7, 8)
A15 = np.sum(h15 * np.sin(2 * np.pi * 0.02 * k15))
print(f"Ex6 L=15, f=0.02: 1 - A = {1 - A15:.4f}, measured error {errs[(15, 0.02)]:.4f}")
