"""Reproduces the numbers quoted in the Solutions section (and the Example 5 line) of docs/bedrosian.md.

Run:  python docs/solutions/bedrosian.py

Parameters not stated in the text and chosen here:
* Ex 3: IF error = max over the core samples [400:-400] of |d/dt (err * cos(phi)) / (2 pi)| using
  np.gradient, as in demo_bedrosian.py B4 (f0 = 1 Hz, fs = 200 Hz, T = 20 s); the "n=-2 only" row
  uses err = 2 J_2(eps) sin(w0 t) with the true phi; "measured" is the B4 measured IF error.
* Ex 4: only m changes (0.5 -> 0.9) in the B1 / B5 settings of demo_bedrosian.py.
* Ex 5: carrier 5 Hz, fs = 200 Hz, T = 40 s (t from -20 to 20), as in demo B3.
"""

from __future__ import annotations

import math
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from hht import analytic_signal, hilbert, instantaneous_frequency  # noqa: E402


def bessel_j(n: int, x: float, m: int = 20000) -> float:
    tau = np.linspace(0.0, np.pi, m + 1)
    f = np.cos(n * tau - x * np.sin(tau))
    return float((f[:-1].sum() + f[1:].sum()) * 0.5 * (np.pi / m) / np.pi)


def neg_fraction(W, m, fs=100.0, T=10.0, f0=20.0):
    t = np.arange(0, T, 1 / fs)
    u = (1 + m * np.cos(2 * np.pi * W * t)) * np.exp(2j * np.pi * f0 * t)
    U = np.fft.fft(u)
    fr = np.fft.fftfreq(t.size, 1 / fs)
    return np.sum(np.abs(U[fr < -1e-9]) ** 2) / np.sum(np.abs(U) ** 2)


def cos_err(W, m, f0=20.0, fs=100.0, T=10.0):
    t = np.arange(0, T, 1 / fs)
    a = 1 + m * np.cos(2 * np.pi * W * t)
    x = a * np.cos(2 * np.pi * f0 * t)
    return np.max(np.abs(hilbert(x) - a * np.sin(2 * np.pi * f0 * t)))


def main():
    fs, f0 = 100.0, 20.0
    t = np.arange(0, 10, 1 / fs)

    print("== main text, Example 5: fraction of |U|^2 at negative frequency, m=0.5")
    for W in (10, 19, 20, 25):
        print(f"   main text: W={W}: {neg_fraction(W, 0.5):.2e}")

    print("== Ex 1: max|H[x] - cos(2 pi W t) sin(2 pi f0 t)|, x = cos(W) cos(f0), f0=20")
    for W in (5, 10, 15, 19, 20, 20.5, 21, 22, 25, 28):
        x = np.cos(2 * np.pi * W * t) * np.cos(2 * np.pi * f0 * t)
        e = np.max(np.abs(hilbert(x) - np.cos(2 * np.pi * W * t) * np.sin(2 * np.pi * f0 * t)))
        print(f"   Ex 1: W={W}: {e:.3e}")

    print("== Ex 2: m=1.5, max|H[x] - a sin|")
    for W in (2, 5, 10, 19):
        print(f"   Ex 2: W={W}: {cos_err(W, 1.5):.2e}")
    a = 1 + 1.5 * np.cos(2 * np.pi * 2 * t)
    x = a * np.cos(2 * np.pi * 20 * t)
    z = analytic_signal(x)
    r = instantaneous_frequency(x, fs)
    print(f"   Ex 2: max||z|-|a|| = {np.max(np.abs(np.abs(z) - np.abs(a))):.2e}")
    d = np.angle(z * np.exp(-2j * np.pi * 20 * t))
    pos = a > 0
    print(f"   Ex 2: arg z - w0 t on a>0: max |.| = {np.max(np.abs(d[pos])):.1e}; "
          f"on a<0: max ||.|-pi| = {np.max(np.abs(np.abs(d[~pos]) - np.pi)):.1e}; fraction a<0 = {np.mean(~pos):.1%}")
    fr = r.frequency
    bad = np.abs(fr - 20) > 1e-6
    print(f"   Ex 2: IF: max|f-20| on good samples = {np.max(np.abs(fr[~bad] - 20)):.1e}; "
          f"bad samples = {bad.sum()}; values of bad samples (unique, rounded) = {np.unique(np.round(fr[bad], 3))}")
    sgn = np.sign(a)
    zc = np.where(sgn[1:] * sgn[:-1] < 0)[0]
    zc_int = [i for i in zc if 2 <= i < t.size - 3]
    print(f"   Ex 2: sign changes of a = {len(zc)}, strictly interior (not within 2 samples of ends) = {len(zc_int)}")
    print(f"   Ex 2: bad samples per sign change: {bad.sum() / max(len(zc), 1):.2f} (all) / {bad.sum() / max(len(zc_int), 1):.2f} (interior)")
    print(f"   Ex 2: indices of bad samples (first 10) = {np.where(bad)[0][:10]}, last = {np.where(bad)[0][-4:]}")

    print("== Ex 3: f0=1 Hz, fs=200, T=20; peak IF error (Hz)")
    fs3, T3 = 200.0, 20.0
    t3 = np.arange(0, T3, 1 / fs3)
    w0 = 2 * np.pi
    core = slice(400, -400)
    for eps in (0.1, 0.2, 0.4, 0.8, 1.5):
        phi = w0 * t3 + eps * np.sin(w0 * t3)
        xx = np.cos(phi)
        j2 = bessel_j(2, eps)
        err_n2 = 2 * j2 * np.sin(w0 * t3)
        f_n2 = np.max(np.abs((np.gradient(err_n2 * np.cos(phi), 1 / fs3) / (2 * np.pi))[core]))
        f_meas = np.max(np.abs((instantaneous_frequency(xx, fs3).frequency - (1 + eps * np.cos(w0 * t3)))[core]))
        print(f"   Ex 3: eps={eps}: 2J2 f0 = {2 * j2:.5f}; n=-2 only = {f_n2:.4f}; measured = {f_meas:.4f}; "
              f"ratio meas/2J2 = {f_meas / (2 * j2):.2f}")

    print("== Ex 4: m=0.5 vs m=0.9")
    for m in (0.5, 0.9):
        print(f"   Ex 4: m={m}: sideband height m/2 = {m / 2:.2f}")
        for W in (5, 10, 15, 19, 20, 21, 25, 28):
            print(f"   Ex 4: m={m}: B1 error W={W}: {cos_err(W, m):.3e}")
        for W in (20, 21, 25):
            print(f"   Ex 4: m={m}: B5 neg fraction W={W}: {neg_fraction(W, m):.4e}")
        print(f"   Ex 4: m={m}: (m/2)^2/(1+2(m/2)^2) = {(m / 2) ** 2 / (1 + 2 * (m / 2) ** 2):.4f}")

    print("== Ex 5: Gaussian envelope, 5 Hz carrier, fs=200, T=40")
    fs5 = 200.0
    t5 = np.arange(-20, 20, 1 / fs5)
    w5 = 2 * np.pi * 5.0

    def g(k):
        a5 = np.exp(-t5**2 / (2 * (k / w5) ** 2))
        x5 = a5 * np.cos(w5 * t5)
        return (np.max(np.abs(hilbert(x5) - a5 * np.sin(w5 * t5))),
                np.max(np.abs(np.abs(analytic_signal(x5)) - a5)), math.erfc(k / math.sqrt(2)))

    print(f"   Ex 5: s = 1/w0 in carrier cycles = {1 / (2 * math.pi):.3f}; FWHM 2.355 s = {2.355 / (2 * math.pi):.2f} cycle")
    for k in (1.0, 2.0, 2.5):
        e1, e2, b = g(k)
        print(f"   Ex 5: k={k}: H err = {e1:.3g}, |z|-a err = {e2:.3g}, bound = {b:.3g}")
    ks = np.arange(1.5, 3.5, 0.01)
    amp = np.array([g(k)[1] for k in ks])
    k1 = ks[np.argmax(amp < 0.01)]
    print(f"   Ex 5: first k (step 0.01) with amplitude error < 0.01: k={k1:.2f}, error {g(k1)[1]:.4f}")
    lo, hi = 0.0, 6.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if math.erfc(mid / math.sqrt(2)) > 0.01 else (lo, mid)
    print(f"   Ex 5: bound reaches 1% at k = {lo:.3f}; s in cycles: measured {k1 / (2 * math.pi):.3f}, bound {lo / (2 * math.pi):.3f}; "
          f"ratios to k=1: {k1:.2f}, {lo:.2f}")


if __name__ == "__main__":
    main()
