"""Reproduces the numbers quoted in the Solutions section of docs/nuttall.md.

Run:  python docs/solutions/nuttall.py

Settings not stated in the text and chosen here (same as docs/demo_nuttall.py):
* Ex 1, 2: x = (1 + m cos 2 pi W t) cos 2 pi 20 t, fs = 100 Hz, T = 10 s (N3); the "2E_neg" value
  of Example 1 at W=25 uses fs = 200 Hz, T = 10 s (N1).
* Ex 3: bisection on the closed-form bound 2 erfc(k)/(1+exp(-k^2)); table values from N2
  (Gaussian envelope, 5 Hz carrier, fs = 100 Hz, T = 400 s).
* Ex 4: x = cos(2 pi 5 t), fs = 100 Hz, T = 10 s, phi -> -phi (N5 d).
* Ex 5: series 4 sum_{n>=2} J_n^2 / (1 + J_2(2 eps)); measurements as N4 (f0 = 1 Hz, fs = 200, T = 20).
* Ex 6: a = 1 + 1.5 cos(2 pi 2 t), f0 = 20 Hz, fs = 100 Hz, T = 10 s (N5 a).
"""

from __future__ import annotations

import math
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from hht import analytic_signal, hilbert  # noqa: E402


def bessel_j(n: int, x: float, m: int = 20000) -> float:
    tau = np.linspace(0.0, np.pi, m + 1)
    f = np.cos(n * tau - x * np.sin(tau))
    return float((f[:-1].sum() + f[1:].sum()) * 0.5 * (np.pi / m) / np.pi)


def neg_part(u):
    n = u.size
    U = np.fft.fft(u)
    W = np.zeros(n)
    W[np.arange(n) > n // 2] = 1.0
    return np.fft.ifft(U * W)


def special_part(q):
    n = q.size
    Q = np.fft.fft(q)
    W = np.zeros(n)
    W[0] = 1.0
    if n % 2 == 0:
        W[n // 2] = 1.0
    return np.fft.ifft(Q * W).real


def measures(x, q, fs):
    """(E, 2 E_neg + E_special, E/||x||^2, ||x||^2)."""
    um = neg_part(x + 1j * q)
    qs = special_part(q)
    err = hilbert(x) - q
    e = float(np.sum(err**2) / fs)
    e2 = 2 * float(np.sum(np.abs(um) ** 2) / fs) + float(np.sum(qs**2) / fs)
    ex = float(np.sum(x**2) / fs)
    return e, e2, e / ex, ex


def cos_am(W, m, fs=100.0, T=10.0, f0=20.0):
    t = np.arange(0, T, 1 / fs)
    a = 1 + m * np.cos(2 * np.pi * W * t)
    ph = 2 * np.pi * f0 * t
    return measures(a * np.cos(ph), a * np.sin(ph), fs)


def fm_series(eps):
    return 4 * sum(bessel_j(n, eps) ** 2 for n in range(2, 60)) / (1 + bessel_j(2, 2 * eps))


def bisect(f, lo, hi):
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def main():
    print("== Ex 1: m=0.5, T=10, f0=20")
    print(f"   Ex 1: m^2 T / 2 = {0.25 * 10 / 2:.4f}")
    for W in (21, 25, 28):
        e, e2, rel, ex = cos_am(W, 0.5)
        print(f"   Ex 1 (Example 3 setting): W={W}: E = {e:.4f}, 2E_neg+E_sp = {e2:.4f}")
    fs = 200.0
    t = np.arange(0, 10, 1 / fs)
    a = 1 + 0.5 * np.cos(2 * np.pi * 25 * t)
    ph = 2 * np.pi * 20 * t
    e, e2, rel, ex = measures(a * np.cos(ph), a * np.sin(ph), fs)
    print(f"   Ex 1 (Example 1 setting, fs=200): W=25: E = {e:.4f}, 2E_neg+E_sp = {e2:.4f}")

    print("== Ex 2")
    for m in (0.9, 0.5):
        print(f"   Ex 2: m={m}: predicted E = m^2 T/2 = {m**2 * 10 / 2:.4f}, E/||x||^2 = m^2/(1+m^2/2) = {m**2 / (1 + m**2 / 2):.5f}")
        for W in (21, 25, 28):
            e, e2, rel, ex = cos_am(W, m)
            print(f"   Ex 2: m={m}: W={W}: E = {e:.4f}, E/||x||^2 = {rel:.5f}")

    print("== Ex 3: 2 erfc(k)/(1+exp(-k^2)) = delta")
    bound = lambda k: 2 * math.erfc(k) / (1 + math.exp(-k * k))
    for d in (1e-2, 1e-3):
        k = bisect(lambda k: bound(k) - d, 0.1, 6.0)
        print(f"   Ex 3: delta={d}: k = {k:.3f}, W/f0 = 1/k = {1 / k:.3f}")
    fs3, T3, f0 = 100.0, 400.0, 5.0
    t3 = np.arange(-T3 / 2, T3 / 2, 1 / fs3)
    w0 = 2 * np.pi * f0
    for k in (2.0, 2.5):
        s = k / w0
        a3 = np.exp(-(t3**2) / (2 * s**2))
        e, e2, rel, ex = measures(a3 * np.cos(w0 * t3), a3 * np.sin(w0 * t3), fs3)
        print(f"   Ex 3: k={k}: measured E/||x||^2 = {rel:.3e}; bound = {bound(k):.3e}")

    print("== Ex 4: x = cos(2 pi 5 t), phi -> -phi")
    fs4 = 100.0
    t4 = np.arange(0, 10, 1 / fs4)
    x = np.cos(2 * np.pi * 5 * t4)
    e, e2, rel, ex = measures(x, np.sin(-2 * np.pi * 5 * t4), fs4)
    print(f"   Ex 4: E = {e:.4f}, ||x||^2 = {ex:.4f}, 4||x||^2 = {4 * ex:.4f}, E/||x||^2 = {rel:.4f}")

    print("== Ex 5: FM tone")
    for d in (1e-3, 1e-2):
        lo, hi = 0.05, 1.5
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if fm_series(mid) < d else (lo, mid)
        eps = 0.5 * (lo + hi)
        approx = eps**4 / 16
        print(f"   Ex 5: E/||x||^2 = {d}: eps = {eps:.3f}; eps^4/16 = {approx:.3e}; excess = {approx / d - 1:.1%}")
    fs5 = 200.0
    t5 = np.arange(0, 20, 1 / fs5)
    w5 = 2 * np.pi
    for eps in (0.3, 0.4, 0.5):
        ph = w5 * t5 + eps * np.sin(w5 * t5)
        e, e2, rel, ex = measures(np.cos(ph), np.sin(ph), fs5)
        print(f"   Ex 5: eps={eps}: measured E/||x||^2 = {rel:.4e}; series = {fm_series(eps):.4e}")

    print("== Ex 6: a = 1 + 1.5 cos(2 pi 2 t), f0 = 20 Hz")
    fs6 = 100.0
    t6 = np.arange(0, 10, 1 / fs6)
    a6 = 1 + 1.5 * np.cos(2 * np.pi * 2 * t6)
    ph6 = 2 * np.pi * 20 * t6
    x6 = a6 * np.cos(ph6)
    e, e2, rel, ex = measures(x6, a6 * np.sin(ph6), fs6)
    z = analytic_signal(x6)
    print(f"   Ex 6: E/||x||^2 = {rel:.1e}; fraction a<0 = {np.mean(a6 < 0):.1%}")
    print(f"   Ex 6: max||z|-a| = {np.max(np.abs(np.abs(z) - a6)):.3f}; max||z|-|a|| = {np.max(np.abs(np.abs(z) - np.abs(a6))):.1e}")


if __name__ == "__main__":
    main()
