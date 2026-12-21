"""Numerical experiments for docs/analytic_signal.md and docs/analytic_signal.zh-TW.md.

Run:  python docs/demo_analytic_signal.py
"""

from __future__ import annotations

import math
import pathlib
import sys

import numpy as np

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from hht import analytic_signal, hilbert, instantaneous_frequency  # noqa: E402

OUT = ROOT / "docs" / "figures"
OUT.mkdir(parents=True, exist_ok=True)


def neg_energy_fraction(z) -> float:
    """Fraction of the energy of a complex sequence at negative FFT frequencies."""
    n = len(z)
    Z = np.fft.fft(z)
    k = np.arange(n)
    neg = k > n // 2 if n % 2 == 0 else k > (n - 1) // 2
    return float(np.sum(np.abs(Z[neg]) ** 2) / np.sum(np.abs(Z) ** 2))


def band_noise(n, lo, hi, rng):
    """Real random sequence with spectrum only in FFT bins lo..hi (and mirror)."""
    X = np.zeros(n, dtype=complex)
    k = np.arange(lo, hi + 1)
    X[k] = rng.standard_normal(k.size) + 1j * rng.standard_normal(k.size)
    X[n - k] = np.conj(X[k])
    return np.fft.ifft(X).real


# =============================================================== S1
def s1_construction():
    rng = np.random.default_rng(1)
    n = 2048
    x = rng.standard_normal(n)
    X = np.fft.fft(x)
    h = np.zeros(n)
    h[0] = 1
    h[n // 2] = 1
    h[1 : n // 2] = 2
    z_direct = np.fft.ifft(h * X)
    z = analytic_signal(x)
    k = np.arange(n)
    sgn = np.zeros(n)
    sgn[1 : n // 2] = 1
    sgn[n // 2 + 1 :] = -1
    print("== S1: construction, N=2048 white noise")
    print(f"   real signal has redundant half: max|X[N-k] - conj X[k]| = {np.max(np.abs(X[n - k[1:]] - np.conj(X[k[1:]]))):.2e}")
    print(f"   weights h = 1 + sgn (sgn=0 at DC and Nyquist): max|h - (1+sgn)| = {np.max(np.abs(h - (1 + sgn))):.2e}")
    print(f"   |z - ifft(h X)|                 = {np.max(np.abs(z - z_direct)):.2e}")
    print(f"   Re z = x:       max|Re z - x|   = {np.max(np.abs(z.real - x)):.2e}")
    print(f"   Im z = H x:     max|Im z - H x| = {np.max(np.abs(z.imag - np.fft.ifft(-1j * sgn * X).real)):.2e}")
    print(f"   energy of z at negative frequencies / total = {neg_energy_fraction(z):.2e}")
    d = np.abs(z) - np.abs(x)
    print(f"   |z| >= |x| everywhere: {bool(np.all(d >= -1e-12))};  min(|z|-|x|) = {d.min():.2e}; samples with |z|-|x| < 1e-3: {int(np.sum(d < 1e-3))} of {n}")
    print(f"   idempotent: max|analytic(Re z) - z| = {np.max(np.abs(analytic_signal(z.real) - z)):.2e}")
    # equality case
    t = np.arange(n) / 256.0
    c = np.cos(2 * np.pi * 8 * t)
    zc = analytic_signal(c)
    hc = zc.imag
    idx = np.argmin(np.abs(hc))
    print(f"   cos 8 Hz: |z| = {np.abs(zc).min():.6f}..{np.abs(zc).max():.6f}; at t={t[idx]:.4f} s Hx={hc[idx]:.1e} and |z|-|x| = {np.abs(zc[idx]) - abs(c[idx]):.1e}")
    # constant: Hx = 0
    print(f"   constant 3: max|H x| = {np.max(np.abs(hilbert(np.full(n, 3.0)))):.1e}, |z| = |x| = 3")


# =============================================================== S2
def s2_properties():
    rng = np.random.default_rng(0)
    n = 4096
    x = band_noise(n, 1, n // 4, rng)
    y = band_noise(n, 1, n // 4, rng)
    A = analytic_signal
    zx, zy = A(x), A(y)
    w = 2 * np.pi * np.fft.fftfreq(n)

    def d(v):
        return np.fft.ifft(1j * w * np.fft.fft(v)).real

    print("== S2: algebraic properties; N=4096, band-limited noise (bins 1..N/4, so no DC or Nyquist content)")
    print(f"   sum:           max|A(x+y) - (A x + A y)|        = {np.max(np.abs(A(x + y) - (zx + zy))):.2e}")
    print(f"   real scaling:  max|A(-2.5 x) - (-2.5) A x|      = {np.max(np.abs(A(-2.5 * x) + 2.5 * zx)):.2e}")
    print(f"   derivative:    max|A(x') - (A x)'|              = {np.max(np.abs(A(d(x)) - (np.fft.ifft(1j * w * np.fft.fft(zx))))):.2e}")
    print(f"   shift (37):    max|A(shift x) - shift(A x)|     = {np.max(np.abs(A(np.roll(x, 37)) - np.roll(zx, 37))):.2e}")
    xr = x[(-np.arange(n)) % n]
    zr = A(xr)
    print(f"   reversal:      max|A(x(-t)) - conj(z(-t))|      = {np.max(np.abs(zr - np.conj(zx[(-np.arange(n)) % n]))):.2e}")
    print(f"   real part:     max|Re A x - x|                  = {np.max(np.abs(zx.real - x)):.2e}")
    print(f"   idempotence:   max|A(Re z) - z|                 = {np.max(np.abs(A(zx.real) - zx)):.2e}")
    print(f"   Hilbert pair:  max|H(H x) + x|                  = {np.max(np.abs(hilbert(hilbert(x)) + x)):.2e}")
    print(f"   rotation:      Re(i z) = -H x, and A(-H x) = i z: max|A(-Hx) - i z| = {np.max(np.abs(A(-zx.imag) - 1j * zx)):.2e}")


# =============================================================== S3
def s3_examples():
    fs = 100.0
    t = np.arange(0, 20, 1 / fs)
    core = slice(100, -100)
    print("== S3: analytic signals with an exact closed form; fs=100 Hz, T=20 s, 1 s trimmed at each end")
    x = 2.0 * np.cos(2 * np.pi * 5 * t + 0.7)
    z = analytic_signal(x)
    print(f"   tone 2cos(2pi 5 t + 0.7):         max|z - 2 exp(i.)|        = {np.max(np.abs(z - 2 * np.exp(1j * (2 * np.pi * 5 * t + 0.7)))[core]):.2e}")
    a = 1 + 0.5 * np.cos(2 * np.pi * 1 * t)
    x = a * np.cos(2 * np.pi * 10 * t)
    z = analytic_signal(x)
    print(f"   AM  W=1 Hz, f0=10 Hz (W<f0):      max|z - a exp(i.)|        = {np.max(np.abs(z - a * np.exp(1j * 2 * np.pi * 10 * t))[core]):.2e}")
    a = 1 + 0.5 * np.cos(2 * np.pi * 14 * t)
    x = a * np.cos(2 * np.pi * 10 * t)
    z = analytic_signal(x)
    print(f"   AM  W=14 Hz, f0=10 Hz (W>f0):     max|z - a exp(i.)|        = {np.max(np.abs(z - a * np.exp(1j * 2 * np.pi * 10 * t))[core]):.2e}   (m = 0.5)")
    phi = 2 * np.pi * (3 * t + 0.25 * t**2)
    x = np.cos(phi)
    z = analytic_signal(x)
    f = instantaneous_frequency(x, fs).frequency
    print(f"   chirp 3 -> 13 Hz:                 max|z - exp(i phi)|       = {np.max(np.abs(z - np.exp(1j * phi))[core]):.2e};  IF error {np.max(np.abs(f - (3 + 0.5 * t))[core]):.2e} Hz")
    f0 = 1.0
    w0 = 2 * np.pi * f0
    tg = np.arange(-20, 20, 1 / fs)
    print(f"   Gaussian-windowed 1 Hz tone g(t) cos(w0 t), g = exp(-t^2/(2 s^2)); error = max|z - g exp(i w0 t)| (whole record)")
    print(f"      {'w0*s':>6s} {'s (cycles)':>11s} {'error':>10s} {'bound erfc(w0 s/sqrt2)':>24s} {'ratio':>6s}")
    for s in (0.25, 0.5, 0.75, 1.0):
        g = np.exp(-tg**2 / (2 * s**2))
        zg = analytic_signal(g * np.cos(w0 * tg))
        err = np.max(np.abs(zg - g * np.exp(1j * w0 * tg)))
        print(f"      {w0 * s:6.3f} {s * f0:11.2f} {err:10.3e} {math.erfc(w0 * s / math.sqrt(2)):24.3e} {err / math.erfc(w0 * s / math.sqrt(2)):6.2f}")


# =============================================================== S4
def s4_two_tone():
    fs = 1000.0
    t = np.arange(0, 20, 1 / fs)
    f1, f2 = 10.0, 12.0
    core = slice(1000, -1000)
    print("== S4: two tones x = cos(2 pi 10 t) + b cos(2 pi 12 t); z = exp(i w1 t) + b exp(i w2 t) exactly (both positive); fs = 1000 Hz, T = 20 s, 1 s trimmed")
    print(f"   {'b':>5s} {'|z|min':>7s} {'|z|max':>7s} {'pred':>11s} {'IF min':>7s} {'IF max':>7s} {'pred':>13s} {'mean IF':>8s} {'winding':>8s}")
    for b in (0.25, 0.5, 0.9, 1.1, 2.0, 4.0):
        x = np.cos(2 * np.pi * f1 * t) + b * np.cos(2 * np.pi * f2 * t)
        z = analytic_signal(x)
        err = np.max(np.abs(z - (np.exp(2j * np.pi * f1 * t) + b * np.exp(2j * np.pi * f2 * t)))[core])
        r = instantaneous_frequency(x, fs)
        f = r.frequency[core]
        a = r.amplitude[core]
        hi = (f1 + b * f2) / (1 + b)
        lo = (f1 - b * f2) / (1 - b)
        pmin, pmax = (min(hi, lo), max(hi, lo))
        mean_f = f.mean()
        print(
            f"   {b:5.2f} {a.min():7.3f} {a.max():7.3f} {abs(1 - b):4.2f}..{1 + b:4.2f}   {f.min():7.2f} {f.max():7.2f} {pmin:6.2f}..{pmax:6.2f} {mean_f:8.3f} {'0' if b < 1 else '1':>8s}   (|z - exact| = {err:.1e})"
        )
    return np.arange(0, 20, 1 / 100.0), f1, f2


# =============================================================== S5
def s5_demod():
    fs = 100.0
    t = np.arange(0, 40, 1 / fs)
    f0, W = 10.0, 0.5
    fr = np.fft.fftfreq(t.size, 1 / fs)
    env = 1 + 0.5 * np.cos(2 * np.pi * W * t)
    x = env * np.cos(2 * np.pi * f0 * t + 0.3)
    target = env * np.exp(0.3j)
    z = analytic_signal(x) * np.exp(-2j * np.pi * f0 * t)
    print("== S5: analytic signal versus complex demodulation; x = (1 + 0.5 cos 2 pi 0.5 t) cos(2 pi 10 t + 0.3), T=40 s (every frequency is an exact FFT bin, no trimming)")
    print(f"   analytic signal, shifted to baseband:  max|b - env exp(0.3i)| = {np.max(np.abs(z - target)):.2e}")
    print(f"   demodulation 2 x exp(-i w0 t), ideal low-pass at fc; exact window predicted W < fc < 2 f0 - W = ({W}, {2 * f0 - W}) Hz")
    m = 2 * x * np.exp(-2j * np.pi * f0 * t)
    M = np.fft.fft(m)
    for fc in (0.25, 0.4, 0.6, 1.0, 5.0, 10.0, 15.0, 19.0, 19.6, 21.0):
        Mc = M.copy()
        Mc[np.abs(fr) > fc] = 0
        b = np.fft.ifft(Mc)
        print(f"      fc = {fc:5.2f} Hz: max error {np.max(np.abs(b - target)):.2e}")
    # two components: demodulation selects a band, analytic signal does not
    x2 = np.cos(2 * np.pi * 10 * t) + 0.5 * np.cos(2 * np.pi * 14 * t)
    m2 = 2 * x2 * np.exp(-2j * np.pi * 10 * t)
    M2 = np.fft.fft(m2)
    M2[np.abs(fr) > 2.0] = 0
    b2 = np.fft.ifft(M2)
    ph = np.unwrap(np.angle(b2))
    f_dem = 10 + np.gradient(ph) * fs / (2 * np.pi)
    fa = instantaneous_frequency(x2, fs).frequency
    print("   two tones 10 Hz (a=1) + 14 Hz (a=0.5):")
    print(f"      demodulate at 10 Hz, fc = 2 Hz:  |b| = {np.abs(b2).min():.4f}..{np.abs(b2).max():.4f}, IF = {f_dem.min():.4f}..{f_dem.max():.4f} Hz  (the 14 Hz tone lies outside the low-pass band)")
    print(f"      analytic signal:                 |z| = {np.abs(analytic_signal(x2)).min():.3f}..{np.abs(analytic_signal(x2)).max():.3f}, IF = {fa[200:-200].min():.2f}..{fa[200:-200].max():.2f} Hz  (sampled at {fs:g} Hz)")
    a1, f1, a2, f2 = 1.0, 10.0, 0.5, 14.0
    print(f"      exact (continuous time):         |z| = {abs(a1 - a2):.3f}..{a1 + a2:.3f}, "
          f"IF = {(a1 * f1 - a2 * f2) / (a1 - a2):.2f}..{(a1 * f1 + a2 * f2) / (a1 + a2):.2f} Hz")
    # detuned demodulation frequency
    fd = 9.5
    z_det = analytic_signal(x) * np.exp(-2j * np.pi * fd * t)
    m3 = 2 * x * np.exp(-2j * np.pi * fd * t)
    M3 = np.fft.fft(m3)
    M3[np.abs(fr) > 3.0] = 0
    b3 = np.fft.ifft(M3)
    print(f"   demodulation frequency detuned to 9.5 Hz (fc = 3 Hz): max|b - analytic shifted| = {np.max(np.abs(b3 - z_det)):.2e}")


# =============================================================== S6
def s6_nonuniqueness():
    fs = 100.0
    t = np.arange(0, 10, 1 / fs)
    x = np.cos(2 * np.pi * 1 * t)
    print("== S6: x = a cos(phi) is not unique; x = cos(2 pi t), T=10 s, 10 whole periods")
    zc = analytic_signal(x)
    print(f"   canonical pair a=|z|, phi=arg z: |z| = {np.abs(zc).min():.6f}..{np.abs(zc).max():.6f}; negative-frequency energy of a e^(i phi) = {neg_energy_fraction(zc):.1e}")
    # sign flip
    u = np.exp(-2j * np.pi * t)
    print(f"   (a, phi) = (1, -2 pi t): max|a cos phi - x| = {np.max(np.abs(u.real - x)):.1e};  negative-frequency energy of a e^(i phi) = {neg_energy_fraction(u):.2f}")
    # alternative amplitude a >= |x|
    a2 = 1.5 + 0.4 * np.cos(2 * np.pi * 3 * t)
    phi2 = np.arccos(x / a2)
    u2 = a2 * np.exp(1j * phi2)
    f2 = np.gradient(phi2) * fs / (2 * np.pi)
    print(f"   (a, phi) = (1.5+0.4cos 6 pi t, arccos(x/a)): max|a cos phi - x| = {np.max(np.abs(u2.real - x)):.1e}; a range {a2.min():.2f}..{a2.max():.2f}")
    print(f"      its 'frequency' phi'/2pi ranges {f2.min():.2f}..{f2.max():.2f} Hz with mean {f2.mean():.3f} Hz; phi stays in [{phi2.min():.3f}, {phi2.max():.3f}] rad (no winding);")
    print(f"      negative-frequency energy of a e^(i phi) = {neg_energy_fraction(u2):.3f}")
    # AM above the carrier
    fs2 = 100.0
    t2 = np.arange(0, 20, 1 / fs2)
    a = 1 + 0.5 * np.cos(2 * np.pi * 14 * t2)
    x2 = a * np.cos(2 * np.pi * 10 * t2)
    z2 = analytic_signal(x2)
    core = slice(100, -100)
    ua = a * np.exp(2j * np.pi * 10 * t2)
    print(f"   AM with W=14 Hz > f0=10 Hz: the pair (a, 2 pi 10 t) reproduces x exactly (max|a cos - x| = {np.max(np.abs(ua.real - x2)):.1e}),")
    print(f"      its negative-frequency energy = {neg_energy_fraction(ua):.4f}; but |z| ranges {np.abs(z2)[core].min():.3f}..{np.abs(z2)[core].max():.3f} against a = {a.min():.1f}..{a.max():.1f}")
    # uniqueness of the one-sided extension: any other one-sided w with Re w = x
    # (proved in the text); demonstrate by adding a negative-frequency term
    w = zc + 0.3 * np.exp(-2j * np.pi * 2 * t)
    print(f"   adding 0.3 exp(-i 2pi 2t) to z changes Re z by {np.max(np.abs(w.real - x)):.2f} (it must not, so a one-sided extension of x is unique)")


# =============================================================== S7
def s7_causal():
    fs = 50.0
    print("== S7: causal signal x(t) = exp(-t) u(t): its analytic signal is not causal")
    for L in (100, 400):
        t = np.arange(-L, L, 1 / fs)
        x = np.where(t > 0, np.exp(-np.abs(t)), 0.0)
        x[t == 0] = 0.5
        hx = hilbert(x)
        neg = t < 0
        ez = np.sum(x**2) + np.sum(hx**2)
        print(f"   window |t| < {L}: energy of x at t<0 = {np.sum(x[neg] ** 2):.1e}; fraction of the energy of z at t<0 = {np.sum(hx[neg] ** 2) / ez:.4f}; sum Hx^2 / sum x^2 = {np.sum(hx**2) / np.sum(x**2):.4f}")
    t = np.arange(-400, 400, 1 / fs)
    x = np.where(t > 0, np.exp(-np.abs(t)), 0.0)
    x[t == 0] = 0.5
    hx = hilbert(x)

    def e1_term(tau):
        # exp(tau) * E1(tau) = int_0^inf exp(-s)/(s+tau) ds, computed by quadrature on s = u^2 (smooth integrand)
        u = np.linspace(0, 12, 240001)
        f = np.exp(-(u**2)) * 2 * u / (u**2 + tau)
        return float(np.sum((f[:-1] + f[1:]) * 0.5) * (u[1] - u[0]))

    print(f"   {'t':>6s} {'H x (measured)':>16s} {'-(1/pi) e^tau E1(tau)':>24s}")
    worst = 0.0
    for tt in (-1.0, -2.0, -4.0, -8.0):
        i = int(np.argmin(np.abs(t - tt)))
        ex = -e1_term(-tt) / math.pi
        worst = max(worst, abs(hx[i] - ex))
        print(f"   {tt:6.2f} {hx[i]:16.5f} {ex:24.5f}")
    print(f"   largest difference in the table = {worst:.1e};  E1(1) = {e1_term(1.0) * math.exp(-1.0):.6f}, -e E1(1)/pi = {-e1_term(1.0) / math.pi:.5f}")


# =============================================================== S8
def s8_discrete():
    print("== S8: the discrete analytic signal")
    for n in (8, 9):
        h = np.zeros(n)
        h[0] = 1
        if n % 2 == 0:
            h[n // 2] = 1
            h[1 : n // 2] = 2
        else:
            h[1 : (n + 1) // 2] = 2
        print(f"   N={n}: weights h[k] = {h.astype(int).tolist()}")
    rng = np.random.default_rng(5)
    for n in (2048, 2047):
        x = rng.standard_normal(n)
        X = np.fft.fft(x)
        z = analytic_signal(x)
        lhs = np.sum(np.abs(z) ** 2)
        rhs = 2 * np.sum(x**2) - X[0].real ** 2 / n - (X[n // 2].real ** 2 / n if n % 2 == 0 else 0.0)
        print(f"   N={n}: max|Re z - x| = {np.max(np.abs(z.real - x)):.1e}; negative-frequency energy = {neg_energy_fraction(z):.1e}; sum|z|^2 = {lhs:.6f}, 2 sum x^2 - X0^2/N{' - XN/2^2/N' if n % 2 == 0 else ''} = {rhs:.6f}")
    # wrong weights
    n = 2048
    x = rng.standard_normal(n)
    X = np.fft.fft(x)
    for name, dc, ny in (("correct (DC 1, Nyquist 1)", 1, 1), ("DC weight 2", 2, 1), ("Nyquist weight 2", 1, 2), ("both 2", 2, 2)):
        h = np.zeros(n)
        h[0] = dc
        h[n // 2] = ny
        h[1 : n // 2] = 2
        zz = np.fft.ifft(h * X)
        print(f"   {name:28s}: max|Re z - x| = {np.max(np.abs(zz.real - x)):.3f}")
    # Nyquist phase invisible
    k = np.arange(n)
    for ph in (0.3, 1.2):
        xn = np.cos(np.pi * k + ph)
        zn = analytic_signal(xn)
        print(f"   x = cos(pi n + {ph}): max|H x| = {np.max(np.abs(zn.imag)):.1e}; |z| = {np.abs(zn)[0]:.4f} = |cos {ph}| = {abs(math.cos(ph)):.4f}")
    # near Nyquist tone
    for kk in (n // 2 - 4, n // 2 - 1):
        xt = np.cos(2 * np.pi * kk * k / n + 0.4)
        zt = analytic_signal(xt)
        print(f"   tone at bin {kk} of {n // 2}: max|z - exp(i.)| = {np.max(np.abs(zt - np.exp(1j * (2 * np.pi * kk * k / n + 0.4)))):.1e}")


# =============================================================== S9
def fir_kernel(L):
    D = (L - 1) // 2
    k = np.arange(-D, D + 1)
    h = np.zeros(L)
    odd = (k % 2) != 0
    h[odd] = 2.0 / (np.pi * k[odd])
    return h * np.hamming(L)


def s9_fir():
    print("== S9: Hamming-windowed FIR Hilbert transformer (odd length L, delay (L-1)/2) against the FFT analytic signal")
    freqs = (0.02, 0.05, 0.10, 0.25, 0.45, 0.49)
    print("   amplitude response A(f) = sum_k h[k] sin(2 pi f k), f in cycles/sample (ideal: 1)")
    print(f"   {'L':>5s} " + " ".join(f"{f:8.2f}" for f in freqs))
    for L in (15, 31, 63, 127, 255):
        h = fir_kernel(L)
        D = (L - 1) // 2
        k = np.arange(-D, D + 1)
        print(f"   {L:5d} " + " ".join(f"{np.sum(h * np.sin(2 * np.pi * f * k)):8.4f}" for f in freqs))
    n = 4096
    print("   measured max|z_FIR - z_FFT| for a unit tone, centred (delay removed), ends of length L trimmed")
    print(f"   {'L':>5s} " + " ".join(f"{f:8.2f}" for f in freqs))
    for L in (15, 31, 63, 127, 255):
        h = fir_kernel(L)
        row = []
        for f in freqs:
            # whole number of cycles so the FFT version has no wrap error
            kk = max(1, int(round(f * n)))
            ff = kk / n
            x = np.cos(2 * np.pi * ff * np.arange(n))
            zf = x + 1j * np.convolve(x, h, mode="same")
            ze = analytic_signal(x)
            row.append(np.max(np.abs(zf - ze)[L : n - L]))
        print(f"   {L:5d} " + " ".join(f"{v:8.4f}" for v in row))
    # smallest tabulated length with error < 1 %
    Ls = (15, 31, 63, 127, 255)
    errs = {}
    for L in Ls:
        h = fir_kernel(L)
        for f in (0.05, 0.02, 0.49):
            kk = int(round(f * n))
            ff = kk / n
            x = np.cos(2 * np.pi * ff * np.arange(n))
            zf = x + 1j * np.convolve(x, h, mode="same")
            errs[(L, f)] = np.max(np.abs(zf - analytic_signal(x))[L : n - L])
    print("   smallest tabulated L with error < 0.01, and L * (distance of f from DC or Nyquist):")
    for f in (0.05, 0.02, 0.49):
        dist = min(f, 0.5 - f)
        good = [L for L in Ls if errs[(L, f)] < 0.01][0]
        bad = Ls[Ls.index(good) - 1]
        print(f"      f = {f:4.2f}: L = {good:3d} (L*dist = {good * dist:.2f}); previous L = {bad:3d} fails (L*dist = {bad * dist:.2f}, error {errs[(bad, f)]:.4f})")
    h15 = fir_kernel(15)
    k15 = np.arange(-7, 8)
    A15 = np.sum(h15 * np.sin(2 * np.pi * 0.02 * k15))
    print(f"   |1 - A| against measured error at L=15, f=0.02: {1 - A15:.4f} vs {errs[(15, 0.02)]:.4f}")
    # delay
    L = 63
    h = fir_kernel(L)
    n = 1024
    x = np.cos(2 * np.pi * 0.1 * np.arange(n))
    y_causal = np.convolve(x, np.concatenate([h]), mode="full")[:n]  # causal use of the same taps: delayed by D
    D = (L - 1) // 2
    print(f"   causal use of the L=63 taps: output equals the centred one delayed by D={D} samples: max diff = {np.max(np.abs(y_causal[D + L : n] - np.convolve(x, h, mode='same')[L : n - D])):.1e}")


# =============================================================== figures
def figures(t4):
    # Figure 1: spectra and phasor
    fs = 400.0
    t = np.arange(0, 4, 1 / fs)
    x = np.sin(np.pi * t / 4.0) ** 2 * (1 + 0.4 * np.cos(2 * np.pi * 0.7 * t)) * np.cos(2 * np.pi * (3 * t + 0.8 * t**2 / 2))
    z = analytic_signal(x)
    fr = np.fft.fftshift(np.fft.fftfreq(t.size, 1 / fs))
    fig, ax = plt.subplots(1, 3, figsize=(14, 4.0), constrained_layout=True)
    ax[0].plot(fr, np.fft.fftshift(np.abs(np.fft.fft(x))) / t.size, lw=1)
    ax[0].set_xlim(-12, 12)
    ax[0].set_xlabel("frequency (Hz)")
    ax[0].set_title("|X|: real x, symmetric spectrum")
    ax[1].plot(fr, np.fft.fftshift(np.abs(np.fft.fft(z))) / t.size, lw=1, color="C1")
    ax[1].set_xlim(-12, 12)
    ax[1].set_xlabel("frequency (Hz)")
    ax[1].set_title("|Z| = 2|X| on f>0, zero on f<0")
    ax[2].plot(z.real, z.imag, lw=0.9)
    ax[2].plot(z.real[0], z.imag[0], "go", label="t = 0")
    ax[2].plot(z.real[-1], z.imag[-1], "rs", label="t = 4 s")
    ax[2].set_aspect("equal")
    ax[2].set_xlabel("Re z = x")
    ax[2].set_ylabel("Im z = H[x]")
    ax[2].set_title("z(t): a spiral; |z| = radius, arg z = angle")
    ax[2].legend(fontsize=8, loc="upper left")
    fig.savefig(OUT / "analytic_phasor.png", dpi=130)
    plt.close(fig)

    # Figure 2: two tones in the rotating frame
    t, f1, f2 = t4
    fig, ax = plt.subplots(1, 3, figsize=(14, 4.0), constrained_layout=True)
    for b, col in ((0.5, "C0"), (2.0, "C3")):
        zz = np.exp(2j * np.pi * f1 * t) + b * np.exp(2j * np.pi * f2 * t)
        r = zz * np.exp(-2j * np.pi * f1 * t)  # 1 + b exp(i 2 pi (f2-f1) t)
        ax[0].plot(r.real, r.imag, color=col, label=f"b = {b}")
    ax[0].plot([0], [0], "k*", ms=12, label="origin")
    ax[0].set_aspect("equal")
    ax[0].legend(fontsize=8, loc="lower left")
    ax[0].set_xlabel("Re")
    ax[0].set_ylabel("Im")
    ax[0].set_title("z e^(-i w1 t) = 1 + b e^(i(w2-w1)t)")
    for b, col in ((0.5, "C0"), (2.0, "C3")):
        x = np.cos(2 * np.pi * f1 * t) + b * np.cos(2 * np.pi * f2 * t)
        r = instantaneous_frequency(x, 100.0)
        ax[1].plot(t[100:-100], r.frequency[100:-100], color=col, label=f"b = {b}")
    ax[1].axhline(f1, color="gray", lw=0.6, ls="--")
    ax[1].axhline(f2, color="gray", lw=0.6, ls="--")
    ax[1].set_xlim(2, 4)
    ax[1].set_xlabel("t (s)")
    ax[1].set_ylabel("IF (Hz)")
    ax[1].set_title("IF leaves [10, 12] Hz")
    ax[1].legend(fontsize=8)
    for b, col in ((0.5, "C0"), (2.0, "C3")):
        x = np.cos(2 * np.pi * f1 * t) + b * np.cos(2 * np.pi * f2 * t)
        r = instantaneous_frequency(x, 100.0)
        ax[2].plot(t[100:-100], r.amplitude[100:-100], color=col, label=f"b = {b}")
    ax[2].set_xlim(2, 4)
    ax[2].set_xlabel("t (s)")
    ax[2].set_ylabel("|z|")
    ax[2].set_title("amplitude beats")
    ax[2].legend(fontsize=8, loc="upper left")
    fig.savefig(OUT / "analytic_two_tone.png", dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    s1_construction()
    s2_properties()
    s3_examples()
    t4 = s4_two_tone()
    s5_demod()
    s6_nonuniqueness()
    s7_causal()
    s8_discrete()
    s9_fir()
    figures(t4)
    print("figures ->", OUT)
