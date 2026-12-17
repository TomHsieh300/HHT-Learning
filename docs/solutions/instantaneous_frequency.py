"""Reproduces the numbers quoted in the Solutions section of docs/instantaneous_frequency.md.

Run:

    python docs/solutions/instantaneous_frequency.py

NumPy only (no figures are written).  Helpers lag_if and desa2 are the ones of
docs/demo_hilbert_if.py (copied here so the script is self-contained).
Choices not stated in the text are noted at each exercise.
"""

from __future__ import annotations

import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from hht import (  # noqa: E402
    analytic_signal,
    emd,
    hilbert_spectrum,
    instantaneous_frequency,
    marginal_spectrum,
)


def desa2(x, fs):
    def psi(v):
        return v[1:-1] ** 2 - v[:-2] * v[2:]

    y = x[2:] - x[:-2]
    px = psi(x)
    py = psi(y)
    px_al = px[1 : 1 + py.size]
    with np.errstate(divide="ignore", invalid="ignore"):
        arg = 1.0 - py / (2.0 * px_al)
    out = np.full(x.size, np.nan)
    om = 0.5 * np.arccos(np.clip(arg, -1.0, 1.0))
    out[2 : 2 + om.size] = om * fs / (2 * np.pi)
    return out


def lag_if(x, fs, lag):
    ph = np.unwrap(np.angle(analytic_signal(x)))
    out = np.full(x.size, np.nan)
    out[lag:-lag] = (ph[2 * lag :] - ph[: -2 * lag]) / (2 * lag) * fs / (2 * np.pi)
    return out


def spec_if(x, fs):
    z = analytic_signal(x)
    w = 2 * np.pi * np.fft.fftfreq(x.size, 1 / fs)
    zdot = np.fft.ifft(1j * w * np.fft.fft(z))
    return np.imag(np.conj(z) * zdot) / np.abs(z) ** 2 / (2 * np.pi)


# ------------------------------------------------------------------ Exercise 1
print("== Exercise 1: two tones, a2 = 0.5 and 0.1 (f1 = 10, f2 = 1, fs = 100, 10 s)")
fs = 100.0
t = np.arange(0, 10, 1 / fs)
f1, f2 = 10.0, 1.0
for a1, a2 in [(1.0, 0.5), (1.0, 0.1)]:
    d = 2 * np.pi * (f1 - f2) * t
    f_th = (a1**2 * f1 + a2**2 * f2 + a1 * a2 * (f1 + f2) * np.cos(d)) / (
        a1**2 + a2**2 + 2 * a1 * a2 * np.cos(d))
    x = a1 * np.cos(2 * np.pi * f1 * t) + a2 * np.cos(2 * np.pi * f2 * t)
    f_num = instantaneous_frequency(x, fs).frequency[100:-100]
    print(f"Ex1 a2={a2}: closed form {f_th.min():.2f}..{f_th.max():.2f}; "
          f"numeric {f_num.min():.2f}..{f_num.max():.2f}; "
          f"max diff {np.max(np.abs(f_num - f_th[100:-100])):.2f}")
r = 2.0
print(f"Ex1 closed-form extremes r=2: {(10 + 0.5) / 1.5:.2f} and {10 + 9 / (r - 1):.2f}")

# ------------------------------------------------------------------ Exercise 2
print("== Exercise 2: extra phase per beat period, in units of pi")
f1, f2 = 12.0, 8.0
T = 1 / (f1 - f2)
for fs in (100.0, 400.0, 2000.0):
    row = []
    for a2 in (0.9, 0.999, 1.0, 1.001, 1.1):
        t = np.arange(0, 10, 1 / fs)
        x = np.cos(2 * np.pi * f1 * t) + a2 * np.cos(2 * np.pi * f2 * t)
        ph = np.unwrap(np.angle(analytic_signal(x)))
        i0, i1 = int(3 * fs), int(7 * fs)
        extra = ph[i1] - ph[i0] - 2 * np.pi * 10 * (t[i1] - t[i0])
        row.append(extra / ((t[i1] - t[i0]) / T) / np.pi)
    print(f"Ex2 fs={fs:.0f}: " + "  ".join(f"{v:+.3f}" for v in row))
print(f"Ex2 mean-frequency lowering per beat jump -pi: {np.pi / (2 * np.pi * T):.1f} Hz")

# ------------------------------------------------------------------ Exercise 3
print("== Exercise 3: a = 0.3 vs a = 1, std of lag-L IF in mHz, mean of 20 seeds")
# Seeds 0..19 as in the text's snippet.
fs, n, f0 = 1.0, 6000, 1 / 125.0
t = np.arange(n) / fs
lags = (1, 5, 10, 20, 40)


def row(a, sigma, seed):
    x = a * np.cos(2 * np.pi * f0 * t) + sigma * np.random.default_rng(seed).standard_normal(n)
    return [1e3 * np.nanstd(lag_if(x, fs, L)[200:-200]) for L in lags]


def mean_row(a, s):
    return np.mean([row(a, s, k) for k in range(20)], axis=0)


r1 = mean_row(1.0, 0.1)
r3 = mean_row(0.3, 0.1)
print("Ex3 a=1   sigma=0.1 :", " ".join(f"{v:.2f}" for v in r1))
print("Ex3 a=0.3 sigma=0.1 :", " ".join(f"{v:.2f}" for v in r3))
print("Ex3 ratio           :", " ".join(f"{v:.2f}" for v in r3 / r1))
print(f"Ex3 1/a law         : {1/0.3:.2f}")
rb = mean_row(1.0, 0.1 / 0.3)
print("Ex3 a=1 sigma=0.333 :", " ".join(f"{v:.2f}" for v in rb))
for s in (0.03, 0.01):
    ra = mean_row(0.3, s)
    rr = mean_row(1.0, s)
    print(f"Ex3 sigma={s}: a=0.3 / a=1 ratios:", " ".join(f"{v:.2f}" for v in ra / rr))
means = []
for k in range(20):
    x = 0.3 * np.cos(2 * np.pi * f0 * t) + 0.1 * np.random.default_rng(k).standard_normal(n)
    means.append(1e3 * np.nanmean(lag_if(x, fs, 1)[200:-200]))
print(f"Ex3 mean IF at a=0.3, sigma=0.1 (lag 1): {np.mean(means):.2f} mHz (true 8.00)")

# ------------------------------------------------------------------ Exercise 4
print("== Exercise 4: AM tone with constant-frequency carrier, max interior error (Hz)")
# Same grid and interior as Exp I3 (core = n//8 trimmed from each end, 64 cycles).
for ppc in (4, 6, 8, 12, 16, 32, 64):
    fs = float(ppc)
    n = ppc * 64
    t = np.arange(n) / fs
    x = (1 + 0.5 * np.cos(2 * np.pi * t / 8)) * np.cos(2 * np.pi * t)
    core = slice(n // 8, -n // 8)
    e1 = np.max(np.abs(instantaneous_frequency(x, fs).frequency[core] - 1.0))
    e2 = np.max(np.abs(spec_if(x, fs)[core] - 1.0))
    e3 = np.nanmax(np.abs(desa2(x, fs)[core] - 1.0))
    print(f"Ex4 ppc={ppc}: phase gradient {e1:.2e}  spectral {e2:.2e}  DESA-2 {e3:.4f}")
ppc = 32
fs = float(ppc)
n = ppc * 64
t = np.arange(n) / fs
core = slice(n // 8, -n // 8)
res = []
for per in (16, 8, 4, 2):
    x = (1 + 0.5 * np.cos(2 * np.pi * t / per)) * np.cos(2 * np.pi * t)
    res.append(np.nanmax(np.abs(desa2(x, fs)[core] - 1.0)))
print("Ex4 DESA-2 vs AM period 16,8,4,2 s:", " ".join(f"{v:.5f}" for v in res),
      " ratios:", " ".join(f"{res[i+1]/res[i]:.2f}" for i in range(3)))
# AM + FM (eps = 0.4); a(t) = 1 + 0.5 cos(2 pi t / 8); truth is the FM IF of Exp I3.
eps = 0.4
for ppc in (16, 32, 64):
    fs = float(ppc)
    n = ppc * 64
    t = np.arange(n) / fs
    a = 1 + 0.5 * np.cos(2 * np.pi * t / 8)
    x = a * np.cos(2 * np.pi * t + eps * np.sin(2 * np.pi * t))
    truth = 1 + eps * np.cos(2 * np.pi * t)
    core = slice(n // 8, -n // 8)
    fg = np.abs(instantaneous_frequency(x, fs).frequency - truth)
    fsd = np.abs(spec_if(x, fs) - truth)
    fd = np.abs(desa2(x, fs) - truth)
    print(f"Ex4 AM+FM ppc={ppc}: phase gradient {np.max(fg[core]):.4f}  "
          f"spectral {np.max(fsd[core]):.4f}  DESA-2 {np.nanmax(fd[core]):.4f}")
    if ppc == 64:
        ac = a[core]
        print(f"Ex4 AM+FM ppc=64 phase-gradient error: a<0.75: {np.max(fg[core][ac < 0.75]):.4f}  "
              f"a>1.25: {np.max(fg[core][ac > 1.25]):.4f}")

# ------------------------------------------------------------------ Exercise 5
print("== Exercise 5: chirp 2->6 Hz, 200 samples/s, mean over 10 seeds (0..9)")
fs, T = 200.0, 20.0
t = np.arange(0, T, 1 / fs)
f_true = 2.0 + 0.2 * t
xc = np.cos(2 * np.pi * (2.0 * t + 0.1 * t**2))


def zc(x):
    idx = np.nonzero(np.sign(x[:-1]) * np.sign(x[1:]) < 0)[0]
    tz = t[idx] - x[idx] * (t[idx + 1] - t[idx]) / (x[idx + 1] - x[idx])
    tm = 0.5 * (tz[1:] + tz[:-1])
    f = 1 / (2 * np.diff(tz))
    ok = (tm > 1) & (tm < 19)
    return f[ok] - (2.0 + 0.2 * tm[ok]), idx.size


def smooth(x, k=9):
    return np.convolve(np.pad(x, k // 2, mode="edge"), np.ones(k) / k, mode="valid")


def med11(f):
    return np.array([np.median(f[i - 5 : i + 6]) for i in range(205, f.size - 205)])


rms = lambda v: np.sqrt(np.mean(np.asarray(v) ** 2))
for sigma in (0.02, 0.05, 0.1, 0.2, 0.3, 0.5):
    R = {k: [] for k in ("zc", "zcs", "hr", "hm", "hs", "hsm")}
    C = {"zc": [], "zcs": []}
    med_abs = []
    for seed in range(10):
        x = xc + sigma * np.random.default_rng(seed).standard_normal(t.size)
        e, c = zc(x)
        R["zc"].append(rms(e)); C["zc"].append(c); med_abs.append(np.median(np.abs(e)))
        xs = smooth(x)
        e, c = zc(xs)
        R["zcs"].append(rms(e)); C["zcs"].append(c)
        f = instantaneous_frequency(x, fs).frequency
        R["hr"].append(rms(f[200:-200] - f_true[200:-200]))
        R["hm"].append(rms(med11(f) - f_true[205:-205]))
        fs_ = instantaneous_frequency(xs, fs).frequency
        R["hs"].append(rms(fs_[200:-200] - f_true[200:-200]))
        R["hsm"].append(rms(med11(fs_) - f_true[205:-205]))
    print(f"Ex5 sigma={sigma}: zc {np.mean(R['zc']):.3g} (crossings {np.mean(C['zc']):.2f}, "
          f"median abs err {np.mean(med_abs):.3f}) | zc smoothed {np.mean(R['zcs']):.3g} "
          f"(crossings {np.mean(C['zcs']):.0f}) | Hilbert raw {np.mean(R['hr']):.3f} | "
          f"Hilbert med11 {np.mean(R['hm']):.3f} | Hilbert of smoothed {np.mean(R['hs']):.3f} "
          f"| Hilbert smoothed + med11 {np.mean(R['hsm']):.3f}")

# ------------------------------------------------------------------ Exercise 6
print("== Exercise 6: marginal spectrum vs Fourier periodogram, fs = 100, n = 4000")
fs, n = 100.0, 4000
t = np.arange(n) / fs


def marginal_vs_fourier(x, df=0.5, trim=200):
    imf = emd(x).imfs[0]
    hs = hilbert_spectrum(imf, fs, n_freq=int(fs / 2 / df), trim=trim)
    h = marginal_spectrum(hs)
    xs = imf[trim:-trim]
    f = np.fft.rfftfreq(xs.size, 1 / fs)
    P = 2 * np.abs(np.fft.rfft(xs)) ** 2 / fs**2
    Pb = np.array([P[(f >= lo) & (f < lo + df)].sum() * (f[1] - f[0]) / df
                   for lo in hs.freq - df / 2])
    return hs.freq, h, Pb


cases = {
    "tone 5.25 Hz": np.cos(2 * np.pi * 5.25 * t),
    "chirp 2 to 6 Hz": np.cos(2 * np.pi * (2 * t + 0.05 * t**2)),
    "FM tone": np.cos(2 * np.pi * 5 * t + 0.5 * np.sin(2 * np.pi * 5 * t)),
}
for name, x in cases.items():
    fr, h, Pb = marginal_vs_fourier(x)
    ratio = h.sum() / Pb.sum()
    corr = np.corrcoef(h / 2, Pb)[0, 1]
    hi = fr[h > 0.01 * h.max()]
    pi_ = fr[Pb > 0.01 * Pb.max()]
    print(f"Ex6 {name}: int h / int P = {ratio:.3f}, corr(h/2, P) = {corr:.3f}; "
          f"h bins (>1% of peak) {hi.min():.2f}..{hi.max():.2f}; "
          f"P bins (>1% of peak) {np.round(pi_, 2).tolist()}")
