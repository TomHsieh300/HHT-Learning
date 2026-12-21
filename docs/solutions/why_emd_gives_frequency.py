"""Reproduces the numbers quoted in the Solutions section of
docs/why_emd_gives_frequency.md.

Run:  python docs/solutions/why_emd_gives_frequency.py

Signals, seeds and interior windows follow docs/demo_why_emd.py. Choices that
the text does not state:
  * Ex 1: the RMS distance of IMF1 to the true 8 Hz tone is taken over the whole
    4 s record (both full and interior values are printed); the SD sequence is
    recomputed with the sifting loop of the package (sum m^2 / sum h^2).
  * Ex 2: the same 10 s, 100 Hz two-tone signal as Exp 1 with interior
    samples 100:-100; Delta = 2*pi*(f1 - f2)*t sampled at the same instants.
  * Ex 3: the three maps take a few tens of seconds.
  * Ex 4: the moving average uses np.convolve(..., "same") with a boxcar; the
    band-pass is an ideal FFT mask; RMS error is IF vs true f in the interior.
  * Ex 5: "weighted mean IF" is the marginal-spectrum-weighted mean frequency.
"""

from __future__ import annotations

import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from hht import (  # noqa: E402
    emd,
    find_extrema,
    hilbert_spectrum,
    instantaneous_frequency,
    marginal_spectrum,
)
from hht.decomposition import _envelope  # noqa: E402

# ------------------------------------------------------------------ Ex 1
print("== Ex 1")
fs = 100.0
t = np.arange(0, 4, 1 / fs)
fast = np.cos(2 * np.pi * 8 * t)
x = fast + 1.5 * np.cos(2 * np.pi * 1 * t)
for sd in (0.2, 0.005, 1e-4, 1e-6):
    r = emd(x, t=t, sd_threshold=sd)
    d_full = np.sqrt(np.mean((r.imfs[0] - fast) ** 2))
    d_int = np.sqrt(np.mean((r.imfs[0][100:-100] - fast[100:-100]) ** 2))
    print(f"Ex1 sd_threshold={sd:g}: n_sifts={r.n_sifts}, RMS to true 8 Hz tone "
          f"(full {d_full:.3f}, interior {d_int:.3f})")
h = x.copy()
seq = []
for k in range(4):
    mx, mn = find_extrema(h)
    mean = 0.5 * (_envelope(t, h, mx) + _envelope(t, h, mn))
    seq.append(np.sum(mean**2) / np.sum(h**2))
    h = h - mean
print("Ex1 SD sequence (sifts 1..4):", " ".join(f"{s:.4f}" for s in seq))

fs = 100.0
t = np.arange(0, 20, 1 / fs)
print("Ex1 amplitude modulation (fast tone 8 Hz, 20 s, interior 200:-200)")
for fm in (0.2, 2.0):
    x = (1 + 0.8 * np.cos(2 * np.pi * fm * t)) * np.cos(2 * np.pi * 8 * t)
    for sd, ms in [(0.2, 100), (0.005, 100), (0.0, 100), (0.0, 1000)]:
        r = emd(x, t=t, sd_threshold=sd, max_sifts=ms)
        a = instantaneous_frequency(r.imfs[0], fs=fs).amplitude[200:-200]
        print(f"Ex1 fm={fm} threshold={sd} max_sifts={ms}: sifts(IMF1)={r.n_sifts[0]}, "
              f"envelope {a.min():.3f}..{a.max():.3f}, std {a.std():.3f}")

# ------------------------------------------------------------------ Ex 2
print("== Ex 2")
fs, T = 100.0, 10.0
t = np.arange(0, T, 1 / fs)
f1, f2 = 10.0, 1.0
w1, w2 = f1, f2  # frequencies in Hz (the formula is linear in omega)
core = slice(100, -100)


def raw_if(a2):
    x = np.cos(2 * np.pi * f1 * t) + a2 * np.cos(2 * np.pi * f2 * t)
    return instantaneous_frequency(x, fs).frequency[core]


def exact_if(a1, a2):
    D = 2 * np.pi * (f1 - f2) * t[core]
    c = np.cos(D)
    return (a1**2 * w1 + a2**2 * w2 + a1 * a2 * (w1 + w2) * c) / (a1**2 + a2**2 + 2 * a1 * a2 * c)


np.seterr(invalid="ignore")
for a2 in (2.0, 0.2, 1.0, 5.0, 9.0, 11.0, 20.0):
    f = raw_if(a2)
    line = (f"Ex2 a2={a2}: negative samples (raw IF) {int(np.sum(f < 0))}, "
            f"range {f.min():.2f}..{f.max():.2f} Hz, median {np.median(f):.2f}, mean {f.mean():.2f}")
    fe = exact_if(1.0, a2)
    line += f"; exact-IF negatives {int(np.sum(fe < 0))}"
    print(line)
print("Ex2 exact extremes a2=2:", (1 * w1 + 2 * w2) / 3, (1 * w1 - 2 * w2) / (1 - 2))
print("Ex2 exact extremes a2=0.2:", (1 * w1 + 0.2 * w2) / 1.2, (1 * w1 - 0.2 * w2) / 0.8)
print("Ex2 first-order (swapped roles) a2=0.2: 10 -/+ 0.2*9 =", 10 - 1.8, 10 + 1.8)
# r = 0.5 (a2 = 2): original first-order formula
D = 2 * np.pi * (f1 - f2) * t[core]
r_ = 0.5
f_first = w2 + r_ * (w1 - w2) * np.cos(D)
print(f"Ex2 r=0.5 original formula: range {f_first.min():.1f}..{f_first.max():.1f} Hz, "
      f"negative samples {int(np.sum(f_first < 0))}")

# ------------------------------------------------------------------ Ex 3
print("== Ex 3")


def exp4(spc, cycles=40):
    n = cycles * spc
    tt = np.arange(n) / spc
    core_ = slice(int(0.2 * n), int(0.8 * n))
    ok = np.zeros((11, 14), bool)
    for j, f in enumerate(np.round(np.linspace(0.30, 0.95, 14), 3)):
        for i, a in enumerate(np.logspace(-1, 1, 11)):
            fst = np.cos(2 * np.pi * tt)
            r = emd(fst + a * np.cos(2 * np.pi * f * tt + 0.7), t=tt)
            err = np.sqrt(np.mean((r.imfs[0][core_] - fst[core_]) ** 2))
            ok[i, j] = err < 0.2 * min(1.0, a) / np.sqrt(2)
    return ok


fr = np.round(np.linspace(0.30, 0.95, 14), 3)
ar = np.logspace(-1, 1, 11)
maps = {spc: exp4(spc) for spc in (8, 20, 50)}
for spc, m in maps.items():
    print(f"Ex3 {spc} samples/cycle: successful cells {int(m.sum())} of {m.size}")
print("Ex3 map 50 == map 20:", bool(np.array_equal(maps[50], maps[20])))
for other in (8, 50):
    diff = np.argwhere(maps[other] != maps[20])
    print(f"Ex3 cells where {other} differs from 20:", [(round(float(ar[i]), 2), float(fr[j]),
                                                         bool(maps[other][i, j]), bool(maps[20][i, j]))
                                                        for i, j in diff])
for i, a in ((5, 1.0), (3, 0.4), (7, 2.51)):
    for spc, m in maps.items():
        row = m[i]
        print(f"Ex3 a={ar[i]:.2f} ({spc}/cycle): successes at f = {fr[row].tolist()}")

# ------------------------------------------------------------------ Ex 4
print("== Ex 4")
rng = np.random.default_rng(1)
fs, T = 1.0, 2000.0
t = np.arange(0, T, 1 / fs)
f_true = 0.008 + 0.0015 * np.sin(2 * np.pi * t / T)
phase = 2 * np.pi * np.cumsum(f_true) / fs
x_clean = np.cos(phase)
x = x_clean + 0.5 * rng.standard_normal(t.size)
core = slice(200, -200)


def exp6(sig):
    res = emd(sig, t=t)
    best, best_d = 0, 1e9
    for k in range(res.imfs.shape[0]):
        fk = instantaneous_frequency(res.imfs[k], fs).frequency
        d = abs(np.median(fk[core]) - 0.008)
        if d < best_d:
            best, best_d = k, d
    fb = instantaneous_frequency(res.imfs[best], fs).frequency
    corr = np.corrcoef(fb[core], f_true[core])[0, 1]
    rms = 1e3 * np.sqrt(np.mean((fb[core] - f_true[core]) ** 2))
    return res.imfs.shape[0], best + 1, corr, rms


def lowpass(sig, fc):
    X = np.fft.rfft(sig)
    fq = np.fft.rfftfreq(sig.size)
    X[fq > fc] = 0
    return np.fft.irfft(X, sig.size)


def bandpass(sig, lo, hi):
    X = np.fft.rfft(sig)
    fq = np.fft.rfftfreq(sig.size)
    X[(fq < lo) | (fq > hi)] = 0
    return np.fft.irfft(X, sig.size)


def report(label, sig):
    k, b, c, r = exp6(sig)
    print(f"Ex4 {label:28s}: IMFs {k}, chosen IMF{b}, corr {c:.2f}, RMS error {r:.2f} mHz")


report("none", x)
report("noise-free tone", x_clean)
for fc in (0.05, 0.03, 0.02, 0.015, 0.012):
    report(f"FFT low-pass {1e3 * fc:.0f} mHz", lowpass(x, fc))
for w in (5, 11, 21):
    report(f"moving average {w}", np.convolve(x, np.ones(w) / w, mode="same"))
report("band-pass 5..12 mHz", bandpass(x, 0.005, 0.012))

# ------------------------------------------------------------------ Ex 5
print("== Ex 5")
res = emd(x, t=t)
for k in (3, 4):
    fk = instantaneous_frequency(res.imfs[k], fs).frequency
    print(f"Ex5 IMF{k + 1}: median IF {1e3 * np.median(fk[core]):.2f} mHz")
imf = res.imfs[4]
hs = hilbert_spectrum(imf, fs=1.0, n_freq=100, fmin=0.0, fmax=0.05, trim=200)
m = marginal_spectrum(hs)
print(f"Ex5 marginal peak {1e3 * hs.freq[np.argmax(m)]:.2f} mHz; "
      f"marginal-weighted mean IF {1e3 * np.sum(hs.freq * m) / np.sum(m):.2f} mHz; "
      f"true tone mean {1e3 * f_true[core].mean():.2f} mHz")
r5 = instantaneous_frequency(imf, fs)
fi, am = r5.frequency[core], r5.amplitude[core]
p = np.percentile(fi, [5, 50, 95])
inside = (fi >= 0.0065) & (fi <= 0.0095)
print(f"Ex5 IF percentiles 5/50/95: {1e3 * p[0]:.1f} {1e3 * p[1]:.1f} {1e3 * p[2]:.1f} mHz")
print(f"Ex5 samples inside 6.5..9.5 mHz: {100 * inside.mean():.0f} %; "
      f"marginal weight inside: {100 * np.sum(m[(hs.freq >= 0.0065) & (hs.freq <= 0.0095)]) / np.sum(m):.0f} %")
print(f"Ex5 IF corr with true f: {np.corrcoef(fi, f_true[core])[0, 1]:.2f}")
print(f"Ex5 amplitude min {am.min():.2f}, median {np.median(am):.2f}")
print(f"Ex5 peak offset from 8 mHz: {8 - 1e3 * hs.freq[np.argmax(m)]:.2f} mHz")
