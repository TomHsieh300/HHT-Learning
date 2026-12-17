"""Reproduces the numbers quoted in the Solutions section of docs/imf.md.

Run:  python docs/solutions/imf.py

Signals are those of docs/demo_imf.py (make_three_components, 100 Hz sampling).
Choices not stated in the text:
  * Ex 1: the scan runs over np.arange(2.6, 7.0, 0.05); the amplitude table uses
    the same scan with a1 = 1 and the stated a2.
  * Ex 2: offset signals are 8 s at 100 Hz; IF statistics use the interior
    (1 s trimmed at each end); the mean-ratio uses the demo's local_mean_ratio.
  * Ex 3: IMF1 of the 40 s signal, whole record, amplitude spectrum 2|X|/N.
  * Ex 4: energies are percentages of the energy of the clean sum x (interior,
    4 s trimmed); the noisy case is shown against both x and x + noise.
"""

from __future__ import annotations

import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "docs"))

from hht import analytic_signal, emd, find_extrema, instantaneous_frequency  # noqa: E402
from demo_imf import local_mean_ratio, make_three_components, zero_crossings  # noqa: E402

FS = 100.0
t, c1, c2, trend = make_three_components()
core = slice(400, -400)


# ------------------------------------------------------------------ Ex 1
def corr_imf1(top, a1=1.0, a2=1.5):
    rate = (top - 1.0) / 40 / 2
    cc = a2 * np.cos(2 * np.pi * (t + rate * t**2))
    res = emd(a1 * c1 + cc + 0.05 * t, t=t)
    return np.corrcoef(res.imfs[0][core], a1 * c1[core])[0, 1]


def first_below(a1=1.0, a2=1.5):
    for f in np.arange(2.6, 7.0, 0.05):
        if corr_imf1(f, a1, a2) < 0.99:
            return f
    return None


print("== Ex 1")
f0 = first_below()
print(f"Ex1 a1=1 a2=1.5: first f_top with corr<0.99 = {f0:.2f} Hz, corr there = {corr_imf1(f0):.3f}")
for f in (4.25, 4.5):
    print(f"Ex1 a1=1 a2=1.5: corr at {f:.2f} Hz = {corr_imf1(f):.3f}")
for a2 in (0.5, 1.0, 1.5, 2.0, 3.0):
    print(f"Ex1 a1=1 a2={a2}: first f_top = {first_below(1.0, a2):.2f} Hz")
print(f"Ex1 a1=2 a2=3: first f_top = {first_below(2.0, 3.0):.2f} Hz")
for f in (3.25, 3.0):
    print(f"Ex1 a1=1 a2=3: corr at {f:.2f} Hz = {corr_imf1(f, 1.0, 3.0):.3f}")

# ------------------------------------------------------------------ Ex 2
print("== Ex 2")
t8 = np.arange(0, 8, 1 / FS)
for off in (0.5, 0.9, 1.5):
    x = np.cos(2 * np.pi * 3 * t8) + off
    mx, mn = find_extrema(x)
    f = instantaneous_frequency(x, FS).frequency[100:-100]
    z = analytic_signal(x)[100:-100]
    ph = np.unwrap(np.angle(z))
    line = (f"Ex2 offset {off}: extrema {mx.size + mn.size}, zero crossings {zero_crossings(x)}, "
            f"mean ratio {local_mean_ratio(t8, x):.3f}, IF {f.min():.2f}..{f.max():.2f} Hz, "
            f"IF<0 {100 * np.mean(f < 0):.1f} %, ")
    print(line + f"net phase advance {(ph[-1] - ph[0]) / 2 / np.pi:.2f} cycles "
          f"in {t8[-101] - t8[100]:.2f} s")
x = np.cos(2 * np.pi * t8) + 0.3 * np.cos(2 * np.pi * 9 * t8)
mx, mn = find_extrema(x)
f = instantaneous_frequency(x, FS).frequency[100:-100]
mean_env = None
from hht.decomposition import _envelope  # noqa: E402
mean_env = 0.5 * (_envelope(t8, x, mx) + _envelope(t8, x, mn))
slow = np.cos(2 * np.pi * t8)
print(f"Ex2 signal C: mean of slow wave, interior = {np.mean(slow[100:-100]):.2e}; "
      f"local mean (envelope) interior mean = {np.mean(mean_env[100:-100]):.2e}; "
      f"max |slow| = {np.max(np.abs(slow[100:-100])):.2f}; "
      f"max |local mean| = {np.max(np.abs(mean_env[100:-100])):.2f}")
print(f"Ex2 signal C: extrema {mx.size + mn.size}, zero crossings {zero_crossings(x)}, "
      f"IF<0 {100 * np.mean(f < 0):.0f} %, IF {f.min():.2f}..{f.max():.2f} Hz")

# ------------------------------------------------------------------ Ex 3
print("== Ex 3")
x = c1 + c2 + trend
res = emd(x, t=t)
X = np.abs(np.fft.rfft(res.imfs[0])) * 2 / t.size
fr = np.fft.rfftfreq(t.size, 1 / FS)
for f0_ in (8.0, 7.75, 8.25):
    k = int(np.argmin(np.abs(fr - f0_)))
    print(f"Ex3 IMF1 line at {fr[k]:.2f} Hz: amplitude {X[k]:.4f}")
mask = np.ones(X.size, bool)
for f0_ in (8.0, 7.75, 8.25):
    mask[int(np.argmin(np.abs(fr - f0_)))] = False
print(f"Ex3 largest other bin: {X[mask].max():.4f} at {fr[mask][np.argmax(X[mask])]:.3f} Hz; DC bin {X[0]:.4f}")
print(f"Ex3 bins above 0.1 % of carrier: {int(np.sum(X > 0.001 * X.max()))}; "
      f"above 1 %: {int(np.sum(X > 0.01 * X.max()))}")

# ------------------------------------------------------------------ Ex 4
print("== Ex 4")
tot = np.sum(x[core] ** 2)
print("Ex4 clean: n_imfs", res.imfs.shape[0], "energy % (of x):",
      [float(round(100 * np.sum(m[core] ** 2) / tot, 1)) for m in res.imfs],
      f"residue {100 * np.sum(res.residue[core] ** 2) / tot:.1f}")
ftrue = 1.0 + 0.04 * t
f_clean = instantaneous_frequency(res.imfs[1], FS).frequency
print(f"Ex4 clean: IF RMS error of IMF2 vs chirp = {np.sqrt(np.mean((f_clean[core] - ftrue[core]) ** 2)):.3f} Hz")
for seed in range(5):
    rng = np.random.default_rng(seed)
    xn = x + 0.3 * rng.standard_normal(x.size)
    rn = emd(xn, t=t)
    K = rn.imfs.shape[0]
    tag = f"Ex4 seed {seed}"
    print(f"{tag}: n_imfs {K}; energy % of x:",
          [float(round(100 * np.sum(m[core] ** 2) / tot, 1)) for m in rn.imfs],
          f"residue {100 * np.sum(rn.residue[core] ** 2) / tot:.1f}")
    totn = np.sum(xn[core] ** 2)
    print(f"{tag}: energy % of xn:",
          [float(round(100 * np.sum(m[core] ** 2) / totn, 1)) for m in rn.imfs],
          f"residue {100 * np.sum(rn.residue[core] ** 2) / totn:.1f}")
    cr = lambda a, b: np.corrcoef(a[core], b[core])[0, 1]
    print(f"{tag}: corr(IMF2,c1)={cr(rn.imfs[1], c1):.3f} corr(IMF3,c2)={cr(rn.imfs[2], c2):.3f} "
          f"corr(IMF4,c2)={cr(rn.imfs[3], c2):.3f} corr(residue,trend)={cr(rn.residue, trend):.3f}")
    f1 = instantaneous_frequency(rn.imfs[0], FS).frequency
    f2 = instantaneous_frequency(rn.imfs[1], FS).frequency
    f3 = instantaneous_frequency(rn.imfs[2], FS).frequency
    print(f"{tag}: IMF1 median IF {np.median(f1[core]):.0f} Hz, negative {100 * np.mean(f1[core] < 0):.0f} %; "
          f"RMS err of IMF2 IF vs chirp {np.sqrt(np.mean((f2[core] - ftrue[core]) ** 2)):.1f} Hz; "
          f"RMS err of IMF3 IF vs chirp {np.sqrt(np.mean((f3[core] - ftrue[core]) ** 2)):.2f} Hz")
