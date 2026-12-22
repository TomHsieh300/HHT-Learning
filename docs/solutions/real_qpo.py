"""Reproduces the numbers quoted in the Solutions section of docs/real_mhz_qpo.md (and docs/real_mhz_qpo.zh-TW.md).

Run:  python docs/solutions/real_qpo.py        (a few seconds)
"""

from __future__ import annotations

import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "docs")]

import _mhz_qpo as q  # noqa: E402
from hht import emd  # noqa: E402

print("Ex1  what the barycentric correction does to a frequency")
with np.load(q.DATA) as z:
    for obs in ("obs1", "obs2", "obs3", "obs4"):
        first, last = z[f"{obs}_delay"]
        change = (last - first) / (z[obs].shape[1] * q.DT)
        print(f"   {obs}: relative change of the period {change:+.1e}, of 8 mHz {-8 * change:+.1e} mHz")
print(f"   0.4 s is {0.4 / 125:.2%} of a cycle of 125 s")

print("Ex2  the power expected from an amplitude: P = n A^2 / (4 variance)")
for name in ("Obs1", "Obs4"):
    t, x = q.segment(name)
    n = int(q.WINDOW / q.DT)
    amplitude = np.sqrt(4 * x.var() * np.median(q.track(t, x)[1]) / n)
    print(f"   {name}: {n} samples, variance {x.var():.0f}, median power {np.median(q.track(t, x)[1]):.0f} -> amplitude {amplitude:.1f} counts/s")
print(f"   chance that noise exceeds a power of 9 at one frequency {np.exp(-9):.1e}")

print("Ex3  which component? mean period of component k in white noise, about 3 * 2^(k-1) samples")
print("   " + ", ".join(f"c{k}: {3 * 2 ** (k - 1) * q.DT:.0f} s = {1e3 / (3 * 2 ** (k - 1) * q.DT):.1f} mHz" for k in range(3, 8)))
t, x = q.segment("Obs1")
for label, setting in (("10 sifts", q.PAPER), ("default rule", q.DEFAULT)):
    c = q.components(x, 0, setting)
    print(f"   Obs1, {label}: " + ", ".join(f"c{k + 1} {1e3 * np.count_nonzero(np.diff(np.signbit(v))) / (2 * v.size * q.DT):.1f}" for k, v in enumerate(c) if 2 < k + 1 < 8), "mHz")

print(f"   Obs1, default rule: sifts per IMF of one EMD {emd(x).n_sifts}")

print("Ex4  how much of a bin changes when the bins move by a fraction s")
base = q.load("obs1")[1]
quiet = slice(6000, 18000)
for s in (1, 3, 5):
    moved = q.load("obs1", s)[1]
    print(f"   s = {s}/6: correlation of the two light curves {np.corrcoef(base[quiet], moved[quiet])[0, 1]:.2f} (expected {1 - s / 6:.2f}), "
          f"rms difference {np.std(base[quiet] - moved[quiet]):.1f} counts/s (expected {np.sqrt(2 * s / 6 * base[quiet].mean() / q.DT):.1f})")

print("Ex5  the error of a phase bin")
for name in ("Obs1", "Obs2"):
    x = q.segment(name)[1]
    print(f"   {name}: {x.size / q.PHASE_BINS:.0f} samples per bin, Poisson error {np.sqrt(x.mean() / q.DT / (x.size / q.PHASE_BINS)):.2f} counts/s")
