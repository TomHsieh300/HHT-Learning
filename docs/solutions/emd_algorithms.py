"""Reproduces the numbers quoted in the Solutions section of
docs/emd_algorithms.md (and .zh-TW.md).

Run:  python docs/solutions/emd_algorithms.py

Signals, seeds and helpers (X3, H, sigma_of, orthogonality, ...) are those of
docs/demo_emd_algorithms.py, imported so that both scripts use identical code.
Choices not stated in the text: Exercise 3 uses n = 1000 samples, phase 0.3 and the
core "middle 90%" of Section 3 for e(f); Exercise 5 reports the minimum of 15 timing
runs and uses the white-noise seed 1 of the demo (timings are machine dependent,
sift and IMF counts are not).  No figures are written.
"""

from __future__ import annotations

import pathlib
import sys
import time

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "docs"))

import demo_emd_algorithms as D  # noqa: E402
from hht import emd, find_extrema  # noqa: E402
from hht.decomposition import _envelope  # noqa: E402

X3, H, T, HI, LO, CORE = D.X3, D.H, D.T, D.HI, D.LO, D.CORE
rms, sigma_of, orthogonality, n_extrema = D.rms, D.sigma_of, D.orthogonality, D.n_extrema


def ex1() -> None:
    print("== Exercise 1")
    tt = np.arange(1000) / 100.0
    base = np.cos(2 * np.pi * 10.0 * tt)
    weak = (tt > 4.0) & (tt < 5.0)
    h = np.where(weak, 0.2 * base + 0.04, base)
    sigma, m, _, _ = sigma_of(h, tt)
    sd = float(np.sum(m * m) / np.sum(h * h))
    frac = float(np.mean(sigma < 0.05))
    print(f"   Exercise 1: SD = {sd:.4f}; fraction sigma<0.05 = {frac:.3f}; max sigma = {sigma.max():.3f}")
    print(f"   Exercise 1: alpha needed >= 1 - fraction = {1 - frac:.3f}; theta2 needed > {sigma.max():.3f}")
    print(f"   Exercise 1: Rilling default satisfied: {bool(frac >= 0.95 and np.all(sigma < 0.5))}")


def ex2() -> None:
    print("== Exercise 2")
    eps = 0.05
    print(f"   Exercise 2: SD<0.05 accepts c/A < sqrt(eps/(2(1-eps))) = {np.sqrt(eps / (2 * (1 - eps))):.4f}")
    c = 0.05
    print(f"   Exercise 2: at c/A = 0.05 the SD formula gives {c * c / (0.5 + c * c):.5f}")
    c = 0.5
    print(f"   Exercise 2: at c/A = 0.5 the SD formula gives {c * c / (0.5 + c * c):.5f}")
    print(f"   Exercise 2: ratio of accepted offsets 0.1622/0.05 = {np.sqrt(eps / (2 * (1 - eps))) / 0.05:.2f}")
    tt = np.arange(2000) / D.FS
    for c in (0.162, 0.5):
        h = np.cos(2 * np.pi * 5.0 * tt + 0.3) + c
        mx, mn = find_extrema(h)
        mm = 0.5 * (_envelope(tt, h, mx) + _envelope(tt, h, mn))
        sd = float(np.sum(mm * mm) / np.sum(h * h))
        sg = sigma_of(h, tt)[0]
        print(f"   Exercise 2: c/A = {c}: SD measured {sd:.5f}, formula {c * c / (0.5 + c * c):.5f}, median sigma {np.median(sg):.4f}")


def ex3() -> None:
    print("== Exercise 3")
    k = np.arange(1000)
    for f in (0.25, 0.2):
        x = np.cos(2 * np.pi * f * k + 0.3)
        mx, mn = find_extrema(x)
        print(f"   Exercise 3: f = {f}: maxima in [{x[mx].min():.4f}, {x[mx].max():.4f}], minima in [{x[mn].min():.4f}, {x[mn].max():.4f}]"
              f", mean envelope level (max + min)/2 = {(x[mx].mean() + x[mn].mean()) / 2:.4f}")
    core = slice(50, -50)

    def e_of(f):
        x = np.cos(2 * np.pi * f * k + 0.3)
        r = emd(x)
        return float(np.linalg.norm((x - r.imfs[0])[core]) / np.linalg.norm(x[core]))

    for f in (0.25, 0.2, 0.317, 0.371):
        print(f"   Exercise 3: e(f = {f}) = {e_of(f):.3e}")
    print("   Exercise 3: extrema counts, n = 1000")
    for f in (0.05, 0.2, 0.4, 0.45, 0.49):
        x = np.cos(2 * np.pi * f * k + 0.3)
        print(f"   Exercise 3: f = {f}: samples/period {1 / f:.2f}, detected {n_extrema(x)}, 2fn = {2 * f * k.size:.0f}")


def ex4() -> None:
    print("== Exercise 4 (SD 0.05 / Rilling defaults, cubic against linear)")
    for name, x in (("X3", X3), ("H", H)):
        for crit in ("sd", "rilling"):
            if name == "X3" and crit == "rilling":
                continue
            for interp in ("cubic", "linear"):
                r = emd(x, T, interpolation=interp, stopping=crit)
                io, _ = orthogonality(x, r)
                head = str(r.n_sifts[:6]) if r.imfs.shape[0] > 6 else str(r.n_sifts)
                print(f"   Exercise 4: {name:2s} {crit:7s} {interp:6s}: #IMF {r.imfs.shape[0]:3d}, sifts {head}, total {sum(r.n_sifts)}, IO {io:.2e}")
    for interp in ("cubic", "linear"):
        r = emd(X3, T, interpolation=interp)
        print(f"   Exercise 4: X3 {interp}: 8 Hz error {rms((r.imfs[0] - HI)[CORE]):.4f}")


def ex5() -> None:
    print("== Exercise 5 (timings are machine dependent)")
    ns, tms = [], []
    rng = np.random.default_rng(1)
    for n in (1000, 2000, 4000, 8000, 16000, 32000):
        x = rng.standard_normal(n)
        ts = []
        for _ in range(15):
            t0 = time.perf_counter()
            emd(x, max_imfs=1, max_sifts=1)
            ts.append(time.perf_counter() - t0)
        ns.append(n)
        tms.append(min(ts))
    print("   Exercise 5: time of one sift (ms): " + ", ".join(f"{1e3 * v:.2f}" for v in tms))
    print("   Exercise 5: ratios when n doubles: " + ", ".join(f"{b / a:.2f}" for a, b in zip(tms[:-1], tms[1:])))
    print(f"   Exercise 5: log-log slope {np.polyfit(np.log(ns), np.log(tms), 1)[0]:.2f}")
    rng = np.random.default_rng(1)
    imf, sifts = [], []
    for n in ns:
        r = emd(rng.standard_normal(n))
        imf.append(r.imfs.shape[0])
        sifts.append(sum(r.n_sifts))
    print(f"   Exercise 5: full decomposition #IMF {imf}, total sifts {sifts}")
    ts = []
    for _ in range(9):
        t0 = time.perf_counter()
        emd(H, T)
        ts.append(time.perf_counter() - t0)
    print(f"   Exercise 5: default decomposition of H: {1e3 * min(ts):.1f} ms (minimum of 9 runs)")


def ex6() -> None:
    print("== Exercise 6 (IMF1 of H, theta1 = 0.05, theta2 = 0.5 unless stated)")
    rows = [("default, alpha = 0.05", {}),
            ("alpha = 0.5", dict(alpha=0.5)),
            ("alpha = 1", dict(alpha=1.0)),
            ("alpha = 0", dict(alpha=0.0)),
            ("alpha = 0, theta1 = theta2 = 0.5", dict(alpha=0.0, theta1=0.5, theta2=0.5)),
            ("alpha = 0, theta1 = theta2 = 0.05", dict(alpha=0.0, theta1=0.05, theta2=0.05))]
    for name, kw in rows:
        r = emd(H, T, max_imfs=1, stopping="rilling", **kw)
        print(f"   Exercise 6: {name:36s} sifts = {r.n_sifts[0]}")


if __name__ == "__main__":
    ex1()
    ex2()
    ex3()
    ex4()
    ex5()
    ex6()
