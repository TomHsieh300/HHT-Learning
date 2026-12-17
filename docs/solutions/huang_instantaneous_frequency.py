"""Reproduces the numbers quoted in the Solutions section of
docs/huang_instantaneous_frequency.md (and .zh-TW.md), plus the maximum of the true
IF of the Duffing model quoted in Section 5.4 of the main text.

Run:  python docs/solutions/huang_instantaneous_frequency.py

The signals, helper functions (empirical AM/FM, NHT, DQ, GZC, TEO) and parameters are
those of docs/demo_huang_if.py, imported here so that both scripts use identical code.
Choices not stated in the text: the interior of each record drops 0.5 s at each end
(fs = 200 Hz), 50 samples for the Duffing model, and 100 samples for Exercise 1
(as in the table of Section 3.2).  No figures are written.
"""

from __future__ import annotations

import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "docs"))

import demo_huang_if as D  # noqa: E402
from hht import analytic_signal, find_extrema, instantaneous_frequency  # noqa: E402

trim, errors = D.trim, D.errors

FS = 200.0
t = np.arange(0, 10.0, 1 / FS)
K = int(0.5 * FS)
F0, FA, FM = 10.3, 1.1, 0.7
a_am = 1 + 0.5 * np.cos(2 * np.pi * FA * t)
beta = 3.0
ph_fm = 2 * np.pi * F0 * t + beta * np.sin(2 * np.pi * FM * t)
tf_fm = F0 + beta * FM * np.cos(2 * np.pi * FM * t)
X_AMFM = a_am * np.cos(ph_fm)
X_AM = a_am * np.cos(2 * np.pi * F0 * t)
phi5 = 2 * np.pi * 5.0 * t
X_INTRA = np.cos(phi5 + 0.5 * np.sin(phi5))
TR_INTRA = 5.0 * (1 + 0.5 * np.cos(phi5))


def main() -> None:
    # ------------------------------------------------ main text, Section 5.4
    print("== main text 5.4: true IF of the Duffing model")
    td = np.arange(0, 1025, 1.0)
    inner2 = np.pi / 32 * (td**2 / 512 + 32)
    dphi = np.pi / 64 * (2 * td / 512) + 0.3 * np.cos(inner2) * np.pi / 32 * (2 * td / 512)
    fd = dphi / (2 * np.pi)
    print(f"   max of true IF = {fd.max():.4f} Hz at t = {td[np.argmax(fd)]:.0f}; min = {fd.min():.4f} Hz; "
          f"max over the interior (drop 50) = {trim(fd, 50).max():.4f}")

    # ------------------------------------------------ Exercise 1
    print("== Exercise 1: x = a + cos(alpha t), alpha = 2 pi, 20 s at 200 Hz, interior = drop 100 each end")
    al = 2 * np.pi
    t6 = np.arange(0, 20, 1 / FS)
    for a6 in (0.5, 1.5):
        x6 = a6 + np.cos(al * t6)
        w = instantaneous_frequency(x6, FS).frequency[100:-100] * 2 * np.pi
        print(f"   Exercise 1, a = {a6}: IF range {w.min():.4f} .. {w.max():.4f} rad/s, mean {w.mean():.4f}, "
              f"negative {np.mean(w < 0):.2%}")
        print(f"   Exercise 1, a = {a6}: closed form alpha/(1+a) = {al / (1 + a6):.4f}, alpha/(1-a) = {al / (1 - a6):.4f}")
    print(f"   Exercise 1, a = 1.5: closed-form negative fraction 1 - arccos(-1/a)/pi = {1 - np.arccos(-1 / 1.5) / np.pi:.2%}")
    print(f"   Exercise 1, a = 0: IF = alpha exactly? max |IF - alpha| = "
          f"{np.max(np.abs(instantaneous_frequency(np.cos(al * t6), FS).frequency[100:-100] * 2 * np.pi - al)):.2e}")

    # ------------------------------------------------ Exercise 2
    print("== Exercise 2: DQ phase recovery on the AM-FM signal (fs = 200 Hz)")
    fa = D.direct_quadrature(X_AMFM, FS, use_arccos=True)[0]
    fb = D.direct_quadrature(X_AMFM, FS, median=False)[0]
    fc = D.direct_quadrature(X_AMFM, FS)[0]
    print(f"   Exercise 2: arccos rms {errors(fa, tf_fm, K)[0]:.4f} Hz, negative samples {np.mean(trim(fa, K) < 0):.2%}")
    print(f"   Exercise 2: arctan rms {errors(fb, tf_fm, K)[0]:.4f} Hz; with median3 rms {errors(fc, tf_fm, K)[0]:.4f} Hz")
    print("   Exercise 2: pure FM, carrier 10.3 Hz, DQ rms error (Hz) versus sampling rate")
    for fs_ in (400.0, 200.0, 100.0, 60.0, 40.0):
        tt = np.arange(0, 10, 1 / fs_)
        phs = 2 * np.pi * F0 * tt + beta * np.sin(2 * np.pi * FM * tt)
        trs = F0 + beta * FM * np.cos(2 * np.pi * FM * tt)
        xs = np.cos(phs)
        k2 = int(0.5 * fs_)
        ra = errors(D.direct_quadrature(xs, fs_, median=False)[0], trs, k2)[0]
        rb = errors(D.direct_quadrature(xs, fs_)[0], trs, k2)[0]
        r8 = errors(D.direct_quadrature(xs, fs_, up=8)[0], trs, k2)[0]
        rn = errors(D.nht(xs, fs_)[0], trs, k2)[0]
        print(f"   Exercise 2: fs {fs_:4.0f} ({fs_ / F0:5.1f} samples/cycle): raw {ra:.4f}  +median {rb:.4f}  "
              f"+median 8x {r8:.4f}  NHT {rn:.4f}")

    # ------------------------------------------------ Exercise 3
    print("== Exercise 3: TEO")
    for fs_ in (200.0, 50.0, 20.0):
        tt = np.arange(0, 10, 1 / fs_)
        w, _ = D.teager_if(np.cos(2 * np.pi * 3.0 * tt), fs_)
        pred = np.sin(2 * np.pi * 3.0 / fs_) * fs_ / (2 * np.pi)
        print(f"   Exercise 3: 3 Hz tone, fs = {fs_:3.0f}: measured {np.mean(trim(w, int(0.5 * fs_))):.5f} Hz, "
              f"prediction {pred:.5f} Hz")
    xs = np.exp(-0.5 * t) * np.cos(2 * np.pi * 3.0 * t)
    w, _ = D.teager_if(xs, FS)
    cont = np.sqrt((2 * np.pi * 3.0) ** 2 + 0.5**2) / (2 * np.pi)
    bias = np.sin(2 * np.pi * 3.0 / FS) * FS / (2 * np.pi) - 3.0
    print(f"   Exercise 3: damped tone gamma = 0.5: continuous value {cont:.5f} Hz, measured mean "
          f"{np.mean(trim(w, K)):.4f} Hz, discretisation bias {bias:+.5f} Hz")
    print(f"   Exercise 3: 10.3 Hz tone at fs = 200: TEO bias = {np.sin(2 * np.pi * 10.3 / FS) * FS / (2 * np.pi) - 10.3:+.4f} Hz")
    for fs_ in (200.0, 2000.0):
        tt = np.arange(0, 10, 1 / fs_)
        x2 = (1 + 0.5 * np.cos(2 * np.pi * 1 * tt)) * np.cos(2 * np.pi * 10 * tt)
        w2, _ = D.teager_if(x2, fs_)
        k2 = int(0.5 * fs_)
        v = trim(w2, k2)
        print(f"   Exercise 3: AM 1 Hz, m = 0.5, on 10 Hz, fs = {fs_:4.0f}: TEO IF {v.min():.4f} .. {v.max():.4f} Hz, "
              f"rms error {np.sqrt(np.mean((v - 10) ** 2)):.4f} Hz")
    x2 = (1 + 0.5 * np.cos(2 * np.pi * 1 * t)) * np.cos(2 * np.pi * 10 * t)
    r = trim(instantaneous_frequency(x2, FS).frequency, K)
    print(f"   Exercise 3: analytic-signal IF on the same AM signal (fs = 200): rms error {np.sqrt(np.mean((r - 10) ** 2)):.1e} Hz")

    # ------------------------------------------------ Exercise 4
    print("== Exercise 4: GZC")
    xt = np.cos(2 * np.pi * 10.3 * t)
    g = D.gzc(xt, FS)
    e = trim(g, K) - 10.3
    e = e[np.isfinite(e)]
    print(f"   Exercise 4: GZC on a pure 10.3 Hz tone: rms error {np.sqrt(np.mean(e**2)):.4f} Hz, max {np.max(np.abs(e)):.4f} Hz")
    g = D.gzc(X_INTRA, FS)
    fq = D.direct_quadrature(X_INTRA, FS)[0]
    gt = trim(g, K)
    print(f"   Exercise 4: true IF range {TR_INTRA.min():.3f} .. {TR_INTRA.max():.3f} Hz, std {trim(TR_INTRA, K).std():.4f}")
    print(f"   Exercise 4: GZC range {np.nanmin(gt):.3f} .. {np.nanmax(gt):.3f} Hz, mean {np.nanmean(gt):.4f}, std {np.nanstd(gt):.4f}")
    print(f"   Exercise 4: DQ  range {trim(fq, K).min():.3f} .. {trim(fq, K).max():.3f} Hz, mean {trim(fq, K).mean():.4f}, "
          f"std {trim(fq, K).std():.4f}")

    # ------------------------------------------------ Exercise 5
    print("== Exercise 5: empirical AM/FM normalisation")
    for name, (x, true_a) in {"AM": (X_AM, a_am), "AM-FM": (X_AMFM, a_am),
                              "tone": (np.cos(2 * np.pi * F0 * t), np.ones_like(t)),
                              "intrawave": (X_INTRA, np.ones_like(t))}.items():
        F, A, n_it = D.empirical_am_fm(x)
        y = x.copy()
        ys = []
        for _ in range(2):
            y = y / np.maximum(D.spline_envelope(y), 1e-12)
            ys.append(np.abs(y).max())
        rmsA = float(np.sqrt(np.mean(trim(A - true_a, K) ** 2)))
        print(f"   Exercise 5, {name:9s}: max|y1| = {ys[0]:.4f}, max|y2| = {ys[1]:.4f}, passes = {n_it}, "
              f"amplitude rms error {rmsA:.4f}")

    # ------------------------------------------------ Exercise 6
    print("== Exercise 6: beating pair cos(2 pi 9 t) + cos(2 pi 11 t)")
    xb = np.cos(2 * np.pi * 9 * t) + np.cos(2 * np.pi * 11 * t)
    Fb, Ab, nb = D.empirical_am_fm(xb)
    fbi = trim(np.gradient(np.unwrap(np.angle(analytic_signal(Fb)))) * FS / (2 * np.pi), K)
    print(f"   Exercise 6: normalisation passes {nb}")
    mxA, _ = find_extrema(Ab)
    print(f"   Exercise 6: maxima of the empirical AM (whole record) {mxA.size}, spacing {np.mean(np.diff(t[mxA])):.4f} s "
          f"({1 / np.mean(np.diff(t[mxA])):.3f} Hz)")
    inter = [i for i in mxA if K <= i < t.size - K]
    print(f"   Exercise 6: maxima in the interior {len(inter)}, spacing {np.mean(np.diff(t[inter])):.4f} s "
          f"({1 / np.mean(np.diff(t[inter])):.3f} Hz)")
    env = np.abs(2 * np.cos(2 * np.pi * 1 * t))
    print(f"   Exercise 6: empirical AM vs |2 cos(2 pi t)| interior rms {np.sqrt(np.mean(trim(Ab - env, K) ** 2)):.4f}")
    print(f"   Exercise 6: carrier IF mean {fbi.mean():.4f}, median {np.median(fbi):.4f} Hz, "
          f"{int(np.sum(np.abs(fbi - 10) > 1))} of {fbi.size} samples farther than 1 Hz from 10 Hz")
    fh = trim(instantaneous_frequency(xb, FS).frequency, K)
    print(f"   Exercise 6: plain HT on the raw sum: IF {fh.min():.2f} .. {fh.max():.2f} Hz, negative {np.mean(fh < 0):.2%}")


if __name__ == "__main__":
    main()
