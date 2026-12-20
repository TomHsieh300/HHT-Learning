"""Reproduces the numbers quoted in the Solutions section of docs/ensemble_emd.md
(and docs/ensemble_emd.zh-TW.md), plus the E2 reconstruction-error table of the main text.

Run:  python docs/solutions/ensemble_emd.py        (a few minutes)

Signal: the E1 signal of section 1 (1.5 cos(2 pi 0.5 t) + 0.5 cos(2 pi 12 t) on 8 < t < 12 s,
20 s at 100 Hz).  Choices where the text is silent:
  Ex1  five seeds 0..4, eemd defaults (noise_std 0.2, default max_imfs); identity check with seed 0.
  Ex2  seeds 0, 1, 2 averaged, n_ensemble=100; EMD column from emd(x, max_imfs=9).
  Ex3  one draw w = 0.2 std(x) rng.standard_normal(N) with several seeds printed (the text
       does not give the seed; the seed matching the quoted counts is marked in the output).
  Ex4  n_ensemble=20, seed=5.
  Ex5  n_ensemble=1, seed=2; v rebuilt from the library's own noise-mode recipe.
  Ex6  the EEMD of E8 (n_ensemble=100, seed 1), and 4 rows of white noise from seed 6.
  Ex7  a 1 Hz tone, and the EEMD of E8 post-processed twice.
"""

from __future__ import annotations

import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "docs"))

from _realtime import postprocess  # noqa: E402
from hht import ceemdan, eemd, emd  # noqa: E402

FS = 100.0
T = np.arange(0, 20, 1 / FS)
LOW = 1.5 * np.cos(2 * np.pi * 0.5 * T)
BURST = np.where((T > 8) & (T < 12), 0.5 * np.cos(2 * np.pi * 12 * T), 0.0)
X = LOW + BURST
N = X.size


def rms(e):
    return float(np.sqrt(np.mean(np.asarray(e) ** 2)))


def corr(a, b):
    return 0.0 if np.std(a) == 0 else float(np.corrcoef(a, b)[0, 1])


def best(imfs, ref):
    return max(corr(i, ref) for i in imfs)


def recon_err(x, r):
    return rms(x - r.imfs.sum(0) - r.residue)


def main_text_e2():
    print(f"[main] std(x) = {np.std(X):.3f}")
    print("[main] E2 table (seed 3 as in demo_ensemble.py): n, EEMD, predicted, CEEMD, CEEMDAN")
    for n in (10, 40, 160):
        e = eemd(X, T, n_ensemble=n, seed=3)
        c = eemd(X, T, n_ensemble=n // 2, complementary=True, seed=3)
        a = ceemdan(X, T, n_ensemble=n, seed=3)
        print(f"[main] n={n}: {recon_err(X, e):.2e} {0.2 * np.std(X) / np.sqrt(n):.2e} "
              f"{recon_err(X, c):.2e} {recon_err(X, a):.2e}")


def ex1():
    for n in (10, 40, 160):
        err = [recon_err(X, eemd(X, T, n_ensemble=n, seed=s)) for s in range(5)]
        print(f"[Ex1] n={n}: measured {np.mean(err):.2e}, predicted {0.2 * np.std(X) / np.sqrt(n):.2e}")
    meas, pred = [], []
    for eps in (0.05, 0.1, 0.2, 0.4):
        err = np.mean([recon_err(X, eemd(X, T, n_ensemble=40, noise_std=eps, seed=s)) for s in range(5)])
        meas.append(err); pred.append(eps * np.std(X) / np.sqrt(40))
        print(f"[Ex1] n=40 eps={eps}: measured {err:.2e}, predicted {pred[-1]:.2e}, measured/eps {err / eps:.3f}")
    for n in (10, 40, 160):
        r = eemd(X, T, n_ensemble=n, seed=0)
        rng = np.random.default_rng(0)
        wbar = np.mean([0.2 * np.std(X) * rng.standard_normal(N) for _ in range(n)], axis=0)
        print(f"[Ex1] identity, seed 0, n={n}: rms of x - sum(c) - r + wbar = {rms(X - r.imfs.sum(0) - r.residue + wbar):.1e}"
              f" (max abs {np.max(np.abs(X - r.imfs.sum(0) - r.residue + wbar)):.1e})")


def ex2():
    rows = []
    for a in (0.5, 0.4, 0.3, 0.25, 0.2, 0.15, 0.1):
        burst = np.where((T > 8) & (T < 12), a * np.cos(2 * np.pi * 12 * T), 0.0)
        x = LOW + burst
        c_emd = corr(emd(x, t=T, max_imfs=9).imfs[0], burst)
        ce, ca = [], []
        for s in range(3):
            ce.append(corr(eemd(x, T, n_ensemble=100, seed=s).imfs[0], burst))
            ca.append(corr(ceemdan(x, T, n_ensemble=100, seed=s).imfs[0], burst))
        rows.append((a, c_emd, np.mean(ce), np.mean(ca)))
        print(f"[Ex2] a={a}: EMD {c_emd:.3f}, EEMD {np.mean(ce):.3f} (seed spread {np.ptp(ce):.3f}), "
              f"CEEMDAN {np.mean(ca):.3f} (seed spread {np.ptp(ca):.3f})")
    print(f"[Ex2] std of noise 0.2*std(x) = {0.2 * np.std(X):.3f}")
    # linear interpolation of the 0.8 crossing for EEMD between a=0.4 and a=0.3
    (a1, _, e1, _), (a2, _, e2, _) = rows[1], rows[2]
    print(f"[Ex2] EEMD crosses 0.8 at a = {a1 + (0.8 - e1) * (a2 - a1) / (e2 - e1):.3f} (linear interpolation)")


def ex3():
    s2x = None
    for seed in range(6):
        w = 0.2 * np.std(X) * np.random.default_rng(seed).standard_normal(N)
        p = emd(X + w, t=T, max_imfs=9)
        m = emd(X - w, t=T, max_imfs=9)
        tot = p.imfs.sum(0) + p.residue + m.imfs.sum(0) + m.residue
        k = min(5, p.imfs.shape[0], m.imfs.shape[0])
        ratios = [rms(m.imfs[i] + p.imfs[i]) / rms(p.imfs[i]) for i in range(k)]
        print(f"[Ex3] seed {seed}: x+w {p.imfs.shape[0]} IMFs, x-w {m.imfs.shape[0]} IMFs; "
              f"rms(sum - 2x) = {rms(tot - 2 * X):.1e}; ratios k=1..{k}: {np.round(ratios, 2)}")
    # odd symmetry: IMFs of -(x+w) are exactly the negatives of those of x+w
    w = 0.2 * np.std(X) * np.random.default_rng(0).standard_normal(N)
    a = emd(X + w, t=T, max_imfs=9).imfs
    b = emd(-(X + w), t=T, max_imfs=9).imfs
    print(f"[Ex3] odd symmetry: IMF count {a.shape[0]} / {b.shape[0]}, max |IMFs(-y) + IMFs(y)| = {np.max(np.abs(a + b)):.1e}")


def ex4():
    r = ceemdan(X, T, n_ensemble=20, seed=5)
    print(f"[Ex4] full run: {r.imfs.shape[0]} modes, rms(x - sum d - r) = {rms(X - r.imfs.sum(0) - r.residue):.1e}")
    for K in (1, 2, 3):
        rk = ceemdan(X, T, n_ensemble=20, seed=5, max_imfs=K)
        print(f"[Ex4] K={K}: max |modes - full run| = {np.max(np.abs(rk.imfs - r.imfs[:K])):.1e}, "
              f"rms(x - sum_(k<=K) d_k - r_K) = {rms(X - rk.imfs.sum(0) - rk.residue):.1e}")


def ex5():
    seed = 2
    c = ceemdan(X, T, n_ensemble=1, seed=seed)
    # rebuild v: first mode of the first noise draw, rescaled to std 0.2 std(x)
    k_max = int(np.floor(np.log2(N))) - 1
    w = np.random.default_rng(seed).standard_normal(N)
    e1 = emd(w, t=T, max_imfs=k_max + 1).imfs[0]
    v = 0.2 * np.std(X) / np.std(e1) * e1
    p = emd(X + v, t=T, max_imfs=9)
    print(f"[Ex5] rms(ceemdan IMF1 - (emd(x+v) IMF1 - v)) = {rms(c.imfs[0] - (p.imfs[0] - v)):.1e}; "
          f"rms(emd(x+v) IMF1 - d_1) = {rms(p.imfs[0] - c.imfs[0]):.3f}")
    print(f"[Ex5] n IMFs: ceemdan {c.imfs.shape[0]}, emd(x+v) {p.imfs.shape[0]}")
    print(f"[Ex5] recon rms error: ceemdan {recon_err(X, c):.1e}, emd(x+v) {rms(X + v - p.imfs.sum(0) - p.residue):.1e} "
          f"(x - sum - r for emd(x+v): {rms(X - p.imfs.sum(0) - p.residue):.3f})")
    print(f"[Ex5] rms IMF1: ceemdan {rms(c.imfs[0]):.3f}, emd(x+v) {rms(p.imfs[0]):.3f}")
    print(f"[Ex5] corr(IMF1, burst): ceemdan {corr(c.imfs[0], BURST):.3f}, emd(x+v) {corr(p.imfs[0], BURST):.3f}")
    print(f"[Ex5] best corr with slow tone: ceemdan {best(c.imfs, LOW):.3f}, emd(x+v) {best(p.imfs, LOW):.3f}")
    e0 = emd(X, t=T, max_imfs=9)
    print(f"[Ex5] emd(x): corr(IMF1, burst) {corr(e0.imfs[0], BURST):.3f}, best corr slow {best(e0.imfs, LOW):.3f}")
    for s in (0, 1, 2):
        c100 = ceemdan(X, T, n_ensemble=100, seed=s)
        print(f"[Ex5] ceemdan n=100 seed {s}: corr(IMF1, burst) {corr(c100.imfs[0], BURST):.3f}, "
              f"best corr slow {best(c100.imfs, LOW):.3f}")


def ex6():
    r = eemd(X, T, n_ensemble=100, seed=1)
    p = postprocess(r.imfs, T)
    print(f"[Ex6] EEMD seed 1: rows {r.imfs.shape[0]} -> {p.shape[0]}, "
          f"rms(sum after - sum before) = {rms(p.sum(0) - r.imfs.sum(0)):.1e}")
    rows = np.random.default_rng(6).standard_normal((4, N))
    q = postprocess(rows, T)
    print(f"[Ex6] 4 rows of white noise: rows {rows.shape[0]} -> {q.shape[0]}, "
          f"rms(sum after - sum before) = {rms(q.sum(0) - rows.sum(0)):.1e}")


def ex7():
    tone = np.cos(2 * np.pi * 1.0 * T)
    pt = postprocess(tone[None, :], T)
    print(f"[Ex7] tone: rows {pt.shape[0]}, rms(row 1 - tone) = {rms(pt[0] - tone):.1e}, rms(row 2) = {rms(pt[1]):.1e}")
    r = eemd(X, T, n_ensemble=100, seed=1)
    p1 = postprocess(r.imfs, T)
    p2 = postprocess(p1, T)
    print(f"[Ex7] EEMD seed 1, post-processed twice: rows {r.imfs.shape[0]} -> {p1.shape[0]} -> {p2.shape[0]}")
    print(f"[Ex7] rms(second - first) by row: {[round(rms(p2[k] - p1[k]), 4) for k in range(p1.shape[0])]}")
    print(f"[Ex7] rms of first pass rows: {[round(rms(c), 3) for c in p1]}")
    print(f"[Ex7] rms(row {p2.shape[0]} of second pass) = {rms(p2[-1]):.1e}")
    c1 = emd(p1[0], t=T)
    print(f"[Ex7] emd(first pass row 1): {c1.imfs.shape[0]} IMFs, rms(first IMF - row 1) = {rms(c1.imfs[0] - p1[0]):.4f}")


if __name__ == "__main__":
    ex6()
    ex7()
    main_text_e2()
    ex1()
    ex3()
    ex4()
    ex5()
    ex2()
