"""Numerical experiments for docs/ensemble_emd.md and docs/ensemble_emd.zh-TW.md.

Run:  python docs/demo_ensemble.py        (about a minute)
"""

from __future__ import annotations

import pathlib
import sys
import time

import numpy as np

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

sys.path.insert(0, str(ROOT / "docs"))

from _realtime import postprocess  # noqa: E402
from hht import ceemdan, eemd, emd, find_extrema, hilbert_spectrum, marginal_spectrum  # noqa: E402

OUT = ROOT / "docs" / "figures"
OUT.mkdir(parents=True, exist_ok=True)
FS = 100.0
T = np.arange(0, 20, 1 / FS)
LOW = 1.5 * np.cos(2 * np.pi * 0.5 * T)
BURST = np.where((T > 8) & (T < 12), 0.5 * np.cos(2 * np.pi * 12 * T), 0.0)
X = LOW + BURST


def corr(a, b):
    return 0.0 if np.std(a) == 0 else float(np.corrcoef(a, b)[0, 1])


def best(imfs, ref):
    return max(corr(i, ref) for i in imfs)


def methods(x, t, n, seed):
    return {
        "EMD": lambda: emd(x, t=t, max_imfs=9),
        "EEMD": lambda: eemd(x, t, n_ensemble=n, seed=seed),
        "CEEMD": lambda: eemd(x, t, n_ensemble=n // 2, complementary=True, seed=seed),
        "CEEMDAN": lambda: ceemdan(x, t, n_ensemble=n, seed=seed),
    }


def recon_err(x, r):
    res = r.residue
    return float(np.sqrt(np.mean((x - r.imfs.sum(0) - res) ** 2)))


# ------------------------------------------------------------------ E1
def e1_mode_mixing():
    print("== E1: slow 0.5 Hz tone (amp 1.5) + intermittent 12 Hz burst (amp 0.5, t in 8..12 s)")
    print(f"   {'method':8s} {'#IMF':>5s} {'corr IMF1~burst':>16s} {'best corr ~slow':>16s} {'recon rms err':>14s} {'time (s)':>9s}")
    store = {}
    for name, fn in methods(X, T, 100, 1).items():
        t0 = time.time(); r = fn(); dt = time.time() - t0
        n = r.imfs.shape[0]
        print(f"   {name:8s} {n:5d} {corr(r.imfs[0], BURST):16.3f} {best(r.imfs, LOW):16.3f} {recon_err(X, r):14.2e} {dt:9.1f}")
        store[name] = r
    fig, ax = plt.subplots(5, 1, figsize=(10, 8), sharex=True, constrained_layout=True)
    ax[0].plot(T, X, "k", lw=0.8); ax[0].set_ylabel("signal")
    for a, (name, r) in zip(ax[1:], store.items()):
        a.plot(T, BURST, color="0.75", lw=2, label="true burst")
        a.plot(T, r.imfs[0], lw=0.8, label=f"{name} IMF1")
        a.legend(loc="upper left", fontsize=8)
    ax[-1].set_xlabel("time (s)")
    fig.savefig(OUT / "ensemble_mode_mixing.png", dpi=130)
    plt.close(fig)


# ------------------------------------------------------------------ E2
def e2_reconstruction():
    print("== E2: reconstruction error  sqrt(mean((x - sum IMFs - residue)^2))  vs ensemble size")
    pred = lambda n: 0.2 * np.std(X) / np.sqrt(n)
    print(f"   {'n':>5s} {'EEMD':>10s} {'predicted':>10s} {'CEEMD':>10s} {'CEEMDAN':>10s}")
    for n in (10, 40, 160):
        e = eemd(X, T, n_ensemble=n, seed=3)
        c = eemd(X, T, n_ensemble=n // 2, complementary=True, seed=3)
        a = ceemdan(X, T, n_ensemble=n, seed=3)
        print(f"   {n:5d} {recon_err(X, e):10.2e} {pred(n):10.2e} {recon_err(X, c):10.2e} {recon_err(X, a):10.2e}")


# ------------------------------------------------------------------ E3
def e3_noise_amplitude():
    print("== E3: noise amplitude (fraction of std(x)); n=60, EEMD and CEEMDAN")
    print(f"   {'noise':>6s} {'EEMD slow':>10s} {'EEMD burst':>11s} {'EEMD recon':>11s} {'CEEMDAN slow':>13s} {'CEEMDAN burst':>14s}")
    for s in (0.0, 0.05, 0.1, 0.2, 0.4, 1.0):
        e = eemd(X, T, n_ensemble=60, noise_std=s, seed=4)
        a = ceemdan(X, T, n_ensemble=60, noise_std=s, seed=4)
        print(f"   {s:6.2f} {best(e.imfs, LOW):10.3f} {corr(e.imfs[0], BURST):11.3f} {recon_err(X, e):11.2e} "
              f"{best(a.imfs, LOW):13.3f} {corr(a.imfs[0], BURST):14.3f}")


# ------------------------------------------------------------------ E4
def e4_ensemble_size():
    print("== E4: ensemble size vs reproducibility: corr(IMF1, burst) over 6 seeds (mean +- std)")
    print(f"   {'n':>5s} {'EEMD':>16s} {'CEEMDAN':>16s}")
    for n in (5, 20, 80):
        ce, ca = [], []
        for s in range(6):
            ce.append(corr(eemd(X, T, n_ensemble=n, seed=100 + s).imfs[0], BURST))
            ca.append(corr(ceemdan(X, T, n_ensemble=n, seed=100 + s).imfs[0], BURST))
        print(f"   {n:5d} {np.mean(ce):8.3f} +- {np.std(ce):.3f} {np.mean(ca):8.3f} +- {np.std(ca):.3f}")


# ------------------------------------------------------------------ E5
def e5_close_tones():
    t = np.arange(0, 40, 1 / FS)
    a = np.cos(2 * np.pi * 8 * t)
    b = np.cos(2 * np.pi * 6 * t)
    x = a + b
    print("== E5: two equal tones 8 and 6 Hz (ratio 0.75, beyond Rilling-Flandrin's 0.67): can noise assist fix it?")
    for name, fn in methods(x, t, 60, 5).items():
        r = fn()
        print(f"   {name:8s} {r.imfs.shape[0]} IMFs, best corr with 8 Hz {best(r.imfs, a):.3f}, with 6 Hz {best(r.imfs, b):.3f}")


# ------------------------------------------------------------------ E6
def e6_noise_filter_bank():
    rng = np.random.default_rng(11)
    w = rng.standard_normal(4096)
    t = np.arange(w.size, dtype=float)
    print("== E6: white noise (N=4096): mean frequency of each IMF (zero-crossing rate, cycles/sample)")
    def rates(imfs):
        return [np.sum(np.diff(np.signbit(i).astype(int)) != 0) / 2 / i.size for i in imfs]
    r0 = emd(w, t=t, max_imfs=8)
    r1 = eemd(w, t, n_ensemble=20, seed=12, max_imfs=8)
    f0, f1 = rates(r0.imfs), rates(r1.imfs)
    print("   IMF  EMD rate  ratio  | EEMD rate  ratio")
    for k in range(8):
        q0 = f0[k - 1] / f0[k] if k else float("nan")
        q1 = f1[k - 1] / f1[k] if k else float("nan")
        print(f"   {k + 1:3d}  {f0[k]:8.4f} {q0:6.2f}  | {f1[k]:8.4f} {q1:6.2f}")


# ------------------------------------------------------------------ E7
def e7_noisy_tone_spectrum():
    t = np.arange(0, 40, 1 / FS)
    rng = np.random.default_rng(7)
    tone = np.cos(2 * np.pi * 5 * t)
    print("== E7: 5 Hz tone + white noise: weight of the Hilbert marginal within 5±0.5 / 5±2 Hz (all IMFs, trim=300)")
    print(f"   {'sigma':>6s} {'EMD':>14s} {'EEMD':>14s} {'CEEMDAN':>14s}")
    for sig in (0.2, 0.5, 1.0):
        x = tone + sig * rng.standard_normal(t.size)
        cells = []
        for name in ("EMD", "EEMD", "CEEMDAN"):
            r = methods(x, t, 40, 8)[name]()
            hs = hilbert_spectrum(r.imfs, FS, n_freq=100, fmax=25.0, trim=300)
            h = marginal_spectrum(hs)
            n1 = h[np.abs(hs.freq - 5) < 0.5].sum() / h.sum()
            n2 = h[np.abs(hs.freq - 5) < 2.0].sum() / h.sum()
            cells.append(f"{n1:.2f} / {n2:.2f}")
        print(f"   {sig:6.1f} " + " ".join(f"{c:>14s}" for c in cells))


# ------------------------------------------------------------------ E8
def imf_gap(h):
    """|#extrema - #zero crossings| of one row (0 or 1 for an IMF)."""
    mx, mn = find_extrema(h)
    return abs(int(mx.size + mn.size) - int(np.sum(h[:-1] * h[1:] < 0)))


def wrong_sign(h):
    """Number of maxima at or below zero plus minima at or above zero (0 for an IMF)."""
    mx, mn = find_extrema(h)
    return int(np.sum(h[mx] <= 0) + np.sum(h[mn] >= 0))


def e8_postprocess():
    print("== E8: post-processing EMD of the E1 ensembles (n = 100 decompositions, seed 1)")
    runs = {k: v() for k, v in methods(X, T, 100, 1).items() if k != "EMD"}
    for name, r in runs.items():
        p = postprocess(r.imfs, T)
        print(f"   {name}: rows {r.imfs.shape[0]} -> {p.shape[0]}, "
              f"rms(sum after - sum before) = {np.sqrt(np.mean((p.sum(0) - r.imfs.sum(0)) ** 2)):.1e}, "
              f"total |#extrema - #zc| {sum(map(imf_gap, r.imfs))} -> {sum(map(imf_gap, p))}, "
              f"wrong-sign extrema {sum(map(wrong_sign, r.imfs))} -> {sum(map(wrong_sign, p))}")
        for k in range(p.shape[0]):
            before = (f"{imf_gap(r.imfs[k]):4d} {wrong_sign(r.imfs[k]):4d} {corr(r.imfs[k], BURST):+7.3f} "
                      f"{corr(r.imfs[k], LOW):+7.3f}") if k < r.imfs.shape[0] else " " * 28
            print(f"     row {k + 1:2d}  before gap/wrong/burst/slow {before}   after {imf_gap(p[k]):4d} "
                  f"{wrong_sign(p[k]):4d} {corr(p[k], BURST):+7.3f} {corr(p[k], LOW):+7.3f}")


if __name__ == "__main__":
    e1_mode_mixing()
    e2_reconstruction()
    e3_noise_amplitude()
    e4_ensemble_size()
    e5_close_tones()
    e6_noise_filter_bank()
    e7_noisy_tone_spectrum()
    e8_postprocess()
    print("figures ->", OUT)
