"""Numbers and figure for docs/user_guide.md and docs/user_guide.zh-TW.md.

Run:  python docs/demo_user_guide.py        (about 30 s)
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

from hht import (  # noqa: E402
    EMDResult,
    decompose,
    hilbert_spectrum,
    instantaneous_frequency,
    marginal_spectrum,
)

OUT = ROOT / "docs" / "figures"
OUT.mkdir(parents=True, exist_ok=True)

FS = 100.0
T = np.arange(0, 20, 1 / FS)
LOW = 1.5 * np.cos(2 * np.pi * 0.5 * T)
BURST = np.where((T > 8) & (T < 12), 0.5 * np.cos(2 * np.pi * 12 * T), 0.0)
X = LOW + BURST + 0.05 * np.random.default_rng(0).standard_normal(T.size)

N_ENS = 30
CONFIG = {  # method -> options used throughout
    "emd": {},
    "eemd": {"n_ensemble": N_ENS, "seed": 1},
    "ceemd": {"n_ensemble": N_ENS // 2, "seed": 1},  # every draw is used twice
    "ceemdan": {"n_ensemble": N_ENS, "seed": 1},
}
INNER_EMDS = {"emd": 1, "eemd": N_ENS, "ceemd": N_ENS, "ceemdan": N_ENS}  # decompositions averaged


def corr(a, b):
    return 0.0 if np.std(a) == 0 else abs(float(np.corrcoef(a, b)[0, 1]))


def best_index(imfs, ref):
    c = [corr(i, ref) for i in imfs]
    return int(np.argmax(c)), max(c)


def g1_same_data_four_methods():
    print("== G1: the same signal through decompose(method=...), noise-free parts LOW (0.5 Hz) and BURST (12 Hz, 8-12 s)")
    print(f"   {'method':8s} {'result type':15s} {'#IMF':>4s} {'max|sum-x|':>11s} {'corr LOW':>9s} {'corr BURST':>11s} {'burst IMF':>9s} {'rms outside':>11s} {'imfs_std':>9s}")
    out = {}
    for m, kw in CONFIG.items():
        r = decompose(X, T, method=m, **kw)
        recon = float(np.max(np.abs(r.imfs.sum(axis=0) + r.residue - X)))
        # the slow tone may end up in the residue rather than in an IMF
        cl = max(corr(i, LOW) for i in list(r.imfs) + [r.residue])
        kb, cb = best_index(r.imfs, BURST)
        outside = float(np.sqrt(np.mean(r.imfs[kb][np.abs(T - 10) > 3] ** 2)))
        has_std = "-" if isinstance(r, EMDResult) or r.imfs_std is None else "yes"
        print(f"   {m:8s} {type(r).__name__:15s} {r.imfs.shape[0]:4d} {recon:11.1e} {cl:9.3f} {cb:11.3f} {kb + 1:9d} {outside:11.3f} {has_std:>9s}")
        out[m] = r
    return out


def g1b_burst_amplitude(results):
    print("== G1b: amplitude of the burst IMF inside the burst (true amplitude 0.5)")
    print(f"   {'method':8s} {'median amp':>10s} {'energy share kept':>18s} {'share found in IMF 1':>21s}")
    win = (T > 8.5) & (T < 11.5)
    e_true = float(np.sum(BURST[win] ** 2))
    for m, r in results.items():
        k, _ = best_index(r.imfs, BURST)
        amp = float(np.median(instantaneous_frequency(r.imfs[k], FS).amplitude[win]))
        kept = float(np.sum(r.imfs[k][win] ** 2)) / e_true
        in1 = "-" if k == 0 else f"{float(np.sum(r.imfs[0][win] ** 2)) / e_true:.2f}"
        print(f"   {m:8s} {amp:10.2f} {kept:18.2f} {in1:>21s}")


def g2_reproducibility():
    print("== G2: reproducibility (max |difference| of the IMFs between two calls)")
    print(f"   {'method':8s} {'same seed':>10s} {'other seed':>11s}")
    for m, kw in CONFIG.items():
        a = decompose(X, T, method=m, **kw)
        b = decompose(X, T, method=m, **kw)
        k = dict(kw, **({"seed": 2} if "seed" in kw else {}))
        c = decompose(X, T, method=m, **k)
        n = min(a.imfs.shape[0], c.imfs.shape[0])
        same = float(np.max(np.abs(a.imfs - b.imfs)))
        other = float(np.max(np.abs(a.imfs[:n] - c.imfs[:n])))
        print(f"   {m:8s} {same:10.1e} {other:11.2e}")


def g3_cost():
    print(f"== G3: cost (best of 3 runs; machine dependent). The ensemble methods decompose {N_ENS} noisy copies")
    print(f"   {'method':8s} {'decompositions':>15s} {'time (s)':>9s} {'relative to emd':>16s}")
    base = None
    for m, kw in CONFIG.items():
        ts = []
        for _ in range(3):
            t0 = time.perf_counter(); decompose(X, T, method=m, **kw); ts.append(time.perf_counter() - t0)
        base = base or min(ts)
        print(f"   {m:8s} {INNER_EMDS[m]:15d} {min(ts):9.2f} {min(ts) / base:15.0f}x")


def g4_pipeline_and_pitfall(results):
    print("== G4: from decompose to a spectrum, and the pitfall of skipping the decomposition")
    raw = instantaneous_frequency(X, FS).frequency
    print(f"   instantaneous frequency of the RAW signal: min {raw.min():.1f}, max {raw.max():.1f} Hz (meaningless for 2 components)")
    r = results["ceemdan"]
    k, c = best_index(r.imfs, BURST)
    sl = slice(100, -100)
    f = instantaneous_frequency(r.imfs[k], FS).frequency
    mid = (T > 8.5) & (T < 11.5)
    print(f"   ceemdan IMF {k + 1} (corr {c:.3f} with BURST): median frequency inside the burst {np.median(f[mid]):.2f} Hz")
    hs = hilbert_spectrum(r.imfs, FS, n_freq=100, fmax=20.0, trim=100)
    marg = marginal_spectrum(hs)
    top = np.argsort(marg)[::-1][:2]
    peaks = sorted(float(hs.freq[i]) for i in top)
    print(f"   hilbert_spectrum(trim=100): dropped weight {hs.dropped:.3f}; two highest marginal-spectrum bins at {peaks[0]:.1f} and {peaks[1]:.1f} Hz")
    return hs, marg


def figure(results):
    fig, ax = plt.subplots(4, 1, figsize=(9, 7.2), sharex=True)
    for a, (m, r) in zip(ax, results.items()):
        k, c = best_index(r.imfs, BURST)
        a.plot(T, BURST, color="0.75", lw=3, label="true burst")
        a.plot(T, r.imfs[k], "C3", lw=0.9, label=f"IMF {k + 1} of {m}  (corr {c:.2f})")
        a.legend(loc="upper right", fontsize=8)
        a.set_ylabel("amplitude")
    ax[-1].set_xlabel("time (s)")
    ax[0].set_title("The IMF that best matches the 12 Hz burst, per method")
    fig.tight_layout()
    fig.savefig(OUT / "guide_methods.png", dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    res = g1_same_data_four_methods()
    g1b_burst_amplitude(res)
    g2_reproducibility()
    g3_cost()
    g4_pipeline_and_pitfall(res)
    figure(res)
    print(f"figures -> {OUT}")
