"""Numerical experiments for docs/imf.md and docs/imf.zh-TW.md.

Run:  python docs/demo_imf.py
"""

from __future__ import annotations

import pathlib
import sys

import numpy as np

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from hht import analytic_signal, emd, find_extrema, instantaneous_frequency  # noqa: E402
from hht.decomposition import _envelope  # noqa: E402

OUT = ROOT / "docs" / "figures"
OUT.mkdir(parents=True, exist_ok=True)

FS = 100.0


def zero_crossings(x):
    s = np.sign(x)
    s[s == 0] = 1
    return int(np.sum(s[:-1] * s[1:] < 0))


def local_mean_ratio(t, x):
    """max |(upper+lower)/2| in the interior, relative to the max |x| there."""
    mx, mn = find_extrema(x)
    mean = 0.5 * (_envelope(t, x, mx) + _envelope(t, x, mn))
    n = x.size
    core = slice(n // 10, -n // 10)
    return np.max(np.abs(mean[core])) / np.max(np.abs(x[core]))


# =============================================================== E1
def e1_four_signals():
    t = np.arange(0, 8, 1 / FS)
    sigs = {
        "A: pure tone (IMF)": np.cos(2 * np.pi * 3 * t),
        "B: tone + offset 1.5": np.cos(2 * np.pi * 3 * t) + 1.5,
        "C: slow wave + riding wave": np.cos(2 * np.pi * 1 * t) + 0.3 * np.cos(2 * np.pi * 9 * t),
        "D: AM-FM tone (IMF)": (1 + 0.3 * np.cos(2 * np.pi * 0.5 * t))
        * np.cos(2 * np.pi * 3 * t + 2 * np.sin(2 * np.pi * 0.3 * t)),
    }
    print("== E1: four signals against the two IMF conditions")
    print(f"   {'signal':30s} {'#ext':>5s} {'#zc':>5s} {'diff':>5s} {'meanratio':>10s} "
          f"{'IF<0 %':>7s} {'IF min':>8s} {'IF max':>8s}")
    rows = {}
    for name, x in sigs.items():
        mx, mn = find_extrema(x)
        ne, nz = mx.size + mn.size, zero_crossings(x)
        mr = local_mean_ratio(t, x)
        f = instantaneous_frequency(x, FS).frequency
        core = slice(100, -100)
        neg = 100.0 * np.mean(f[core] < 0)
        print(f"   {name:30s} {ne:5d} {nz:5d} {abs(ne - nz):5d} {mr:10.3f} "
              f"{neg:7.1f} {f[core].min():8.2f} {f[core].max():8.2f}")
        rows[name] = (x, f)

    fig, ax = plt.subplots(4, 2, figsize=(12, 9), constrained_layout=True)
    for i, (name, (x, f)) in enumerate(rows.items()):
        mx, mn = find_extrema(x)
        up, lo = _envelope(t, x, mx), _envelope(t, x, mn)
        ax[i, 0].plot(t, x, "k", lw=1)
        ax[i, 0].plot(t, up, "r", lw=0.7)
        ax[i, 0].plot(t, lo, "b", lw=0.7)
        ax[i, 0].plot(t, 0.5 * (up + lo), "g", lw=1.4)
        ax[i, 0].axhline(0, color="0.6", lw=0.5)
        ax[i, 0].set_title(name, fontsize=9)
        ax[i, 1].plot(t, f, lw=0.8)
        ax[i, 1].axhline(0, color="0.6", lw=0.5)
        ax[i, 1].set_ylim(-15, 15)
        ax[i, 1].set_title("Hilbert IF (Hz)", fontsize=9)
    ax[-1, 0].set_xlabel("time (s)")
    ax[-1, 1].set_xlabel("time (s)")
    fig.savefig(OUT / "imf_four_signals.png", dpi=130)
    plt.close(fig)
    return t, rows


# =============================================================== E2
def make_three_components():
    t = np.arange(0, 40, 1 / FS)
    c1 = (1 + 0.3 * np.cos(2 * np.pi * 0.25 * t)) * np.cos(2 * np.pi * 8 * t)
    c2 = 1.5 * np.cos(2 * np.pi * (1.0 * t + 0.02 * t**2))  # 1 -> 2.6 Hz chirp
    trend = 0.05 * t
    return t, c1, c2, trend


def e2_decomposition():
    t, c1, c2, trend = make_three_components()
    x = c1 + c2 + trend
    res = emd(x, t=t)
    K = res.imfs.shape[0]
    print("== E2: x = AM 8 Hz tone + 1->2.6 Hz chirp + linear trend, 40 s at 100 Hz")
    print(f"   {K} IMFs + residue; sifts per IMF: {res.n_sifts}")
    core = slice(400, -400)  # drop 4 s at each end
    tot = np.sum(x[core] ** 2)
    print(f"   {'component':10s} {'#ext':>5s} {'mean period (s)':>16s} {'energy %':>9s}")
    for k in range(K):
        mx, mn = find_extrema(res.imfs[k])
        ne = mx.size + mn.size
        period = (t[-1] - t[0]) / (ne / 2)
        print(f"   IMF{k + 1:<7d} {ne:5d} {period:16.3f} {100 * np.sum(res.imfs[k][core] ** 2) / tot:9.1f}")
    print(f"   {'residue':10s} {'':>5s} {'':>16s} {100 * np.sum(res.residue[core] ** 2) / tot:9.1f}")

    def stats(est, truth, label):
        r = np.corrcoef(est[core], truth[core])[0, 1]
        rms = np.sqrt(np.mean((est[core] - truth[core]) ** 2))
        print(f"   {label:28s} corr = {r:.4f}, RMS error = {rms:.4f} (truth RMS {np.sqrt(np.mean(truth[core]**2)):.3f})")

    stats(res.imfs[0], c1, "IMF1 vs AM 8 Hz component")
    stats(res.imfs[1], c2, "IMF2 vs chirp component")
    stats(res.residue, trend, "residue vs trend")
    if K > 2:
        extra = res.imfs[2:].sum(axis=0)
        print(f"   {'IMF3.. (spurious)':28s} RMS = {np.sqrt(np.mean(extra[core] ** 2)):.4f} "
              f"(max |value| {np.max(np.abs(extra[core])):.4f})")

    # orthogonality
    G = res.imfs[:, core] @ res.imfs[:, core].T
    d = np.sqrt(np.diag(G))
    C = G / np.outer(d, d)
    off = np.max(np.abs(C - np.eye(K))) if K > 1 else 0.0
    print(f"   max |normalised inner product| between different IMFs = {off:.3f}")
    rec = np.max(np.abs(res.imfs.sum(axis=0) + res.residue - x))
    print(f"   reconstruction error = {rec:.2e}")

    fig, ax = plt.subplots(4, 1, figsize=(10, 9), sharex=True, constrained_layout=True)
    ax[0].plot(t, x, "k", lw=0.7)
    ax[0].set_ylabel("x")
    ax[1].plot(t, c1, color="0.7", lw=2, label="true component")
    ax[1].plot(t, res.imfs[0], "r", lw=0.7, label="IMF1")
    ax[1].legend(loc="upper right", fontsize=8)
    ax[2].plot(t, c2, color="0.7", lw=2, label="true chirp")
    ax[2].plot(t, res.imfs[1], "r", lw=0.8, label="IMF2")
    ax[2].legend(loc="upper right", fontsize=8)
    ax[3].plot(t, trend, color="0.7", lw=3, label="true trend")
    ax[3].plot(t, res.residue, "r", lw=0.8, label="residue")
    ax[3].legend(loc="upper left", fontsize=8)
    ax[3].set_xlabel("time (s)")
    for a in ax[1:3]:
        a.set_xlim(8, 28)
    fig.savefig(OUT / "imf_decomposition.png", dpi=130)
    plt.close(fig)
    return t, c1, c2, res, core


# =============================================================== E3
def e3_complex_plane(rows):
    t = np.arange(0, 8, 1 / FS)
    keys = list(rows.keys())
    picks = [keys[0], keys[1], keys[2]]
    fig, ax = plt.subplots(1, 3, figsize=(13, 4.2), constrained_layout=True)
    print("== E3: winding of z = x + iH[x] around the ORIGIN")
    for a, k in zip(ax, picks):
        x = rows[k][0]
        z = analytic_signal(x)
        core = slice(100, -100)
        a.plot(z.real[core], z.imag[core], lw=0.6)
        a.plot(0, 0, "r+", ms=14, mew=2)
        a.set_aspect("equal")
        a.set_title(k, fontsize=9)
        a.set_xlabel("Re z = x")
        a.set_ylabel("Im z = H[x]")
        ph = np.unwrap(np.angle(z))
        cycles = (ph[core][-1] - ph[core][0]) / (2 * np.pi)
        dur = t[core][-1] - t[core][0]
        print(f"   {k:30s}: net phase advance = {cycles:6.2f} cycles over {dur:.1f} s "
              f"-> mean {cycles / dur:5.2f} Hz")
    fig.savefig(OUT / "imf_complex_plane.png", dpi=130)
    plt.close(fig)


# =============================================================== E4
def e4_if_of_imfs(t, c1, c2, res, core):
    x_raw = c1 + c2 + 0.05 * t
    fr = instantaneous_frequency(x_raw, FS).frequency
    f1 = instantaneous_frequency(res.imfs[0], FS)
    f2 = instantaneous_frequency(res.imfs[1], FS)
    ftrue2 = 1.0 + 0.04 * t
    print("== E4: Hilbert IF of the raw sum vs of the IMFs (interior, drop 4 s each end)")
    print(f"   raw x   : IF range [{fr[core].min():.1f}, {fr[core].max():.1f}] Hz, "
          f"negative in {100 * np.mean(fr[core] < 0):.0f} % of samples")
    print(f"   IMF1    : median IF {np.median(f1.frequency[core]):.3f} Hz (true carrier 8), "
          f"IQR [{np.percentile(f1.frequency[core], 25):.2f}, {np.percentile(f1.frequency[core], 75):.2f}], "
          f"negative {100 * np.mean(f1.frequency[core] < 0):.0f} %")
    e2 = f2.frequency[core] - ftrue2[core]
    print(f"   IMF2    : IF vs true chirp 1+0.04t: RMS error {np.sqrt(np.mean(e2 ** 2)):.3f} Hz, "
          f"max {np.max(np.abs(e2)):.3f} Hz, corr {np.corrcoef(f2.frequency[core], ftrue2[core])[0, 1]:.4f}")
    env_true = 1 + 0.3 * np.cos(2 * np.pi * 0.25 * t)
    ea = f1.amplitude[core] - env_true[core]
    print(f"   IMF1 amplitude vs true envelope 1+0.3cos: RMS error {np.sqrt(np.mean(ea ** 2)):.3f}")

    fig, ax = plt.subplots(3, 1, figsize=(10, 8), sharex=True, constrained_layout=True)
    ax[0].plot(t, fr, lw=0.5)
    ax[0].set_ylim(-60, 60)
    ax[0].set_ylabel("IF of raw x (Hz)")
    ax[1].plot(t, f1.frequency, lw=0.8, label="IMF1")
    ax[1].axhline(8.0, color="r", ls="--", lw=1, label="true 8 Hz")
    ax[1].set_ylim(0, 12)
    ax[1].legend(loc="center right", fontsize=8)
    ax[1].set_ylabel("IF of IMF1 (Hz)")
    ax[2].plot(t, f2.frequency, lw=0.8, label="IMF2")
    ax[2].plot(t, ftrue2, "r--", lw=1, label="true 1 + 0.04 t")
    ax[2].set_ylim(0, 4)
    ax[2].legend(loc="upper left", fontsize=8)
    ax[2].set_ylabel("IF of IMF2 (Hz)")
    ax[2].set_xlabel("time (s)")
    fig.savefig(OUT / "imf_if_result.png", dpi=130)
    plt.close(fig)


# =============================================================== E5
def e5_non_uniqueness():
    t, c1, c2, trend = make_three_components()
    x = c1 + c2 + trend
    core = slice(400, -400)
    print("== E5: how much do the IMFs depend on the stopping threshold?")
    print(f"   {'sd_threshold':>12s} {'#IMF':>5s} {'sifts IMF1':>11s} {'sifts IMF2':>11s} "
          f"{'corr IMF1,c1':>13s} {'corr IMF2,c2':>13s}")
    for sd in [0.5, 0.2, 0.05, 0.005]:
        res = emd(x, t=t, sd_threshold=sd)
        print(f"   {sd:12.3f} {res.imfs.shape[0]:5d} {res.n_sifts[0]:11d} {res.n_sifts[1]:11d} "
              f"{np.corrcoef(res.imfs[0][core], c1[core])[0, 1]:13.4f} "
              f"{np.corrcoef(res.imfs[1][core], c2[core])[0, 1]:13.4f}")


# =============================================================== E6
def e6_closer_scales():
    t, c1, _, _ = make_three_components()
    core = slice(400, -400)
    print("== E6: move the chirp's upper end toward the 8 Hz tone")
    for top in [2.6, 4.0, 5.0, 6.0]:
        rate = (top - 1.0) / 40 / 2
        c2 = 1.5 * np.cos(2 * np.pi * (1.0 * t + rate * t**2))
        res = emd(c1 + c2 + 0.05 * t, t=t)
        print(f"   chirp 1->{top}: {res.imfs.shape[0]} IMFs, "
              f"corr(IMF1,c1)={np.corrcoef(res.imfs[0][core], c1[core])[0, 1]:.3f}, "
              f"corr(IMF2,c2)={np.corrcoef(res.imfs[1][core], c2[core])[0, 1]:.3f}")


if __name__ == "__main__":
    t, rows = e1_four_signals()
    t2, c1, c2, res, core = e2_decomposition()
    e3_complex_plane(rows)
    e4_if_of_imfs(t2, c1, c2, res, core)
    e5_non_uniqueness()
    e6_closer_scales()
    print("figures ->", OUT)
