"""Numerical experiments backing docs/why_emd_gives_frequency.md.

Run:  python docs/demo_why_emd.py
Writes figures to docs/figures/ and prints the numbers quoted in the text.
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

from hht import emd, find_extrema, instantaneous_frequency  # noqa: E402
from hht.decomposition import _envelope  # noqa: E402

OUT = ROOT / "docs" / "figures"
OUT.mkdir(parents=True, exist_ok=True)


def inst_freq(x: np.ndarray, fs: float):
    r = instantaneous_frequency(x, fs=fs)
    return r.frequency, r.amplitude


# =============================================================== Exp 1
def exp1_hilbert_needs_imf():
    """Hilbert on a two-tone signal directly vs. after EMD."""
    fs, T = 100.0, 10.0
    t = np.arange(0, T, 1 / fs)
    fast = 1.0 * np.cos(2 * np.pi * 10 * t)
    slow = 2.0 * np.cos(2 * np.pi * 1 * t)
    x = fast + slow

    f_raw, _ = inst_freq(x, fs)
    res = emd(x, t=t)
    f1, _ = inst_freq(res.imfs[0], fs)
    f2, _ = inst_freq(res.imfs[1], fs)
    core = slice(100, -100)  # drop 1 s at each end

    print("== Exp1: two tones, 10 Hz (amp 1) + 1 Hz (amp 2)")
    print(f"   raw x   : IF range [{f_raw[core].min():.1f}, {f_raw[core].max():.1f}] Hz"
          f"  (negative samples: {(f_raw[core] < 0).sum()})")
    print(f"   IMF1    : IF median {np.median(f1[core]):.2f} Hz, "
          f"IQR [{np.percentile(f1[core], 25):.2f}, {np.percentile(f1[core], 75):.2f}]")
    print(f"   IMF2    : IF median {np.median(f2[core]):.2f} Hz, "
          f"IQR [{np.percentile(f2[core], 25):.2f}, {np.percentile(f2[core], 75):.2f}]")
    print(f"   n_imfs={res.imfs.shape[0]}")

    fig, ax = plt.subplots(3, 1, figsize=(9, 8), sharex=True, constrained_layout=True)
    ax[0].plot(t, x, lw=1)
    ax[0].set_ylabel("x(t) = 10 Hz + 1 Hz")
    ax[1].plot(t, f_raw, lw=0.8, label="Hilbert on raw x")
    ax[1].axhline(0, color="k", lw=0.5)
    ax[1].set_ylim(-30, 40)
    ax[1].set_ylabel("inst. freq (Hz)")
    ax[1].legend(loc="upper right")
    ax[2].plot(t, f1, lw=0.8, label="IMF1 -> ~10 Hz")
    ax[2].plot(t, f2, lw=0.8, label="IMF2 -> ~1 Hz")
    ax[2].set_ylim(-2, 14)
    ax[2].set_ylabel("inst. freq (Hz)")
    ax[2].set_xlabel("time (s)")
    ax[2].legend(loc="center right")
    fig.savefig(OUT / "fig1_hilbert_raw_vs_imf.png", dpi=130)
    plt.close(fig)


# =============================================================== Exp 2
def exp2_sifting_steps():
    """Show the local-mean estimate and what repeated sifting does."""
    fs, T = 100.0, 4.0
    t = np.arange(0, T, 1 / fs)
    x = np.cos(2 * np.pi * 8 * t) + 1.5 * np.cos(2 * np.pi * 1 * t)

    h = x.copy()
    snaps = []
    for k in range(1, 8):
        mx, mn = find_extrema(h)
        up, lo = _envelope(t, h, mx), _envelope(t, h, mn)
        mean = 0.5 * (up + lo)
        snaps.append((k, h.copy(), up, lo, mean))
        h = h - mean
    snaps.append((8, h.copy(), None, None, None))

    fig, ax = plt.subplots(4, 1, figsize=(9, 10), sharex=True, constrained_layout=True)
    k, hh, up, lo, mean = snaps[0]
    ax[0].plot(t, hh, "k", lw=1, label="x")
    ax[0].plot(t, up, "r", lw=0.9, label="upper env")
    ax[0].plot(t, lo, "b", lw=0.9, label="lower env")
    ax[0].plot(t, mean, "g", lw=1.5, label="local mean m1")
    ax[0].plot(t, 1.5 * np.cos(2 * np.pi * 1 * t), "g--", lw=0.8, label="true slow (1 Hz)")
    ax[0].legend(ncol=5, fontsize=8, loc="upper center")
    ax[0].set_title("sift #1: envelopes and their mean")
    ax[1].plot(t, snaps[1][1], "k", lw=1)
    ax[1].plot(t, snaps[1][4], "g", lw=1.2, label="mean at sift #2")
    ax[1].legend(loc="upper right", fontsize=8)
    ax[1].set_title("after sift #1 (h1 = x - m1): residual mean still nonzero")
    ax[2].plot(t, snaps[-1][1], "k", lw=1)
    ax[2].set_title("after 7 sifts: riding waves removed, symmetric about 0")
    ax[3].plot(t, np.cos(2 * np.pi * 8 * t), "k", lw=1, label="true fast (8 Hz)")
    ax[3].plot(t, snaps[-1][1], "r--", lw=1, label="sifted h7")
    ax[3].legend(loc="upper right", fontsize=8)
    ax[3].set_xlabel("time (s)")
    fig.savefig(OUT / "fig2_sifting_steps.png", dpi=130)
    plt.close(fig)

    print("== Exp2: mean-envelope magnitude per sift (relative to |h|):")
    for k, hh, up, lo, mean in snaps[:-1]:
        print(f"   sift {k}: sum(mean^2)/sum(h^2) = {np.sum(mean**2) / np.sum(hh**2):.4f}")


# =============================================================== Exp 3
def exp3_dyadic_filter_bank():
    """EMD of white noise: each IMF band-passes ~one octave below the previous."""
    rng = np.random.default_rng(0)
    n, n_real = 4096, 6
    spectra = None
    centres = []
    for _ in range(n_real):
        w = rng.standard_normal(n)
        res = emd(w, sd_threshold=0.05)
        P = np.abs(np.fft.rfft(res.imfs, axis=1)) ** 2
        if spectra is None:
            spectra = np.zeros((7, P.shape[1]))
        for i in range(min(7, P.shape[0])):
            spectra[i] += P[i]
        # mean frequency from zero-crossing-free definition: spectral centroid
        f = np.fft.rfftfreq(n)
        centres.append([float(np.sum(f * p) / np.sum(p)) for p in P[:7]])
    f = np.fft.rfftfreq(n)
    centres = np.mean(np.array([c + [np.nan] * (7 - len(c)) for c in centres]), axis=0)

    fig, ax = plt.subplots(figsize=(8, 5), constrained_layout=True)
    k = 8
    for i in range(7):
        s = np.convolve(spectra[i], np.ones(k) / k, mode="same")
        ax.loglog(f[1:], s[1:] + 1e-12, lw=1, label=f"IMF{i + 1}")
    ax.set_ylim(1e2, None)
    ax.set_xlabel("frequency (cycles/sample)")
    ax.set_ylabel("power (smoothed)")
    ax.set_title("EMD of white noise = dyadic filter bank")
    ax.legend(ncol=2, fontsize=8)
    fig.savefig(OUT / "fig3_dyadic_filterbank.png", dpi=130)
    plt.close(fig)

    print("== Exp3: spectral centroid per IMF (cycles/sample), white noise, mean of 6 runs")
    print("   ", np.round(centres, 4))
    print("    successive ratios:", np.round(centres[1:] / centres[:-1], 2))
    print("    frequency drop per IMF:", np.round(centres[:-1] / centres[1:], 2))


# =============================================================== Exp 4
def exp4_resolution_map():
    """Which (frequency ratio, amplitude ratio) pairs does EMD separate?"""
    n = 800
    t = np.arange(n) / 20.0  # fast tone: 1 cycle per unit time = 20 samples/cycle
    core = slice(int(0.2 * n), int(0.8 * n))
    fs_ratio = np.round(np.linspace(0.30, 0.95, 14), 3)
    a_ratio = np.logspace(-1, 1, 11)
    err = np.zeros((a_ratio.size, fs_ratio.size))
    for j, f in enumerate(fs_ratio):
        for i, a in enumerate(a_ratio):
            fast = np.cos(2 * np.pi * 1.0 * t)
            slow = a * np.cos(2 * np.pi * f * t + 0.7)
            res = emd(fast + slow, t=t)
            e = np.sqrt(np.mean((res.imfs[0][core] - fast[core]) ** 2))
            err[i, j] = e
    # IMF1 - fast = slow - (rest of the decomposition), so one error measures both
    # components; scale it by the RMS of the smaller tone, otherwise an IMF1 equal to
    # the whole signal (error a/sqrt 2) would "pass" for every small slow tone.
    rel = err / (np.minimum(1.0, a_ratio)[:, None] / np.sqrt(2))
    ok = rel < 0.2

    fig, ax = plt.subplots(figsize=(8, 5.5), constrained_layout=True)
    im = ax.pcolormesh(fs_ratio, a_ratio, np.log10(rel), shading="nearest", cmap="viridis_r")
    ax.set_yscale("log")
    ax.contour(fs_ratio, a_ratio, ok.astype(float), levels=[0.5], colors="w", linewidths=1.5)
    ff = np.linspace(fs_ratio[0], fs_ratio[-1], 100)
    ax.plot(ff, 1 / ff, "r--", lw=1, label="a*f = 1")
    ax.plot(ff, 1 / ff**2, "m--", lw=1, label="a*f^2 = 1")
    ax.set_ylim(a_ratio[0], a_ratio[-1])
    ax.set_xlabel("f = f_slow / f_fast")
    ax.set_ylabel("a = amp_slow / amp_fast")
    ax.set_title("log10 RMS error of IMF1 / RMS of smaller tone (white line: 0.2)")
    ax.legend(loc="lower left")
    fig.colorbar(im, ax=ax, label="log10 relative RMS error")
    fig.savefig(OUT / "fig4_resolution_map.png", dpi=130)
    plt.close(fig)

    print("== Exp4: separation success (RMS err < 0.2 x RMS of smaller tone) by frequency ratio")
    print("   f      :", " ".join(f"{f:5.2f}" for f in fs_ratio))
    for i, a in enumerate(a_ratio):
        print(f"   a={a:5.2f}:", " ".join("  ok " if ok[i, j] else "  -- " for j in range(fs_ratio.size)))


# =============================================================== Exp 5
def exp5_intrawave():
    """Intra-wave frequency modulation: one IF curve vs many Fourier harmonics."""
    fs, T = 200.0, 20.0
    t = np.arange(0, T, 1 / fs)
    f0, eps = 1.0, 0.4
    x = np.cos(2 * np.pi * f0 * t + eps * np.sin(2 * np.pi * f0 * t))
    f_inst, _ = inst_freq(x, fs)
    theory = f0 * (1 + eps * np.cos(2 * np.pi * f0 * t))
    core = slice(400, -400)
    err = np.max(np.abs(f_inst[core] - theory[core]))
    X = np.abs(np.fft.rfft(x * np.hanning(x.size)))
    fr = np.fft.rfftfreq(x.size, 1 / fs)
    n_harm = int(np.sum(X > 0.02 * X.max()))

    print("== Exp5: x = cos(2*pi*t + 0.4 sin(2*pi*t))")
    print(f"   max |IF - theory| = {err:.3f} Hz (theory range {theory.min():.2f}..{theory.max():.2f} Hz)")
    print(f"   Fourier bins above 2% of peak: {n_harm}")

    fig, ax = plt.subplots(2, 1, figsize=(9, 6), constrained_layout=True)
    ax[0].plot(fr, X, lw=1)
    ax[0].set_xlim(0, 6)
    ax[0].set_title("Fourier: a spread of harmonics")
    ax[0].set_xlabel("Hz")
    ax[1].plot(t, f_inst, lw=1, label="Hilbert IF")
    ax[1].plot(t, theory, "r--", lw=1, label="theory 1 + 0.4 cos(2 pi t)")
    ax[1].set_xlim(2, 8)
    ax[1].set_ylim(0, 2)
    ax[1].set_xlabel("time (s)")
    ax[1].set_ylabel("Hz")
    ax[1].set_title("Hilbert: one smooth IF curve, frequency swings within each cycle")
    ax[1].legend()
    fig.savefig(OUT / "fig5_intrawave.png", dpi=130)
    plt.close(fig)


# =============================================================== Exp 6
def exp6_chirp():
    """A drifting tone (like mHz QPO) in noise: IF tracks the drift."""
    rng = np.random.default_rng(1)
    fs, T = 1.0, 2000.0  # 1 sample/s, 2000 s
    t = np.arange(0, T, 1 / fs)
    f_true = 0.008 + 0.0015 * np.sin(2 * np.pi * t / T)  # 6.5-9.5 mHz
    phase = 2 * np.pi * np.cumsum(f_true) / fs
    x = np.cos(phase) + 0.5 * rng.standard_normal(t.size)
    res = emd(x, t=t)
    # choose IMF whose mean IF is nearest 8 mHz
    best, best_d = 0, 1e9
    for k in range(res.imfs.shape[0]):
        fk, _ = inst_freq(res.imfs[k], fs)
        d = abs(np.median(fk[200:-200]) - 0.008)
        if d < best_d:
            best, best_d = k, d
    f_imf, amp = inst_freq(res.imfs[best], fs)
    core = slice(200, -200)
    corr = np.corrcoef(f_imf[core], f_true[core])[0, 1]
    print("== Exp6: drifting 8 mHz tone + noise (SNR amp 1 : 0.5), 1 Hz sampling")
    print(f"   n_imfs={res.imfs.shape[0]}, chosen IMF{best + 1}, corr(IF, true f)={corr:.2f}")
    print(f"   IMF1..: median IF (mHz) = "
          + ", ".join(f"{1e3 * np.median(inst_freq(m, fs)[0][core]):.1f}" for m in res.imfs[:8]))

    fig, ax = plt.subplots(2, 1, figsize=(9, 6), sharex=True, constrained_layout=True)
    ax[0].plot(t, x, lw=0.5, color="0.6", label="signal + noise")
    ax[0].plot(t, res.imfs[best], lw=1, label=f"IMF{best + 1}")
    ax[0].legend(loc="upper right")
    ax[1].plot(t, 1e3 * f_true, "r", lw=1.5, label="true f(t)")
    ax[1].plot(t, 1e3 * f_imf, lw=0.8, label="IF of chosen IMF")
    ax[1].set_ylim(0, 16)
    ax[1].set_ylabel("mHz")
    ax[1].set_xlabel("time (s)")
    ax[1].legend()
    fig.savefig(OUT / "fig6_drifting_tone.png", dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    exp1_hilbert_needs_imf()
    exp2_sifting_steps()
    exp3_dyadic_filter_bank()
    exp4_resolution_map()
    exp5_intrawave()
    exp6_chirp()
    print("figures ->", OUT)
