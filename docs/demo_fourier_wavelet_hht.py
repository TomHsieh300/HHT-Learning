"""Figures and experiments for docs/fourier_wavelet_hht.md and its zh-TW translation.

Run:  python docs/demo_fourier_wavelet_hht.py     (about half a minute)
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
sys.path.insert(0, str(ROOT / "docs"))

from _tfr import cwt, ridge, stft  # noqa: E402
from demo_nonlinear_nonstationary import (  # noqa: E402
    FS, T, linear_nonstationary, nonlinear_nonstationary, nonlinear_stationary, true_frequency_nonlinear,
)
from hht import ceemdan, eemd, emd, hilbert_spectrum, instantaneous_frequency  # noqa: E402

OUT = ROOT / "docs" / "figures"
OUT.mkdir(parents=True, exist_ok=True)
FREQS = np.geomspace(0.3, 10.0, 300)
INTERIOR = (T > 5) & (T < 15)


def rms(v):
    return float(np.sqrt(np.mean(np.asarray(v) ** 2)))


def main_imf(x, t=T):
    """The IMF of x with the most energy (for a record with one oscillation of interest)."""
    imfs = emd(x, t=t).imfs
    return imfs[int(np.argmax([np.sum(i**2) for i in imfs]))]


def ridge_errors(x, exact, windows=(0.5, 2.0, 4.0)):
    """Root-mean-square error (Hz) of the frequency ridge of each method, 5 s to 15 s.

    Keys: 'STFT <w> s', 'wavelet', 'HHT'. `exact` is the exact frequency on the grid T.
    """
    out = {}
    for w in windows:
        f, t, s = stft(x, FS, w, hop_s=0.02)
        m = (t > 5) & (t < 15)
        out[f"STFT {w:g} s"] = rms(ridge(f, s)[m] - np.interp(t[m], T, exact))
    out["wavelet"] = rms((ridge(FREQS, cwt(x, FS, FREQS)) - exact)[INTERIOR])
    out["HHT"] = rms((instantaneous_frequency(main_imf(x), FS).frequency - exact)[INTERIOR])
    return out


def exact_frequencies():
    return {
        "B": 1 + 0.2 * T,
        "C": true_frequency_nonlinear(T),
        "D": true_frequency_nonlinear(T, drift=0.1),
    }


def jump_signal():
    """A tone that changes from 1 Hz to 3 Hz at t = 10 s (continuous phase), and its exact frequency."""
    phase = np.where(T < 10, 2 * np.pi * T, 2 * np.pi * 10 + 2 * np.pi * 3 * (T - 10))
    return np.cos(phase), np.where(T < 10, 1.0, 3.0)


def jump_errors(a=8.0, b=12.0):
    x, exact = jump_signal()
    m = (T > a) & (T < b)
    out = {}
    for w in (0.5, 1.0, 2.0, 4.0):
        f, t, s = stft(x, FS, w, hop_s=0.02)
        mm = (t > a) & (t < b)
        out[f"STFT {w:g} s"] = rms(ridge(f, s)[mm] - np.interp(t[mm], T, exact))
    out["wavelet"] = rms((ridge(FREQS, cwt(x, FS, FREQS)) - exact)[m])
    out["HHT"] = rms((instantaneous_frequency(main_imf(x), FS).frequency - exact)[m])
    return out


def _most_energetic(imfs):
    return imfs[int(np.argmax([np.sum(i**2) for i in imfs]))]


def _closest_to(imfs, reference):
    """The IMF most correlated with a reference: it needs the noise-free signal, so it is a best case."""
    return imfs[int(np.argmax([abs(np.dot(i, reference)) / np.sqrt(np.sum(i**2) + 1e-30) for i in imfs]))]


def noise_errors(sd, trials=10, eemd_trials=5, seed=0):
    """Ridge error (Hz) of each method on chirp B plus white noise of standard deviation sd.

    Returns {method: (median over trials of the rms error, median over trials of the median |error|)}.
    The single IMF used by HHT is the most energetic one; 'HHT (EMD, best IMF)' picks the IMF closest
    to the noise-free chirp, which is possible only in a test. EEMD and CEEMDAN use 50 members, noise_std 0.2.
    """
    rng = np.random.default_rng(seed)
    exact = 1 + 0.2 * T
    clean = linear_nonstationary()
    acc = {}

    def add(name, f):
        e = (f - exact)[INTERIOR]
        acc.setdefault(name, []).append((rms(e), float(np.median(np.abs(e)))))

    for k in range(trials):
        x = clean + sd * rng.standard_normal(len(T))
        f, t, s = stft(x, FS, 4.0, hop_s=0.02)
        add("STFT 4 s", np.interp(T, t, ridge(f, s)))
        add("wavelet", ridge(FREQS, cwt(x, FS, FREQS)))
        imfs = emd(x, t=T).imfs
        add("HHT (EMD)", instantaneous_frequency(_most_energetic(imfs), FS).frequency)
        add("HHT (EMD, best IMF)", instantaneous_frequency(_closest_to(imfs, clean), FS).frequency)
        if k < eemd_trials:
            imfs = eemd(x, t=T, n_ensemble=50, noise_std=0.2, seed=k).imfs
            add("HHT (EEMD)", instantaneous_frequency(_most_energetic(imfs), FS).frequency)
            imfs = ceemdan(x, t=T, n_ensemble=50, noise_std=0.2, seed=k).imfs
            add("HHT (CEEMDAN)", instantaneous_frequency(_most_energetic(imfs), FS).frequency)
    return {name: (float(np.median([a for a, _ in v])), float(np.median([b for _, b in v]))) for name, v in acc.items()}


def close_tone_errors(r, duration=60.0, seed=0):
    """Two equal tones (1 Hz and r Hz): per method, the rms difference from the 1 Hz tone of IMF 1 and of the best IMF.

    The best IMF is the one closest to the true tone, which is possible only in a test.
    Returns {method: (IMF 1, best IMF)}.
    """
    t = np.arange(0, duration, 1 / FS)
    x1, x2 = np.cos(2 * np.pi * t), np.cos(2 * np.pi * r * t)
    out = {}
    for name, f in (("EMD", emd), ("EEMD", eemd), ("CEEMDAN", ceemdan)):
        kw = {} if name == "EMD" else {"n_ensemble": 50, "noise_std": 0.2, "seed": seed}
        errors = [rms((imf - x1)[1000:-1000]) for imf in f(x1 + x2, t=t, **kw).imfs]
        out[name] = (errors[0], min(errors))
    return out


def crossing_chirps():
    """Two unit chirps whose frequencies cross at 12.5 s, at 3 Hz (0.5 + 0.2 t rising, 5.5 - 0.2 t falling)."""
    # returns (chirp 1, chirp 2, exact frequency 1, exact frequency 2)
    x1 = np.cos(2 * np.pi * (0.5 * T + 0.1 * T**2))
    x2 = np.cos(2 * np.pi * (5.5 * T - 0.1 * T**2))
    return x1, x2, 0.5 + 0.2 * T, 5.5 - 0.2 * T


def crossing_summary():
    """What EMD does with crossing chirps: per IMF, its energy and which exact track its frequency follows."""
    x1, x2, f1, f2 = crossing_chirps()
    imfs = emd(x1 + x2, t=T).imfs[:2]
    before, after = (T > 3) & (T < 10), (T > 15) & (T < 18)
    out = []
    for imf in imfs:
        f = instantaneous_frequency(imf, FS).frequency
        near1 = np.abs(f - f1) < np.abs(f - f2)
        out.append((float(np.sum(imf[500:-500] ** 2)), float(np.mean(near1[before])), float(np.mean(near1[after]))))
    return out


def fig_three_methods():
    rows = (("B: linear, non-stationary", linear_nonstationary()), ("C: non-linear, stationary", nonlinear_stationary()),
            ("D: non-linear, non-stationary", nonlinear_nonstationary()))
    fig, ax = plt.subplots(3, 3, figsize=(13, 9))
    for r, (name, x) in enumerate(rows):
        f, t, s = stft(x, FS, 2.0, hop_s=0.02)
        ax[r, 0].pcolormesh(t, f, s, shading="auto")
        ax[r, 0].set_ylim(0, 8)
        ax[r, 0].set_ylabel(f"{name}\nfrequency (Hz)", fontsize=9)
        ax[r, 1].pcolormesh(T, FREQS, cwt(x, FS, FREQS), shading="auto")
        ax[r, 1].set_ylim(0.3, 8)
        ax[r, 1].set_yscale("log")
        hs = hilbert_spectrum(emd(x, t=T).imfs, FS, n_freq=160, fmax=8.0, n_time=400, trim=300)
        ax[r, 2].pcolormesh(hs.time, hs.freq, hs.spectrum, shading="auto")
        ax[r, 2].set_ylim(0, 8)
    for c, title in enumerate(("STFT (Fourier), 2 s window", "wavelet (Morlet)", "Hilbert spectrum (EMD + Hilbert)")):
        ax[0, c].set_title(title, fontsize=10)
        ax[2, c].set_xlabel("t (s)")
    fig.tight_layout()
    fig.savefig(OUT / "compare_three_methods.png", dpi=110)
    plt.close(fig)


def fig_ridges():
    exact = true_frequency_nonlinear(T, drift=0.1)
    x = nonlinear_nonstationary()
    f, t, s = stft(x, FS, 2.0, hop_s=0.02)
    fig, ax = plt.subplots(figsize=(10, 3.6))
    ax.plot(T, exact, "k", lw=1.2, label="exact")
    ax.plot(t, ridge(f, s), lw=0.9, label="STFT ridge, 2 s")
    ax.plot(T, ridge(FREQS, cwt(x, FS, FREQS)), lw=0.9, label="wavelet ridge")
    ax.plot(T, instantaneous_frequency(main_imf(x), FS).frequency, lw=0.9, label="HHT instantaneous frequency")
    ax.set_xlim(5, 15)
    ax.set_ylim(0, 6)
    ax.set_xlabel("t (s)")
    ax.set_ylabel("frequency (Hz)")
    ax.legend(fontsize=8, ncol=4, loc="upper left")
    fig.tight_layout()
    fig.savefig(OUT / "compare_ridges.png", dpi=110)
    plt.close(fig)


def fig_crossing():
    x1, x2, _, _ = crossing_chirps()
    x = x1 + x2
    fig, ax = plt.subplots(1, 3, figsize=(14, 3.6))
    f, t, s = stft(x, FS, 1.0, hop_s=0.02)
    ax[0].pcolormesh(t, f, s, shading="auto")
    ax[0].set_ylim(0, 8)
    ax[0].set_title("STFT, 1 s window", fontsize=10)
    ax[1].pcolormesh(T, FREQS, cwt(x, FS, FREQS), shading="auto")
    ax[1].set_yscale("log")
    ax[1].set_ylim(0.3, 8)
    ax[1].set_title("wavelet", fontsize=10)
    for j, imf in enumerate(emd(x, t=T).imfs[:2], start=1):
        ax[2].plot(T, instantaneous_frequency(imf, FS).frequency, lw=0.8, label=f"IMF {j}")
    ax[2].plot(T, 0.5 + 0.2 * T, "k--", lw=0.8, label="exact chirps")
    ax[2].plot(T, 5.5 - 0.2 * T, "k--", lw=0.8)
    ax[2].set_ylim(0, 8)
    ax[2].legend(fontsize=8)
    ax[2].set_title("HHT: instantaneous frequency of IMF 1, 2", fontsize=10)
    for a in ax:
        a.set_xlabel("t (s)")
    ax[0].set_ylabel("frequency (Hz)")
    fig.tight_layout()
    fig.savefig(OUT / "compare_crossing.png", dpi=110)
    plt.close(fig)


def main():
    fig_three_methods()
    fig_ridges()
    fig_crossing()
    print("figures written to", OUT)

if __name__ == "__main__":
    main()
