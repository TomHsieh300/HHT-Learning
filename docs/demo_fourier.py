"""Figures and experiments for docs/fourier_analysis.md and its zh-TW translation.

Run:  python docs/demo_fourier.py
"""

from __future__ import annotations

import pathlib
import sys

import numpy as np

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "docs"))

from _tfr import stft  # noqa: E402

OUT = ROOT / "docs" / "figures"
OUT.mkdir(parents=True, exist_ok=True)
FS = 100.0


def square_partial_sum(t, n_harmonics, f0=1.0):
    """Sum of the first n_harmonics odd harmonics of the unit square wave: (4/pi) sum sin(k w t)/k."""
    total = np.zeros_like(t)
    for k in range(1, n_harmonics + 1, 2):
        total += np.sin(2 * np.pi * k * f0 * t) / k
    return 4 / np.pi * total


def gibbs_overshoot(n_harmonics):
    """Maximum of the partial sum above the square wave's level 1."""
    t = np.linspace(0, 0.5, 200001)
    return float(np.max(square_partial_sum(t, n_harmonics)) - 1.0)


def amplitude(x, window=None, fs=FS, pad=1):
    """Amplitude spectrum 2|X|/sum(w) of x with an optional window; returns (freq, amplitude)."""
    n = len(x)
    w = np.ones(n) if window is None else window
    return np.fft.rfftfreq(n * pad, 1 / fs), 2 * np.abs(np.fft.rfft(x * w, n * pad)) / np.sum(w)


def tone(f, seconds, fs=FS, amp=1.0):
    t = np.arange(int(round(seconds * fs))) / fs
    return t, amp * np.cos(2 * np.pi * f * t)


def peak_amplitude(f_tone, window_name, seconds=4.0):
    """Largest amplitude-spectrum value of a unit tone (no zero padding)."""
    _, x = tone(f_tone, seconds)
    w = np.hanning(len(x)) if window_name == "hann" else None
    return float(np.max(amplitude(x, w)[1]))


def far_leakage_db(window_name, f_tone=5.125, f_far=30.0, seconds=4.0):
    """Spectrum level (dB relative to the peak) at f_far for a tone that falls between bins."""
    _, x = tone(f_tone, seconds)
    w = np.hanning(len(x)) if window_name == "hann" else None
    f, a = amplitude(x, w)
    return float(20 * np.log10(a[np.argmin(np.abs(f - f_far))] / a.max()))


def resolved(f1, f2, seconds, window_name="hann", fs=FS):
    """True when the zero-padded spectrum of two equal tones has two separate peaks."""
    t = np.arange(int(round(seconds * fs))) / fs
    x = np.cos(2 * np.pi * f1 * t) + np.cos(2 * np.pi * f2 * t)
    w = np.hanning(len(x)) if window_name == "hann" else None
    f, a = amplitude(x, w, pad=16)
    band = (f > f1 - 1) & (f < f2 + 1)
    s = a[band]
    peaks = [i for i in range(1, len(s) - 1) if s[i] > s[i - 1] and s[i] >= s[i + 1] and s[i] > 0.5 * s.max()]
    return len(peaks) >= 2


def peak_count(f1, f2, seconds, phase, fs=FS, pad=16):
    """Number of local maxima in the zero-padded rectangular-window spectrum of cos(2 pi f1 t) + cos(2 pi f2 t + phase)."""
    t = np.arange(int(round(seconds * fs))) / fs
    x = np.cos(2 * np.pi * f1 * t) + np.cos(2 * np.pi * f2 * t + phase)
    f, a = amplitude(x, None, fs, pad)
    s = a[(f > f1 - 1) & (f < f2 + 1)]
    return sum(1 for i in range(1, len(s) - 1) if s[i] > s[i - 1] and s[i] >= s[i + 1])


def gaussian_uncertainty(sigma=0.3, fs=1000.0, seconds=20.0):
    """Product of the time and angular-frequency standard deviations of |g|^2 and |G|^2 for a Gaussian g."""
    t = (np.arange(int(seconds * fs)) - seconds * fs / 2) / fs
    g = np.exp(-(t**2) / (2 * sigma**2))
    p_t = g**2 / np.sum(g**2)
    st = np.sqrt(np.sum(p_t * t**2))
    G = np.fft.fftshift(np.fft.fft(g))
    om = 2 * np.pi * np.fft.fftshift(np.fft.fftfreq(len(g), 1 / fs))
    p_w = np.abs(G) ** 2 / np.sum(np.abs(G) ** 2)
    sw = np.sqrt(np.sum(p_w * om**2))
    return float(st * sw)


def hann_uncertainty(width=1.0, fs=1000.0, seconds=40.0):
    """The same product for a Hann window of the given width (seconds)."""
    t = (np.arange(int(seconds * fs)) - seconds * fs / 2) / fs
    g = np.where(np.abs(t) < width / 2, 0.5 * (1 + np.cos(2 * np.pi * t / width)), 0.0)
    p_t = g**2 / np.sum(g**2)
    st = np.sqrt(np.sum(p_t * t**2))
    G = np.fft.fftshift(np.fft.fft(g))
    om = 2 * np.pi * np.fft.fftshift(np.fft.fftfreq(len(g), 1 / fs))
    p_w = np.abs(G) ** 2 / np.sum(np.abs(G) ** 2)
    sw = np.sqrt(np.sum(p_w * om**2))
    return float(st * sw)


def aliased_frequency(f, fs):
    """Frequency (0 to fs/2) at which a tone of frequency f appears when sampled at fs."""
    r = f % fs
    return min(r, fs - r)


def fig_series():
    t = np.linspace(-1, 1, 4001)
    fig, ax = plt.subplots(1, 4, figsize=(13, 2.8), sharey=True)
    for a, k in zip(ax, (1, 3, 9, 49)):
        a.plot(t, np.sign(np.sin(2 * np.pi * t)), "k", lw=0.5)
        a.plot(t, square_partial_sum(t, k), lw=0.9)
        a.set_title(f"harmonics up to {k}", fontsize=10)
        a.set_xlabel("t")
    fig.tight_layout()
    fig.savefig(OUT / "fourier_series.png", dpi=110)
    plt.close(fig)


def fig_leakage():
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.2), sharey=True)
    for a, f0, title in ((ax[0], 5.0, "tone on a bin (5.000 Hz)"), (ax[1], 5.125, "tone between two bins (5.125 Hz)")):
        _, x = tone(f0, 4.0)
        for name, w in (("rectangular", None), ("Hann", np.hanning(len(x)))):
            f, s = amplitude(x, w)
            a.semilogy(f, s + 1e-9, label=name, lw=0.9)
        a.set_xlim(0, 20)
        a.set_ylim(1e-5, 2)
        a.set_title(title, fontsize=10)
        a.set_xlabel("frequency (Hz)")
    ax[0].set_ylabel("amplitude")
    ax[0].legend()
    fig.tight_layout()
    fig.savefig(OUT / "fourier_leakage.png", dpi=110)
    plt.close(fig)


def fig_resolution():
    fig, ax = plt.subplots(1, 3, figsize=(12, 3), sharey=True)
    for a, secs in zip(ax, (1.0, 2.0, 8.0)):
        t = np.arange(int(secs * FS)) / FS
        x = np.cos(2 * np.pi * 5.0 * t) + np.cos(2 * np.pi * 5.4 * t)
        f, s = amplitude(x, np.hanning(len(x)), pad=16)
        a.plot(f, s)
        a.set_xlim(3, 8)
        a.set_title(f"{secs:g} s of data", fontsize=10)
        a.set_xlabel("frequency (Hz)")
    fig.tight_layout()
    fig.savefig(OUT / "fourier_resolution.png", dpi=110)
    plt.close(fig)


def fig_stft_tradeoff():
    t = np.arange(0, 20, 1 / FS)
    x = np.cos(2 * np.pi * (1.0 * t + 0.1 * t**2)) + 0.8 * np.cos(2 * np.pi * 6.0 * t) * ((t > 9.9) & (t < 10.1))
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.4), sharey=True)
    for a, w in zip(ax, (0.25, 1.0, 4.0)):
        f, tt, s = stft(x, FS, w, hop_s=0.02)
        a.pcolormesh(tt, f, s, shading="auto", cmap="viridis")
        a.set_ylim(0, 10)
        a.set_title(f"Hann window {w:g} s", fontsize=10)
        a.set_xlabel("t (s)")
    ax[0].set_ylabel("frequency (Hz)")
    fig.tight_layout()
    fig.savefig(OUT / "fourier_stft_tradeoff.png", dpi=110)
    plt.close(fig)


def main():
    fig_series()
    fig_leakage()
    fig_resolution()
    fig_stft_tradeoff()
    print("figures written to", OUT)

if __name__ == "__main__":
    main()
