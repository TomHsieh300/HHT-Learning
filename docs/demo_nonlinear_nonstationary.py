"""Numerical experiments for docs/nonlinear_nonstationary.md and its zh-TW translation.

Run:  python docs/demo_nonlinear_nonstationary.py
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

from hht import emd, instantaneous_frequency  # noqa: E402

OUT = ROOT / "docs" / "figures"
OUT.mkdir(parents=True, exist_ok=True)
FS = 100.0
T = np.arange(0, 20, 1 / FS)
EPS = 0.5  # strength of the wave-shape distortion in the nonlinear examples


def linear_stationary(t=T):
    """Two sinusoids of constant amplitude and frequency (1 Hz and 3.5 Hz)."""
    return np.cos(2 * np.pi * 1.0 * t) + 0.6 * np.cos(2 * np.pi * 3.5 * t)


def linear_nonstationary(t=T):
    """A growing-amplitude chirp whose frequency is 1 + 0.2 t Hz (1 Hz to 5 Hz)."""
    return (1 + 0.05 * t) * np.cos(2 * np.pi * (1.0 * t + 0.1 * t**2))


def nonlinear_stationary(t=T, eps=EPS):
    """cos(theta + eps sin theta): a distorted 1 Hz wave, instantaneous frequency 1 + eps cos(theta)."""
    theta = 2 * np.pi * 1.0 * t
    return np.cos(theta + eps * np.sin(theta))


def nonlinear_nonstationary(t=T, eps=EPS):
    """The same distortion on a carrier whose frequency drifts 1 + 0.1 t Hz (1 Hz to 3 Hz)."""
    theta = 2 * np.pi * (1.0 * t + 0.05 * t**2)
    return np.cos(theta + eps * np.sin(theta))


def true_frequency_nonlinear(t, eps=EPS, drift=0.0):
    """Exact instantaneous frequency (Hz) of the two nonlinear examples; drift = 0 or 0.1 Hz/s."""
    theta = 2 * np.pi * (1.0 * t + drift / 2 * t**2)
    return (1.0 + drift * t) * (1 + eps * np.cos(theta))


def breaks_hilbert():
    """Three records for which the Hilbert transform of the raw record is wrong, with the exact
    frequency of the oscillation they contain: (name, record, exact frequency in Hz)."""
    d = nonlinear_nonstationary()
    return [
        ("E. D + a slow 0.3 Hz oscillation", d + 0.8 * np.cos(2 * np.pi * 0.3 * T), true_frequency_nonlinear(T, drift=0.1)),
        ("F. D on an offset of 1.5", d + 1.5, true_frequency_nonlinear(T, drift=0.1)),
        ("G. C on a trend rising by 1", nonlinear_stationary() + T / 20.0, true_frequency_nonlinear(T)),
    ]


SIGNALS = {
    "A. linear, stationary": linear_stationary,
    "B. linear, non-stationary": linear_nonstationary,
    "C. nonlinear, stationary": nonlinear_stationary,
    "D. nonlinear, non-stationary": nonlinear_nonstationary,
}


def amplitude_spectrum(x, fs=FS):
    n = len(x)
    return np.fft.rfftfreq(n, 1 / fs), 2 * np.abs(np.fft.rfft(x)) / n


def peak_frequency(x, fs=FS, pad=16):
    """Frequency (Hz) of the largest FFT peak of x, with zero padding."""
    n = len(x) * pad
    spec = np.abs(np.fft.rfft(x * np.hanning(len(x)), n))
    return np.fft.rfftfreq(n, 1 / fs)[np.argmax(spec[1:]) + 1]


def window_summary(x, parts=4):
    """(rms, dominant frequency) in each of `parts` equal consecutive windows."""
    return [(float(np.sqrt(np.mean(w**2))), float(peak_frequency(w))) for w in np.array_split(x, parts)]


def harmonic_fractions(x, f0=1.0, fs=FS, k_max=4):
    """Amplitude at k*f0 (k = 1..k_max) relative to the amplitude at f0, from the FFT."""
    f, a = amplitude_spectrum(x, fs)
    amp = [a[np.argmin(np.abs(f - k * f0))] for k in range(1, k_max + 1)]
    return np.array(amp) / amp[0]


def fig_quadrants():
    fig, ax = plt.subplots(4, 2, figsize=(11, 9))
    for row, (name, fn) in enumerate(SIGNALS.items()):
        x = fn()
        ax[row, 0].plot(T, x, lw=0.8)
        ax[row, 0].set_title(name, fontsize=10)
        ax[row, 0].set_xlabel("t (s)")
        f, a = amplitude_spectrum(x)
        ax[row, 1].plot(f, a, lw=0.8)
        ax[row, 1].set_xlim(0, 12)
        ax[row, 1].set_xlabel("frequency (Hz)")
        ax[row, 1].set_title("Fourier amplitude", fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT / "nlns_quadrants.png", dpi=110)
    plt.close(fig)


def fig_time_reversal():
    x = linear_nonstationary()
    y = x[::-1]
    f, ax_ = amplitude_spectrum(x)
    _, ay = amplitude_spectrum(y)
    fig, ax = plt.subplots(1, 3, figsize=(12, 3.2))
    ax[0].plot(T, x, lw=0.7)
    ax[0].set_title("B: frequency rises", fontsize=10)
    ax[1].plot(T, y, lw=0.7, color="C1")
    ax[1].set_title("B reversed in time: frequency falls", fontsize=10)
    ax[2].plot(f, ax_, label="B")
    ax[2].plot(f, ay, "--", label="B reversed")
    ax[2].set_xlim(0, 8)
    ax[2].set_title("Fourier amplitude: the same", fontsize=10)
    ax[2].legend()
    fig.tight_layout()
    fig.savefig(OUT / "nlns_time_reversal.png", dpi=110)
    plt.close(fig)


def fig_emd_frequency():
    fig, ax = plt.subplots(2, 2, figsize=(11, 6))
    for k, (name, fn) in enumerate(SIGNALS.items()):
        a = ax[k // 2, k % 2]
        res = emd(fn(), t=T)
        for j, imf in enumerate(res.imfs[:3]):
            r = instantaneous_frequency(imf, FS)
            a.plot(T, r.frequency, lw=0.8, label=f"IMF {j + 1}")
        a.set_ylim(0, 8)
        a.set_title(name, fontsize=10)
        a.set_xlabel("t (s)")
        a.set_ylabel("instantaneous frequency (Hz)")
        a.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "nlns_emd_frequency.png", dpi=110)
    plt.close(fig)


def bessel_j(n, eps, m=4096):
    """J_n(eps) from its integral (1/pi) * int_0^pi cos(n u - eps sin u) du, on a periodic grid."""
    u = (np.arange(m) + 0.5) * np.pi / m
    return float(np.mean(np.cos(n * u - eps * np.sin(u))))


def predicted_harmonics(eps, k_max=4):
    """Amplitude of cos(k theta) in cos(theta + eps sin theta), relative to k = 1: J_{k-1} + (-1)^(k+1) J_{k+1}."""
    amp = [bessel_j(k - 1, eps) + (-1) ** (k + 1) * bessel_j(k + 1, eps) for k in range(1, k_max + 1)]
    return np.abs(np.array(amp)) / abs(amp[0])


def fig_hilbert_breaks():
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.6))
    for a, (name, x, true) in zip(ax, breaks_hilbert()):
        a.plot(T, instantaneous_frequency(x, FS).frequency, lw=0.7, label="Hilbert transform of the record")
        a.plot(T, instantaneous_frequency(emd(x, t=T).imfs[0], FS).frequency, lw=0.9, label="EMD, then Hilbert (IMF 1)")
        a.plot(T, true, "k--", lw=0.8, label="exact")
        a.set_ylim(-4, 8)
        a.set_title(name, fontsize=10)
        a.set_xlabel("t (s)")
    ax[0].set_ylabel("instantaneous frequency (Hz)")
    ax[0].legend(fontsize=7, loc="upper left")
    fig.tight_layout()
    fig.savefig(OUT / "nlns_hilbert_breaks.png", dpi=110)
    plt.close(fig)


def main():
    for name, fn in SIGNALS.items():
        x = fn()
        print(name)
        print("  window (rms, peak Hz):", [(round(r, 2), round(p, 2)) for r, p in window_summary(x)])
        print("  harmonics 1..4 relative to the fundamental:", np.round(harmonic_fractions(x), 3))
        res = emd(x, t=T)
        print("  EMD:", len(res.imfs), "IMFs")
    fig_quadrants()
    fig_time_reversal()
    fig_emd_frequency()
    fig_hilbert_breaks()


if __name__ == "__main__":
    main()
