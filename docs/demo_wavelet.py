"""Figures and experiments for docs/wavelet_analysis.md and its zh-TW translation.

Run:  python docs/demo_wavelet.py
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

from _tfr import cwt, cwt_complex, morlet_hat, rebuild, stft  # noqa: E402

OUT = ROOT / "docs" / "figures"
OUT.mkdir(parents=True, exist_ok=True)
FS = 100.0
W0 = 6.0


def morlet(t, scale, w0=W0):
    """Morlet wavelet of the given scale, complex: pi^(-1/4) exp(i w0 u) exp(-u^2/2) / s with u = t / s."""
    u = t / scale
    return np.pi**-0.25 * np.exp(1j * w0 * u - 0.5 * u**2) / scale


def coefficient(x, t, tau, scale, w0=W0):
    """One wavelet coefficient by the definition: sum of x(t) times the conjugate wavelet centred at tau.

    W(s, tau) = integral of x(t) psi*((t - tau) / s) / s dt, evaluated as a Riemann sum on the grid t.
    """
    dt = t[1] - t[0]
    return complex(np.sum(x * np.conj(morlet(t - tau, scale, w0))) * dt)


def two_tone_signal():
    """1 Hz for the first 10 s, then 4 Hz for the next 10 s (unit amplitude)."""
    t = np.arange(0, 20, 1 / FS)
    return t, np.where(t < 10, np.cos(2 * np.pi * 1.0 * t), np.cos(2 * np.pi * 4.0 * t))


def centre_frequency(scale, w0=W0):
    """Frequency in Hz at which the wavelet of this scale responds most: w0 / (2 pi s)."""
    return w0 / (2 * np.pi * scale)


def widths(f, w0=W0, fs=2000.0, seconds=60.0):
    """(sigma_t, sigma_f) of the Morlet wavelet whose centre frequency is f Hz.

    sigma_t is the standard deviation of |psi|^2 in seconds, sigma_f that of |Psi|^2 about its
    centre in Hz, both measured on a fine grid.
    """
    s = w0 / (2 * np.pi * f)
    t = (np.arange(int(seconds * fs)) - seconds * fs / 2) / fs
    p = np.abs(morlet(t, s, w0)) ** 2
    st = np.sqrt(np.sum(p * t**2) / np.sum(p))
    om = 2 * np.pi * np.fft.fftfreq(len(t), 1 / fs)
    q = morlet_hat(om, s, w0) ** 2
    mean = np.sum(q * om) / np.sum(q)
    sf = np.sqrt(np.sum(q * (om - mean) ** 2) / np.sum(q)) / (2 * np.pi)
    return float(st), float(sf)


def haar_step(x):
    """One level of the Haar transform: (averages, details), each of half the length, orthonormal."""
    a = (x[0::2] + x[1::2]) / np.sqrt(2)
    d = (x[0::2] - x[1::2]) / np.sqrt(2)
    return a, d


def haar_inverse_step(a, d):
    x = np.empty(2 * len(a))
    x[0::2] = (a + d) / np.sqrt(2)
    x[1::2] = (a - d) / np.sqrt(2)
    return x


def haar_decompose(x, levels):
    """Details of each level (finest first) and the final averages."""
    details = []
    a = np.asarray(x, dtype=float)
    for _ in range(levels):
        a, d = haar_step(a)
        details.append(d)
    return details, a


def haar_reconstruct(details, a):
    for d in reversed(details):
        a = haar_inverse_step(a, d)
    return a


def test_signal():
    """1 Hz tone + 6 Hz tone + a short click at t = 10 s (Gaussian pulse of width 0.01 s)."""
    t = np.arange(0, 20, 1 / FS)
    x = np.cos(2 * np.pi * 1.0 * t) + 0.5 * np.cos(2 * np.pi * 6.0 * t) + 4.0 * np.exp(-((t - 10) ** 2) / (2 * 0.01**2))
    return t, x


def fig_wavelets():
    t = np.linspace(-6, 6, 2401)
    fig, ax = plt.subplots(2, 3, figsize=(12, 5))
    for j, f in enumerate((0.5, 1.0, 2.0)):
        s = W0 / (2 * np.pi * f)
        psi = morlet(t, s)
        ax[0, j].plot(t, psi.real, lw=0.9, label="real")
        ax[0, j].plot(t, np.abs(psi), "k--", lw=0.7, label="modulus")
        ax[0, j].set_title(f"centre frequency {f:g} Hz (scale {s:.2f} s)", fontsize=10)
        ax[0, j].set_xlabel("t (s)")
        om = np.linspace(0, 2 * np.pi * 6, 1500)
        ax[1, j].plot(om / (2 * np.pi), morlet_hat(om, s), lw=0.9)
        ax[1, j].set_xlim(0, 6)
        ax[1, j].set_xlabel("frequency (Hz)")
    ax[0, 0].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "wavelet_morlet.png", dpi=110)
    plt.close(fig)


def one_measurement_cases():
    """Four signals measured with the 1 Hz wavelet placed at tau = 10 s: (label, signal on the grid t)."""
    t = np.arange(0, 20, 1 / FS)
    return t, [
        ("1 Hz, crests line up", np.cos(2 * np.pi * t)),
        ("faster: 3 Hz", np.cos(2 * np.pi * 3 * t)),
        ("constant", np.ones_like(t)),
        ("1 Hz, shifted a quarter period", np.sin(2 * np.pi * t)),
    ]


def fig_one():
    """One measurement, four signals: the wavelet at tau, the point-by-point product, and its sum."""
    tau, scale = 10.0, W0 / (2 * np.pi * 1.0)
    t, cases = one_measurement_cases()
    pk = morlet(t - tau, scale).real
    fig, ax = plt.subplots(2, 4, figsize=(12, 5.2), sharex=True, sharey="row")
    for j, (label, x) in enumerate(cases):
        w = coefficient(x, t, tau, scale)
        ax[0, j].plot(t, x, color="0.55", lw=1.0, label="signal")
        ax[0, j].plot(t, pk, "C0", lw=1.4, label="wavelet (real part)")
        ax[0, j].axvline(tau, color="k", ls=":", lw=0.8)
        ax[0, j].set_title(label, fontsize=9)
        prod = x * pk
        ax[1, j].fill_between(t, 0, prod, where=prod >= 0, color="C2", alpha=0.7)
        ax[1, j].fill_between(t, 0, prod, where=prod < 0, color="C3", alpha=0.7)
        ax[1, j].axhline(0, color="k", lw=0.5)
        ax[1, j].set_xlabel("t (s)")
        ax[1, j].text(0.5, 0.97, f"sum: a = {round(w.real, 4) + 0.0:+.4f},  b = {round(w.imag, 4) + 0.0:+.4f}", transform=ax[1, j].transAxes,
                      ha="center", va="top", fontsize=9, bbox={"fc": "white", "ec": "none", "alpha": 0.8})
    ax[0, 0].text(tau + 0.1, 1.55, "tau = 10 s", fontsize=8)
    ax[0, 0].legend(fontsize=7, loc="lower left")
    ax[0, 0].set_ylabel("signal and wavelet")
    ax[1, 0].set_ylabel("product (green +, red -)")
    ax[0, 0].set_xlim(tau - 3, tau + 3)
    ax[0, 0].set_ylim(-1.2, 1.8)
    ax[1, 0].set_ylim(-0.8, 1.2)
    fig.tight_layout()
    fig.savefig(OUT / "wavelet_one.png", dpi=110)
    plt.close(fig)


def rebuild_signal():
    """A 1 Hz tone, a smooth 4 Hz burst and a short zero-mean transient (a Mexican-hat pulse at 8 s), 40 s at 100 Hz."""
    t = np.arange(0, 40, 1 / FS)
    u = (t - 8) / 0.15
    x = np.cos(2 * np.pi * t) + 0.8 * np.cos(2 * np.pi * 4 * t) * np.exp(-0.5 * ((t - 20) / 2.0) ** 2) + (1 - u**2) * np.exp(-0.5 * u**2)
    return t, x


REBUILD_FREQS = np.exp(np.arange(np.log(0.25), np.log(15.0), 0.05))


def rebuild_rows(x):
    """The complex transform on a fine geometric grid (82 frequencies from 0.25 to 15 Hz) and the signal rebuilt from it.

    Returns (W, y): y is rebuild() of W, the rows added with the factor of docs/_tfr.py.
    """
    w = cwt_complex(x, FS, REBUILD_FREQS, edge=4000)
    return w, rebuild(w, REBUILD_FREQS)


def fig_rebuild():
    """The signal is the sum of its bands: three rows, and the sum of all of them."""
    t, x = rebuild_signal()
    w, y = rebuild_rows(x)
    omega = 2 * np.pi * np.sqrt(REBUILD_FREQS[0] * REBUILD_FREQS[-1])
    c = np.sqrt(2 * np.pi) * sum(morlet_hat(omega, W0 / (2 * np.pi * f)) for f in REBUILD_FREQS)
    fig, ax = plt.subplots(3, 1, figsize=(10, 7.5), sharex=True)
    ax[0].plot(t, x, "k", lw=0.8)
    ax[0].set_ylabel("signal")
    for f, col in ((1.0, "C0"), (4.0, "C3"), (8.0, "C2")):
        k = int(np.argmin(np.abs(REBUILD_FREQS - f)))
        ax[1].plot(t, 2 * w[k].real / c * 20, col, lw=0.8, label=f"row of {REBUILD_FREQS[k]:.2f} Hz (x20)")
    ax[1].legend(fontsize=8, loc="upper right", ncol=3)
    ax[1].set_ylabel("one row each, real part")
    ax[2].plot(t, x, color="0.6", lw=2.5, label="signal")
    ax[2].plot(t, y, "k", lw=0.8, label="all 82 rows added")
    inner = (t > 3) & (t < 37)
    ax[2].plot(t[inner], (y - x)[inner] * 50, "C3", lw=0.8, label="difference (x50), 3 s to 37 s")
    ax[2].axvspan(0, 3, color="0.9")
    ax[2].axvspan(37, 40, color="0.9")
    ax[2].set_ylim(-2.2, 2.2)
    ax[2].legend(fontsize=8, loc="upper right", ncol=3)
    ax[2].set_ylabel("sum of the rows")
    ax[2].set_xlabel("t (s)")
    fig.tight_layout()
    fig.savefig(OUT / "wavelet_rebuild.png", dpi=110)
    plt.close(fig)


BANK_FREQS = (0.5, 1.0, 2.0, 4.0)


def bank_moduli(tau=10.0):
    """|W| at tau of a 1 Hz cosine for the wavelets of BANK_FREQS: {frequency of the wavelet: |W|}."""
    t = np.arange(0, 20, 1 / FS)
    x = np.cos(2 * np.pi * t)
    return {f: abs(coefficient(x, t, tau, W0 / (2 * np.pi * f))) for f in BANK_FREQS}


def fig_bank():
    """Where the frequency comes from: the same 1 Hz signal tried with wavelets of different frequencies."""
    tau = 10.0
    t = np.arange(0, 20, 1 / FS)
    x = np.cos(2 * np.pi * t)
    fig, ax = plt.subplots(2, 4, figsize=(12, 5.2), sharex=True, sharey="row")
    for j, f in enumerate(BANK_FREQS):
        s_ = W0 / (2 * np.pi * f)
        pk = morlet(t - tau, s_).real * s_  # drawn with the same peak height at every frequency (the 1/s of the coefficient is left out)
        w = coefficient(x, t, tau, s_)
        ax[0, j].plot(t, x, color="0.55", lw=1.0)
        ax[0, j].plot(t, pk, "C0", lw=1.4)
        ax[0, j].set_title(f"wavelet of {f:g} Hz", fontsize=9)
        prod = x * pk
        ax[1, j].fill_between(t, 0, prod, where=prod >= 0, color="C2", alpha=0.7)
        ax[1, j].fill_between(t, 0, prod, where=prod < 0, color="C3", alpha=0.7)
        ax[1, j].axhline(0, color="k", lw=0.5)
        ax[1, j].set_xlabel("t (s)")
        ax[1, j].text(0.5, 0.97, f"|W| = {abs(w):.4f}", transform=ax[1, j].transAxes, ha="center", va="top", fontsize=10,
                      bbox={"fc": "white", "ec": "none", "alpha": 0.8})
    ax[0, 0].set_xlim(tau - 4, tau + 4)
    ax[0, 0].set_ylim(-1.2, 1.2)
    ax[1, 0].set_ylim(-1.0, 1.2)
    ax[0, 0].set_ylabel("1 Hz signal and wavelet")
    ax[1, 0].set_ylabel("product (green +, red -)")
    fig.tight_layout()
    fig.savefig(OUT / "wavelet_bank.png", dpi=110)
    plt.close(fig)


def fig_how():
    """The method in one picture: a wavelet slides along the signal, one coefficient per position."""
    t, x = two_tone_signal()
    fr = np.geomspace(0.5, 8, 120)
    fig, ax = plt.subplots(3, 1, figsize=(10, 8.5), sharex=True)
    ax[0].plot(t, x, "k", lw=0.7, label="signal")
    for f, tau, c in ((1.0, 5.0, "C0"), (4.0, 15.0, "C3")):
        s_ = W0 / (2 * np.pi * f)
        ax[0].plot(t, 1.8 + 0.8 * morlet(t - tau, s_).real * s_ * 1.0, c, lw=1.1)
        ax[0].text(tau, 2.85, f"wavelet of {f:g} Hz at tau = {tau:g} s", color=c, ha="center", fontsize=9)
    ax[0].set_ylim(-1.3, 3.2)
    ax[0].set_ylabel("signal, wavelets")
    for f, c in ((1.0, "C0"), (4.0, "C3")):
        row = cwt(x, FS, [f])[0]
        ax[1].plot(t, row, c, lw=1.1, label=f"|W| with the {f:g} Hz wavelet")
    ax[1].legend(fontsize=8, loc="center right")
    ax[1].set_ylabel("|W(s, tau)|")
    ax[2].pcolormesh(t, fr, cwt(x, FS, fr), shading="auto")
    ax[2].set_yscale("log")
    ax[2].set_ylabel("frequency (Hz)")
    ax[2].set_xlabel("tau (s)")
    ax[2].set_title("all rows, one per frequency, stacked: the scalogram", fontsize=9)
    fig.tight_layout()
    fig.savefig(OUT / "wavelet_how.png", dpi=110)
    plt.close(fig)


def fig_scalogram():
    t, x = test_signal()
    fr = np.geomspace(0.5, 20, 200)
    fig, ax = plt.subplots(1, 3, figsize=(14, 3.6))
    f, tt, s = stft(x, FS, 0.25, hop_s=0.02)
    ax[0].pcolormesh(tt, f, s, shading="auto")
    ax[0].set_ylim(0, 12)
    ax[0].set_title("STFT, 0.25 s window", fontsize=10)
    f, tt, s = stft(x, FS, 4.0, hop_s=0.02)
    ax[1].pcolormesh(tt, f, s, shading="auto")
    ax[1].set_ylim(0, 12)
    ax[1].set_title("STFT, 4 s window", fontsize=10)
    ax[2].pcolormesh(t, fr, cwt(x, FS, fr), shading="auto")
    ax[2].set_yscale("log")
    ax[2].set_title("Morlet wavelet transform (w0 = 6)", fontsize=10)
    for a in ax:
        a.set_xlabel("t (s)")
    ax[0].set_ylabel("frequency (Hz)")
    fig.tight_layout()
    fig.savefig(OUT / "wavelet_scalogram.png", dpi=110)
    plt.close(fig)


def fig_haar():
    rng = np.random.default_rng(0)
    n = 128
    x = np.where(np.arange(n) < 70, 0.0, 1.0) + 0.05 * rng.standard_normal(n)
    details, a = haar_decompose(x, 4)
    fig, ax = plt.subplots(6, 1, figsize=(8, 8), sharex=False)
    ax[0].plot(x, lw=0.8)
    ax[0].set_ylabel("x")
    for j, d in enumerate(details):
        ax[j + 1].stem(np.arange(len(d)) * 2 ** (j + 1), d, markerfmt=".", basefmt=" ")
        ax[j + 1].set_ylabel(f"detail {j + 1}")
        ax[j + 1].set_xlim(0, n)
    ax[5].plot(np.arange(len(a)) * 16, a, ".-")
    ax[5].set_ylabel("average")
    ax[5].set_xlim(0, n)
    fig.tight_layout()
    fig.savefig(OUT / "wavelet_haar.png", dpi=110)
    plt.close(fig)


def main():
    fig_wavelets()
    fig_one()
    fig_rebuild()
    fig_bank()
    fig_how()
    fig_scalogram()
    fig_haar()
    print("figures written to", OUT)

if __name__ == "__main__":
    main()
