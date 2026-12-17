"""Small time-frequency helpers shared by the Fourier, wavelet and comparison tutorials.

Plain NumPy, written to be read: a short-time Fourier transform, a Morlet continuous
wavelet transform computed with the FFT (with its inverse), and a ridge (frequency of the maximum) picker.
They are teaching code and not part of the hht package.
"""

from __future__ import annotations

import numpy as np


def stft(x, fs, win_s, hop_s=0.05, pad=8):
    """Short-time Fourier transform with a Hann window of win_s seconds.

    Returns (freq, time, |S|) with |S| of shape (n_freq, n_time); the time of a column is
    the centre of its window. The window is zero-padded by `pad` for a smooth frequency axis
    (which does not improve the resolution, see docs/fourier_analysis.md).
    """
    x = np.asarray(x, dtype=float)
    n = int(round(win_s * fs))
    w = np.hanning(n)
    hop = max(1, int(round(hop_s * fs)))
    starts = np.arange(0, len(x) - n + 1, hop)
    spec = np.array([np.abs(np.fft.rfft(x[s : s + n] * w, n * pad)) for s in starts])
    return np.fft.rfftfreq(n * pad, 1 / fs), (starts + n / 2) / fs, spec.T


def morlet_hat(omega, scale, w0=6.0):
    """Fourier transform of the Morlet wavelet at the given scale, evaluated at angular frequencies omega.

    psi(t) = pi^(-1/4) exp(i w0 t) exp(-t^2 / 2); its transform is pi^(-1/4) exp(-(w - w0)^2 / 2)
    for w > 0 (the tiny negative-frequency part is dropped), and a scale s turns w into s w.
    """
    return np.where(omega > 0, np.pi**-0.25 * np.exp(-0.5 * (scale * omega - w0) ** 2), 0.0)


def cwt_complex(x, fs, freqs, w0=6.0, edge=0):
    """Continuous wavelet transform with the Morlet wavelet; returns the complex W of shape (len(freqs), len(x)).

    The scale for frequency f is s = w0 / (2 pi f). Each row is the inverse FFT of the signal's
    FFT multiplied by the wavelet's transform (a convolution done in the frequency domain).
    The result is the integral of docs/wavelet_analysis.md, W(s, tau) = int x(t) psi*((t - tau)/s)/s dt
    (the factor sqrt(2 pi) turns the transform pi^(-1/4) exp(-(w - w0)^2/2) of the wavelet into that of
    psi itself). The wavelet is normalised so that its transform has the same peak value at every scale
    (L1 normalisation); then a complex tone of amplitude A gives |W| = A sqrt(2) pi^(1/4) at its
    frequency at whatever scale, and a cosine of amplitude A half of that, and the maximum over scales
    sits exactly at the tone's frequency. (With the L2 normalisation, a factor sqrt(s), the maximum is
    displaced to about 0.986 f for w0 = 6.)

    The product with the FFT makes the convolution circular, so the end of the record leaks into its
    start. With edge > 0, `edge` zeros are added on each side before the transform and removed
    after it, which gives the usual edge effect of a record that is zero outside.
    """
    x = np.asarray(x, dtype=float)
    n_orig = len(x)
    if edge:
        x = np.concatenate([np.zeros(edge), x, np.zeros(edge)])
    spectrum = np.fft.fft(x)
    omega = 2 * np.pi * np.fft.fftfreq(len(x), 1 / fs)
    out = np.empty((len(freqs), len(x)), dtype=complex)
    for i, f in enumerate(freqs):
        s = w0 / (2 * np.pi * f)
        out[i] = np.fft.ifft(spectrum * morlet_hat(omega, s, w0)) * np.sqrt(2 * np.pi)
    return out[:, edge : edge + n_orig]


def cwt(x, fs, freqs, w0=6.0, edge=0):
    """|W| of cwt_complex, shape (len(freqs), len(x))."""
    return np.abs(cwt_complex(x, fs, freqs, w0, edge))


def rebuild(w, freqs, w0=6.0):
    """The signal back from its complex transform, by adding the rows.

    Row m of W holds the part of the signal in the band of the wavelet of frequency f_m, in the
    positive frequencies only. Adding the rows over a geometric grid of frequencies multiplies the
    spectrum by the nearly constant C = sqrt(2 pi) sum_m Psi(s_m w) (checked at the geometric mean
    of the grid), and twice the real part undoes the missing negative frequencies.
    The grid must be fine (a step of 5 % in f or less) and cover the band of the signal.
    """
    freqs = np.asarray(freqs, dtype=float)
    omega = 2 * np.pi * np.sqrt(freqs[0] * freqs[-1])
    c = np.sqrt(2 * np.pi) * sum(morlet_hat(omega, w0 / (2 * np.pi * f), w0) for f in freqs)
    return 2 * np.real(w.sum(axis=0)) / c


def ridge(freq, power):
    """Frequency of the maximum in each column of power (n_freq, n_time).

    The maximum of the sampled values is refined by fitting a parabola through it and its two
    neighbours (on the index axis), so that the answer is not limited to the frequency grid:
    without this the error of a ridge is mostly the grid spacing divided by sqrt(12).
    """
    freq = np.asarray(freq, dtype=float)
    power = np.asarray(power, dtype=float)
    k = np.clip(np.argmax(power, axis=0), 1, len(freq) - 2)
    cols = np.arange(power.shape[1])
    a, b, c = power[k - 1, cols], power[k, cols], power[k + 1, cols]
    denom = a - 2 * b + c
    shift = np.where(denom < 0, 0.5 * (a - c) / np.where(denom < 0, denom, 1.0), 0.0)
    return np.interp(k + np.clip(shift, -1, 1), np.arange(len(freq)), freq)
