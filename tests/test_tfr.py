"""Pins for the teaching helpers of docs/_tfr.py, from which three tutorials take their numbers."""

from __future__ import annotations

import pathlib
import sys

import numpy as np
import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "docs"))

from _tfr import cwt, cwt_complex, rebuild, ridge, stft  # noqa: E402

FS = 100.0
T = np.arange(0, 30, 1 / FS)
COSINE_GAIN = np.sqrt(2) * np.pi**0.25 / 2  # |W| of a unit cosine at its own frequency


def direct_coefficient(x, t, tau, f, w0=6.0):
    """W(s, tau) = int x(t) conj(psi((t - tau)/s)) / s dt, summed over the samples."""
    s = w0 / (2 * np.pi * f)
    u = (t - tau) / s
    psi = np.pi**-0.25 * np.exp(1j * w0 * u) * np.exp(-0.5 * u**2)
    return abs(np.sum(x * np.conj(psi)) / s / FS)


def test_cwt_of_a_cosine_at_its_own_frequency_is_the_closed_form():
    x = np.cos(2 * np.pi * T)
    w = cwt(x, FS, [1.0], edge=1000)
    assert w[0, 1500] == pytest.approx(COSINE_GAIN, abs=1e-4)


@pytest.mark.parametrize("f", [1.0, 2.0])
def test_cwt_equals_the_integral_that_defines_it(f):
    x = np.cos(2 * np.pi * T)
    w = cwt(x, FS, [f], edge=1000)
    assert w[0, 1500] == pytest.approx(direct_coefficient(x, T, T[1500], f), abs=1e-5)


def test_cwt_ignores_a_tone_far_from_the_wavelet_frequency():
    x = np.cos(2 * np.pi * T)
    assert cwt(x, FS, [0.5], edge=1000)[0, 1500] < 1e-6


def test_cwt_is_linear_in_the_signal():
    x = np.cos(2 * np.pi * T)
    freqs = [0.8, 1.0, 1.3]
    assert np.allclose(cwt(3 * x, FS, freqs), 3 * cwt(x, FS, freqs))


def test_cwt_ridge_of_an_off_grid_tone_sits_at_its_frequency():
    f0 = 1.73
    freqs = np.arange(0.5, 4.0, 0.1)
    r = ridge(freqs, cwt(np.cos(2 * np.pi * f0 * T), FS, freqs))
    assert np.max(np.abs(r[1000:-1000] - f0)) < 0.005


def test_cwt_zero_padding_makes_the_start_of_the_record_weaker():
    w = cwt(np.cos(2 * np.pi * T), FS, [1.0], edge=1000)[0]
    assert w[0] < 0.6 * w[1500]


def test_ridge_recovers_the_vertex_of_a_sampled_parabola_exactly():
    freq = np.arange(0.0, 5.0, 0.5)
    power = (-((freq - 2.37) ** 2) + 10)[:, None]
    assert ridge(freq, power)[0] == pytest.approx(2.37, abs=1e-9)


def test_stft_peak_is_at_the_tone_with_the_hann_window_gain():
    f0, win = 3.0, 4.0
    x = np.cos(2 * np.pi * f0 * T)
    freq, time, s = stft(x, FS, win)
    col = s.shape[1] // 2
    assert freq[np.argmax(s[:, col])] == pytest.approx(f0, abs=0.01)
    assert s[:, col].max() == pytest.approx(np.sum(np.hanning(int(win * FS))) / 2, rel=1e-3)
    assert time[0] == pytest.approx(win / 2)


def test_cwt_is_the_modulus_of_the_complex_transform():
    x = np.cos(2 * np.pi * T) + 0.3 * np.sin(2 * np.pi * 2.7 * T)
    freqs = [0.9, 1.0, 2.7]
    np.testing.assert_allclose(cwt(x, FS, freqs), np.abs(cwt_complex(x, FS, freqs)))


def test_the_complex_coefficient_of_a_sine_is_in_the_sine_packet():
    w = cwt_complex(np.sin(2 * np.pi * T), FS, [1.0], edge=1000)[0, 1500]
    assert w.real == pytest.approx(0.0, abs=1e-6)
    assert abs(w.imag) == pytest.approx(COSINE_GAIN, abs=1e-4)


def test_adding_the_rows_gives_back_a_signal_with_no_mean():
    u = (T - 8) / 0.15
    x = np.cos(2 * np.pi * T) + 0.8 * np.cos(8 * np.pi * T) * np.exp(-0.5 * ((T - 15) / 2) ** 2) + (1 - u**2) * np.exp(-0.5 * u**2)
    freqs = np.exp(np.arange(np.log(0.25), np.log(15.0), 0.05))
    y = rebuild(cwt_complex(x, FS, freqs, edge=4000), freqs)
    inner = slice(300, -300)
    assert np.sqrt(np.mean((y - x)[inner] ** 2)) < 0.005 * np.sqrt(np.mean(x[inner] ** 2))


def test_the_rebuilt_signal_loses_a_constant_because_the_wavelet_has_zero_mean():
    freqs = np.exp(np.arange(np.log(0.25), np.log(15.0), 0.05))
    x = np.cos(2 * np.pi * T)
    y = rebuild(cwt_complex(x + 1.0, FS, freqs, edge=4000), freqs)
    assert np.mean(y[300:-300]) == pytest.approx(0.0, abs=0.01)


def test_an_stft_value_is_the_inner_product_with_a_windowed_sinusoid():
    x = np.cos(2 * np.pi * 3.0 * T) + 0.5 * np.sin(2 * np.pi * 1.3 * T)
    win, hop_s = 2.0, 0.05
    freq, time, s = stft(x, FS, win, hop_s=hop_s)
    n, col, row = int(win * FS), 40, 123
    start = col * int(round(hop_s * FS))
    j = np.arange(n)
    kernel = np.hanning(n) * np.exp(2j * np.pi * freq[row] * j / FS)
    assert s[row, col] == pytest.approx(abs(np.sum(x[start : start + n] * np.conj(kernel))), rel=1e-9)
