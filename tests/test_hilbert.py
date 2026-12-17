import numpy as np
import pytest

from hht import analytic_signal, emd, hilbert, instantaneous_frequency


def _tone(f, n=1000, fs=100.0, amp=1.0):
    t = np.arange(n) / fs
    return t, amp * np.cos(2 * np.pi * f * t)


@pytest.mark.parametrize("n", [1000, 1001])  # even and odd length
def test_hilbert_of_cosine_is_sine(n):
    # 5 Hz at fs=100: 50 or 50.05 cycles; use an integer-cycle record for exactness
    t = np.arange(n) / n  # one unit of time -> integer cycles below
    x = np.cos(2 * np.pi * 5 * t)
    np.testing.assert_allclose(hilbert(x), np.sin(2 * np.pi * 5 * t), atol=1e-10)


def test_analytic_real_part_is_input():
    rng = np.random.default_rng(0)
    x = rng.standard_normal(257)
    np.testing.assert_allclose(analytic_signal(x).real, x, atol=1e-12)


def test_analytic_signal_has_no_negative_frequencies():
    rng = np.random.default_rng(1)
    x = rng.standard_normal(512)
    Z = np.fft.fft(analytic_signal(x))
    assert np.max(np.abs(Z[257:])) < 1e-9  # negative-frequency bins


def test_tone_frequency_and_amplitude():
    t, x = _tone(5.0, n=1000, fs=100.0, amp=2.5)  # 50 integer cycles
    r = instantaneous_frequency(x, fs=100.0)
    core = slice(50, -50)
    np.testing.assert_allclose(r.frequency[core], 5.0, atol=0.01)
    np.testing.assert_allclose(r.amplitude[core], 2.5, atol=1e-9)


def test_linear_chirp_is_tracked():
    fs = 200.0
    t = np.arange(0, 20, 1 / fs)
    f_true = 2.0 + 0.2 * t  # 2 -> 6 Hz
    x = np.cos(2 * np.pi * (2.0 * t + 0.1 * t**2))
    r = instantaneous_frequency(x, fs=fs)
    core = slice(200, -200)
    assert np.max(np.abs(r.frequency[core] - f_true[core])) < 0.05


def test_amplitude_modulation_is_recovered():
    fs = 200.0
    t = np.arange(0, 10, 1 / fs)
    env = 1.0 + 0.3 * np.cos(2 * np.pi * 0.5 * t)
    x = env * np.cos(2 * np.pi * 20 * t)
    r = instantaneous_frequency(x, fs=fs)
    core = slice(100, -100)
    assert np.max(np.abs(r.amplitude[core] - env[core])) < 0.02


def test_raw_two_tone_goes_negative_but_imfs_do_not():
    # The motivating example of the tutorial.
    fs = 100.0
    t = np.arange(0, 10, 1 / fs)
    x = np.cos(2 * np.pi * 10 * t) + 2 * np.cos(2 * np.pi * 1 * t)
    core = slice(100, -100)
    raw = instantaneous_frequency(x, fs=fs).frequency[core]
    assert (raw < 0).any()

    res = emd(x, t=t)
    f1 = instantaneous_frequency(res.imfs[0], fs=fs).frequency[core]
    f2 = instantaneous_frequency(res.imfs[1], fs=fs).frequency[core]
    assert abs(np.median(f1) - 10.0) < 0.1 and np.ptp(f1) < 0.5
    assert abs(np.median(f2) - 1.0) < 0.1 and np.ptp(f2) < 0.5


def test_unit_conversion_with_fs():
    _, x = _tone(5.0, n=1000, fs=100.0)
    f_hz = instantaneous_frequency(x, fs=100.0).frequency
    f_cyc = instantaneous_frequency(x, fs=1.0).frequency  # cycles per sample
    np.testing.assert_allclose(f_hz, 100.0 * f_cyc)


@pytest.mark.parametrize("bad", [np.ones((3, 3)), np.array([1.0]), np.array([1.0, np.nan, 2.0])])
def test_rejects_bad_input(bad):
    with pytest.raises(ValueError):
        analytic_signal(bad)


def test_rejects_nonpositive_fs():
    with pytest.raises(ValueError):
        instantaneous_frequency(np.arange(8.0), fs=0.0)
