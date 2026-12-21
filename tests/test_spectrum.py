import numpy as np
import pytest

from hht import emd, hilbert_spectrum, instantaneous_frequency, marginal_spectrum

FS = 100.0


def _tone(f, n=2000, amp=1.0):
    t = np.arange(n) / FS
    return t, amp * np.cos(2 * np.pi * f * t)


def test_pure_tone_peaks_at_its_frequency():
    _, x = _tone(5.0)  # 100 integer cycles
    hs = hilbert_spectrum(x, FS, n_freq=100, trim=100)
    h = marginal_spectrum(hs)
    assert abs(hs.freq[np.argmax(h)] - 5.0) <= hs.df
    assert hs.dropped < 1e-12


def test_energy_is_conserved_by_the_marginal_spectrum():
    _, x = _tone(7.0, amp=1.7)
    for n_time in (None, 40, 7):  # different coarsenings, including a short last bin
        hs = hilbert_spectrum(x, FS, n_freq=64, n_time=n_time, trim=50)
        a2 = instantaneous_frequency(x, FS).amplitude ** 2
        expected = a2[50:-50].sum() / FS
        got = marginal_spectrum(hs).sum() * hs.df
        np.testing.assert_allclose(got, expected, rtol=1e-12)


def test_amplitude_weighting_power_one():
    _, x = _tone(7.0, amp=1.7)
    hs = hilbert_spectrum(x, FS, n_freq=64, power=1.0, trim=50)
    a = instantaneous_frequency(x, FS).amplitude
    np.testing.assert_allclose(marginal_spectrum(hs).sum() * hs.df, a[50:-50].sum() / FS, rtol=1e-12)


def test_chirp_ridge_follows_true_frequency():
    fs = 200.0
    t = np.arange(0, 20, 1 / fs)
    x = np.cos(2 * np.pi * (2.0 * t + 0.1 * t**2))  # 2 -> 6 Hz
    hs = hilbert_spectrum(x, fs, n_freq=200, fmax=10.0, n_time=100, trim=200)
    ridge = hs.freq[np.argmax(hs.spectrum, axis=0)]
    truth = 2.0 + 0.2 * hs.time
    inner = slice(8, -8)  # skip the trimmed ends' bins
    assert np.max(np.abs(ridge[inner] - truth[inner])) < 2 * hs.df


def test_two_imfs_give_two_marginal_peaks():
    fs = 100.0
    t = np.arange(0, 20, 1 / fs)
    x = np.cos(2 * np.pi * 10 * t) + 2 * np.cos(2 * np.pi * 1 * t)
    res = emd(x, t=t)
    hs = hilbert_spectrum(res.imfs[:2], fs, n_freq=100, fmax=20.0, trim=200)
    h = marginal_spectrum(hs)
    near = (np.abs(hs.freq - 10.0) < 0.5) | (np.abs(hs.freq - 1.0) < 0.5)
    # almost all the energy sits within 0.5 Hz of the two tones...
    assert h[near].sum() / h.sum() > 0.95
    # ...and both tones are visible (the 1 Hz one has 4x the energy of the 10 Hz one)
    assert h[np.abs(hs.freq - 10.0) < 0.5].sum() > 0.1 * h[np.abs(hs.freq - 1.0) < 0.5].sum()
    assert hs.dropped < 0.01


def test_raw_multicomponent_signal_reports_dropped_weight():
    # Negative instantaneous frequencies cannot be placed on the grid.
    t = np.arange(0, 10, 1 / FS)
    x = np.cos(2 * np.pi * 10 * t) + 2 * np.cos(2 * np.pi * 1 * t)
    raw = hilbert_spectrum(x, FS, trim=100)
    assert raw.dropped > 0.05
    imf = hilbert_spectrum(emd(x, t=t).imfs[0], FS, trim=100)
    assert imf.dropped < 1e-3


def test_shapes_and_time_axis():
    _, x = _tone(5.0, n=1000)
    hs = hilbert_spectrum(x, FS, n_freq=32, n_time=10)
    assert hs.spectrum.shape == (32, 10)
    assert hs.freq.shape == (32,) and hs.time.shape == (10,) and hs.dt.shape == (10,)
    assert hs.time[0] < hs.time[-1]
    np.testing.assert_allclose(hs.dt.sum(), 1000 / FS)


def test_trim_and_t0():
    _, x = _tone(5.0)
    hs = hilbert_spectrum(x, FS, t0=100.0, n_time=4)
    assert hs.time[0] > 100.0


@pytest.mark.parametrize(
    "kwargs",
    [dict(fs=0.0), dict(fmax=0.0), dict(n_freq=0), dict(trim=-1), dict(trim=10**6),
     dict(n_time=0), dict(n_time=10**6), dict(power=0.0)],
)
def test_rejects_bad_arguments(kwargs):
    _, x = _tone(5.0, n=200)
    args = dict(fs=FS)
    args.update(kwargs)
    with pytest.raises(ValueError):
        hilbert_spectrum(x, **args)


def test_rejects_3d_input():
    with pytest.raises(ValueError):
        hilbert_spectrum(np.zeros((2, 3, 4)), FS)


@pytest.mark.parametrize(
    "bad",
    [
        {"fs": 0.0},
        {"fmin": 5.0, "fmax": 5.0},
        {"n_freq": 0},
        {"trim": -1},
        {"trim": 32},
        {"power": 0.0},
        {"n_time": 0},
        {"n_time": 65},
    ],
)
def test_hilbert_spectrum_rejects_bad_arguments(bad):
    imf = np.cos(2 * np.pi * 4 * np.arange(64) / 64.0)
    with pytest.raises(ValueError):
        hilbert_spectrum(imf, **{"fs": 64.0, **bad})


def test_hilbert_spectrum_rejects_a_3d_array():
    with pytest.raises(ValueError):
        hilbert_spectrum(np.zeros((2, 2, 16)))


# ---------- found by mutation testing: edges no test pinned ----------

def test_a_frequency_equal_to_fmin_is_kept():
    assert hilbert_spectrum(np.ones(16), fmin=0.0).dropped == 0.0


def test_frequencies_are_binned_from_fmin():
    x = np.cos(2 * np.pi * 0.1 * np.arange(400))
    hs = hilbert_spectrum(x, fmin=0.05, fmax=0.25, n_freq=4, trim=50)  # bins of 0.05 from 0.05: 0.1 is in bin 1
    assert np.argmax(marginal_spectrum(hs)) == 1


def test_a_silent_signal_drops_nothing_and_divides_by_nothing():
    with np.errstate(all="raise"):
        assert hilbert_spectrum(np.zeros(16)).dropped == 0.0


def test_one_frequency_bin_and_the_largest_trim_are_accepted():
    x = np.cos(0.3 * np.arange(10))
    assert hilbert_spectrum(x, n_freq=1).spectrum.shape[0] == 1
    hilbert_spectrum(x, trim=4)  # 2 * 4 < 10
    with pytest.raises(ValueError, match="trim"):
        hilbert_spectrum(x, trim=5)
