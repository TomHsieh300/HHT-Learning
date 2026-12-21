"""Every entry point rejects the same bad inputs the same way."""

import numpy as np
import pytest

from hht import analytic_signal, ceemdan, eemd, emd, hilbert, hilbert_spectrum, instantaneous_frequency

GOOD = np.sin(np.arange(64) / 4.0)

SIGNAL_FUNCTIONS = [emd, eemd, ceemdan, hilbert, analytic_signal, instantaneous_frequency]


@pytest.mark.parametrize("fn", SIGNAL_FUNCTIONS)
@pytest.mark.parametrize(
    "bad",
    [np.zeros((4, 16)), np.r_[GOOD, np.nan], np.r_[GOOD, np.inf]],
    ids=["2d", "nan", "inf"],
)
def test_bad_signals_are_value_errors(fn, bad):
    with pytest.raises(ValueError):
        fn(bad)


@pytest.mark.parametrize("fn", [hilbert, analytic_signal, instantaneous_frequency])
def test_transform_needs_two_samples(fn):
    with pytest.raises(ValueError, match="at least 2"):
        fn([1.0])


@pytest.mark.parametrize("fn", [emd, eemd, ceemdan])
def test_times_must_match_the_signal(fn):
    with pytest.raises(ValueError, match="same shape"):
        fn(GOOD, t=np.arange(GOOD.size + 1.0))


@pytest.mark.parametrize("fn", [emd, eemd, ceemdan])
@pytest.mark.parametrize(
    ("times", "text"),
    [
        (np.r_[np.arange(GOOD.size - 1.0), np.nan], "t contains NaN or inf"),
        (np.r_[np.arange(GOOD.size - 1.0), np.inf], "t contains NaN or inf"),
        (np.arange(GOOD.size, 0.0, -1.0), "t must be strictly increasing"),
        (np.r_[np.arange(GOOD.size - 1.0), GOOD.size - 2.0], "t must be strictly increasing"),
    ],
    ids=["nan", "inf", "decreasing", "repeated"],
)
def test_times_must_be_finite_and_strictly_increasing(fn, times, text):
    with pytest.raises(ValueError, match=text):
        fn(GOOD, t=times)


def test_lists_are_accepted_like_arrays():
    np.testing.assert_array_equal(hilbert(GOOD.tolist()), hilbert(GOOD))
    np.testing.assert_array_equal(emd(GOOD.tolist()).imfs, emd(GOOD).imfs)


def test_spectrum_rejects_a_non_finite_imf():
    with pytest.raises(ValueError):
        hilbert_spectrum(np.r_[GOOD, np.nan])


@pytest.mark.parametrize(
    ("call", "text"),
    [
        (lambda: emd(GOOD, stopping="x"), "stopping must be 'sd' or 'rilling'"),
        (lambda: emd(GOOD, boundary="x"), "boundary must be 'mirror' or 'none'"),
        (lambda: emd(GOOD, interpolation="x"), "interpolation must be 'cubic' or 'linear'"),
        (lambda: emd(GOOD, stopping="rilling", theta1=0.0), "theta1 and theta2 must be positive"),
        (lambda: emd(GOOD, stopping="rilling", alpha=2.0), r"alpha must be in \[0, 1\]"),
        (lambda: eemd(GOOD, n_ensemble=0), "n_ensemble must be at least 1"),
        (lambda: eemd(GOOD, noise_std=-1.0), "noise_std must be finite and non-negative"),
        (lambda: eemd(GOOD, noise_std=np.inf), "noise_std must be finite and non-negative"),
        (lambda: ceemdan(GOOD, noise_std=np.nan), "noise_std must be finite and non-negative"),
        (lambda: eemd(GOOD, n_ensemble=2, noise_std=1e200), "noise_std is too large"),
        (lambda: ceemdan(GOOD, n_ensemble=2, noise_std=1e200), "noise_std is too large"),
        (lambda: emd(GOOD, sd_threshold=np.nan), "sd_threshold must be finite and non-negative"),
        (lambda: emd(GOOD, sd_threshold=-1.0), "sd_threshold must be finite and non-negative"),
        (lambda: eemd(GOOD, sd_threshold=np.inf), "sd_threshold must be finite and non-negative"),
        (lambda: ceemdan(GOOD, sd_threshold=-0.1), "sd_threshold must be finite and non-negative"),
        (lambda: eemd(GOOD, max_imfs=0), "max_imfs must be at least 1"),
        (lambda: instantaneous_frequency(GOOD, fs=0.0), "fs must be positive"),
    ],
)
def test_errors_say_what_is_wrong(call, text):
    with pytest.raises(ValueError, match=text):
        call()


# EMD does not depend on the units of x or of t: scaling either by a constant scales the IMFs
# (or leaves them alone). The arithmetic must not overflow or underflow on the way.
UNITS_X = np.sin(np.arange(200) * 0.7) + np.sin(np.arange(200) * 0.05)
DECOMPOSERS = {
    "emd": lambda x, t=None: emd(x, t),
    "eemd": lambda x, t=None: eemd(x, t, n_ensemble=3, seed=1),
    "ceemdan": lambda x, t=None: ceemdan(x, t, n_ensemble=3, seed=1),
}


@pytest.mark.parametrize("name", DECOMPOSERS)
def test_a_power_of_two_amplitude_scales_the_result_exactly(name):
    run = DECOMPOSERS[name]
    base, big = run(UNITS_X), run(UNITS_X * 2.0**600)
    np.testing.assert_array_equal(big.imfs, base.imfs * 2.0**600)
    np.testing.assert_array_equal(big.residue, base.residue * 2.0**600)


@pytest.mark.parametrize("name", DECOMPOSERS)
@pytest.mark.parametrize("amplitude", [1e-300, 1e200, 1e300])
def test_extreme_amplitudes_decompose_like_unit_ones(name, amplitude):
    run = DECOMPOSERS[name]
    base, scaled = run(UNITS_X), run(UNITS_X * amplitude)
    assert scaled.imfs.shape == base.imfs.shape
    np.testing.assert_allclose(scaled.imfs / amplitude, base.imfs, atol=1e-9)


@pytest.mark.parametrize("name", DECOMPOSERS)
@pytest.mark.parametrize("spacing", [1e-320, 1e-300, 1e-100, 1e200, 1e300])
def test_extreme_sample_spacings_decompose_like_unit_ones(name, spacing):
    run = DECOMPOSERS[name]
    base, scaled = run(UNITS_X), run(UNITS_X, np.arange(UNITS_X.size) * spacing)
    assert scaled.imfs.shape == base.imfs.shape
    np.testing.assert_allclose(scaled.imfs, base.imfs, atol=1e-9)
