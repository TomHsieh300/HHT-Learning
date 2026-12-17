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


def test_lists_are_accepted_like_arrays():
    np.testing.assert_array_equal(hilbert(GOOD.tolist()), hilbert(GOOD))
    np.testing.assert_array_equal(emd(GOOD.tolist()).imfs, emd(GOOD).imfs)


def test_spectrum_rejects_a_non_finite_imf():
    with pytest.raises(ValueError):
        hilbert_spectrum(np.r_[GOOD, np.nan])
