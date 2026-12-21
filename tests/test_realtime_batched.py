"""repeat_ceemd of docs/_realtime.py computes all repeats as batches on the kernels; the per-repeat loop is the oracle."""

import pathlib
import sys

import numpy as np
import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "docs"))

from _realtime import repeat_ceemd, repeat_ceemd_each  # noqa: E402


def qpo_window(n=250, dt=5.0, f=0.008, seed=0):
    """Ten cycles of an 8 mHz oscillation with noise: the shape of the 4 Hz window at 0.01 s, in the units of the band."""
    t = np.arange(n) * dt
    rng = np.random.default_rng(seed)
    return t, np.cos(2 * np.pi * f * t) + 0.5 * np.cos(2 * np.pi * 2 * f * t + 0.7) + rng.normal(0, 0.8, n)


@pytest.fixture
def threads(monkeypatch):
    def set_threads(n):
        monkeypatch.setenv("HHT_THREADS", str(n))

    return set_threads


def test_batched_repeats_agree_with_the_loop_over_repeats(threads):
    threads(3)
    t, x = qpo_window()
    ref = repeat_ceemd_each(x, t, 6, 4, seed=11)
    got = repeat_ceemd(x, t, 6, 4, seed=11)
    assert len(ref.freq) > 0
    assert got.failed == ref.failed and np.array_equal(got.indices, ref.indices)
    assert got.freq.shape == ref.freq.shape
    np.testing.assert_allclose(got.freq, ref.freq, rtol=0, atol=1e-8 * 0.008)
    np.testing.assert_allclose(got.amp, ref.amp, rtol=0, atol=1e-8)
    np.testing.assert_allclose(got.medians, ref.medians, rtol=0, atol=1e-10)


def test_batched_repeats_agree_in_aggregate_over_many_repeats(threads):
    """A decision at a rounding boundary may differ in one repeat; the mean and the spread over 40 do not."""
    threads(4)
    t, x = qpo_window(seed=3)
    ref, got = repeat_ceemd_each(x, t, 40, 4, seed=11), repeat_ceemd(x, t, 40, 4, seed=11)
    assert abs(got.failed - ref.failed) <= 1
    (m_ref, s_ref), (m_got, s_got) = ref.mean_std("freq"), got.mean_std("freq")
    assert np.abs(m_got - m_ref).max() < 2e-5  # Hz, against an 8e-3 Hz oscillation
    assert np.abs(s_got - s_ref).max() < 2e-5


def test_batched_repeats_are_identical_for_every_thread_count(threads):
    t, x = qpo_window(seed=5)
    threads(1)
    one = repeat_ceemd(x, t, 21, 4, seed=11)
    for n in (2, 5, 8):
        threads(n)
        many = repeat_ceemd(x, t, 21, 4, seed=11)
        assert many.failed == one.failed
        for a, b in zip(one[:4], many[:4]):
            np.testing.assert_array_equal(a, b)


def test_a_repeat_does_not_depend_on_the_batch_it_is_computed_in(monkeypatch):
    import _realtime

    t, x = qpo_window(seed=2)
    whole = repeat_ceemd(x, t, 9, 3, seed=4)
    monkeypatch.setattr(_realtime, "CHUNK", 2)
    parts = repeat_ceemd(x, t, 9, 3, seed=4)
    np.testing.assert_array_equal(whole.freq, parts.freq)
    np.testing.assert_array_equal(whole.indices, parts.indices)


@pytest.mark.parametrize("rule", ["continuity", "energy"])
@pytest.mark.parametrize("post", [True, False])
def test_batched_repeats_keep_the_rule_and_the_post_flag(rule, post):
    t, x = qpo_window(seed=7)
    ref = repeat_ceemd_each(x, t, 4, 4, seed=11, rule=rule, post=post)
    got = repeat_ceemd(x, t, 4, 4, seed=11, rule=rule, post=post)
    assert got.failed == ref.failed and np.array_equal(got.indices, ref.indices)
    np.testing.assert_allclose(got.freq, ref.freq, rtol=0, atol=1e-10)


def test_repeats_with_no_imf_in_the_band_are_counted_as_failed():
    t, x = np.arange(250) * 5.0, np.zeros(250)  # every component is zero: median frequency 0 Hz, outside the band
    got = repeat_ceemd(x, t, 5, 4, seed=11)
    assert got.failed == 5 and got.freq.shape == (0, 250) and got.amp.shape == (0, 250) and got.medians.size == 0


def test_a_window_the_ensemble_would_reject_is_rejected():
    t, x = qpo_window()
    x[10] = np.nan
    with pytest.raises(ValueError):
        repeat_ceemd(x, t, 3, 4, seed=11)


@pytest.mark.parametrize("repeat", [repeat_ceemd, repeat_ceemd_each])
@pytest.mark.parametrize("lag", [1, 0, -4])
def test_a_lag_that_cannot_give_a_frequency_is_refused_by_both_versions(repeat, lag):
    """A difference over fewer than 2 samples is 0 / 0: the batched version and the loop over repeats both say so."""
    t, x = qpo_window()
    with pytest.raises(ValueError, match="lag"):
        repeat(x, t, 2, 3, lag=lag, seed=1)


@pytest.mark.parametrize("repeat", [repeat_ceemd, repeat_ceemd_each])
@pytest.mark.parametrize(
    ("change", "text"),
    [
        ({"repeats": 0}, "repeats must be at least 1"),
        ({"n_ensemble": 0}, "n_ensemble must be at least 1"),
        ({"rule": "loudest"}, "rule must be one of"),
        ({"t": np.arange(250) ** 1.01}, "t must be evenly spaced"),
    ],
)
def test_arguments_either_version_cannot_use_are_refused_by_both(repeat, change, text):
    """The loop over repeats is the oracle of the batched version, so both accept and refuse the same calls."""
    t, x = qpo_window()
    args = {"x": x, "t": t, "repeats": 2, "n_ensemble": 3, "seed": 1} | change
    with pytest.raises(ValueError, match=text):
        repeat(**args)
