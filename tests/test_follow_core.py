"""What the compiled core promises beyond agreeing with the NumPy code: the same bits whatever the threads, and exact checks of its FFT.

The agreement with the reference is in tests/test_follow_rows.py, which runs every test on both backends.
"""

import numpy as np
import pytest

from hht import _core
from hht._kernels import FollowSettings, open_kernels

pytestmark = [
    pytest.mark.reference_only,  # it drives the core directly
    pytest.mark.skipif(not _core.available(), reason="compiled core not built (python -m hht._build_core)"),
]

SETTINGS = FollowSettings(5.0, 0.008, (0.004, 0.014), "continuity", 48)


def repeats_of(n, components=6, seed=0):
    count = 3 * (16000 // (components * n)) + 5  # several blocks even when a block must hold 16000 samples
    rng = np.random.default_rng(seed)
    t = 5.0 * np.arange(n)
    freqs = rng.uniform(0.002, 0.04, size=(count, components, 1))
    return np.cos(2 * np.pi * freqs * t + rng.uniform(0, 6, size=(count, components, 1))) + 0.1 * rng.normal(size=(count, components, n))


@pytest.mark.parametrize("n", [64, 250, 253, 844])
def test_follow_rows_are_identical_for_every_number_of_threads(n):
    rows = repeats_of(n)
    for rule in ("continuity", "energy"):
        with _core.CoreKernels(1) as one:
            base = one.follow_rows(rows, SETTINGS._replace(rule=rule))
        for jobs in (2, 3, 8, 40):  # more threads than blocks, and a count that does not divide the repeats
            with _core.CoreKernels(jobs) as many:
                got = many.follow_rows(rows, SETTINGS._replace(rule=rule))
            for a, b in zip(base, got):
                np.testing.assert_array_equal(a, b)


def test_analytic_rows_are_identical_for_every_number_of_threads():
    rows = repeats_of(250).reshape(-1, 250)
    with _core.CoreKernels(1) as one, _core.CoreKernels(7) as many:
        np.testing.assert_array_equal(one.analytic_rows(rows), many.analytic_rows(rows))


def test_a_repeat_gives_the_same_bits_alone_and_in_any_batch():
    rows = repeats_of(250)
    with _core.CoreKernels(1) as kernels:
        whole = kernels.follow_rows(rows, SETTINGS)
        for r in (0, 7, 22):
            one = kernels.follow_rows(rows[r : r + 1], SETTINGS)
            np.testing.assert_array_equal(whole.freq[r], one.freq[0])
            np.testing.assert_array_equal(whole.amp[r], one.amp[0])
        reversed_batch = kernels.follow_rows(rows[::-1], SETTINGS)
        np.testing.assert_array_equal(whole.freq[::-1], reversed_batch.freq)


def test_the_input_is_not_modified():
    rows = repeats_of(253)
    kept = rows.copy()
    with _core.CoreKernels(2) as kernels:
        kernels.follow_rows(rows, SETTINGS)
        kernels.analytic_rows(rows[0])
    np.testing.assert_array_equal(rows, kept)


@pytest.mark.parametrize("n", [1, 2, 3, 5, 7, 11, 13, 17, 31, 61, 127, 131, 509, 2503, 3000, 4099])
def test_the_fft_of_lengths_with_large_prime_factors_agrees_with_numpy(n):
    """Lengths with a prime factor above 5 go through Bluestein's algorithm; 2503 and 4099 are prime."""
    a = np.random.default_rng(n).normal(size=(2, n))
    z = _core.CoreKernels().analytic_rows(a)
    spectrum = np.fft.fft(a, axis=-1)
    weights = np.zeros(n)
    weights[0] = 1.0
    weights[1 : (n - 1) // 2 + 1] = 2.0
    if n % 2 == 0 and n > 1:
        weights[n // 2] = 1.0
    np.testing.assert_allclose(z, np.fft.ifft(spectrum * weights, axis=-1), rtol=0, atol=1e-11 * np.sqrt(n))


@pytest.mark.parametrize("n", [1, 2, 3, 7, 16, 64, 211, 250, 253, 500, 844, 2500])
def test_the_analytic_signal_of_silence_is_plus_zero_everywhere(n):
    """The sign of a zero decides atan2(0, -0) = pi: a silent row must have a constant phase, not a toggling one.

    The FFT of NumPy gives -0 for some lengths (211, 844); the core makes every zero +0.
    """
    z = _core.CoreKernels().analytic_rows(np.zeros((2, n)))
    assert not np.signbit(z.real).any() and not np.signbit(z.imag).any()


def test_a_status_of_the_core_that_the_bridge_does_not_know_is_still_an_error():
    with pytest.raises(ValueError, match="status -99"):
        _core._check(-99)
    with pytest.raises(ValueError, match="lag"):
        _core._check(-3)


def test_open_kernels_serves_the_core_when_asked(monkeypatch):
    monkeypatch.setenv("HHT_CORE", "1")
    with open_kernels(2) as kernels:
        assert isinstance(kernels, _core.CoreKernels)
