"""follow_rows and analytic_rows of the kernels: the Hilbert transform, the choice of the IMF to follow and its frequency.

The oracle is the per-repeat code of docs/_realtime.py (select_imf, instantaneous_frequency, phase_rate), which does
one component at a time through the public API. The kernels do all repeats and components of a batch at once.
"""

import pathlib
import sys

import numpy as np
import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "docs"))

from _realtime import BAND, START, phase_rate, select_imf  # noqa: E402
from hht import instantaneous_frequency  # noqa: E402
from hht._kernels import FollowSettings, open_kernels  # noqa: E402

DT = 5.0  # s: the band 0.004-0.014 Hz is 0.02-0.07 cycles per sample
TOLERANCE_HZ = 1e-12  # the oracle and the kernels differ by rounding of the FFT only


@pytest.fixture
def kernels():
    with open_kernels(1) as k:
        yield k


def settings(**kw):
    return FollowSettings(**{"dt": DT, "reference": START, "band": BAND, "rule": "continuity", "lag": 48, **kw})


def tone(n, f, phase=0.0, amplitude=1.0):
    return amplitude * np.cos(2 * np.pi * f * DT * np.arange(n) + phase)


def stack(repeats=5, n=250, seed=0, frequencies=(0.04, 0.012, 0.0085, 0.006, 0.002)):
    """(repeats, components, n): a tone per component with a random phase, amplitude and a little noise."""
    rng = np.random.default_rng(seed)
    rows = np.empty((repeats, len(frequencies), n))
    for r in range(repeats):
        for c, f in enumerate(frequencies):
            rows[r, c] = tone(n, f * (1 + 0.1 * rng.normal()), rng.uniform(0, 6), rng.uniform(0.5, 2)) + 0.02 * rng.normal(size=n)
    return rows


def oracle(rows, s):
    """The same answer, one repeat and one component at a time through the public functions."""
    out = []
    for imfs in rows:
        k, _ = select_imf(imfs, s.dt, s.reference, s.band, s.rule)
        if k is None:
            out.append(None)
            continue
        inst = instantaneous_frequency(imfs[k], 1 / s.dt)
        freq = phase_rate(inst.phase, s.dt, s.lag)
        out.append((k, freq, inst.amplitude, float(np.median(freq))))
    return out


def assert_follows_oracle(kernels, rows, s):
    got, want = kernels.follow_rows(rows, s), oracle(rows, s)
    assert got.found.tolist() == [w is not None for w in want]
    for r, w in enumerate(want):
        if w is None:
            continue
        k, freq, amp, median = w
        assert got.component[r] == k
        np.testing.assert_allclose(got.freq[r], freq, rtol=0, atol=TOLERANCE_HZ)
        np.testing.assert_allclose(got.amp[r], amp, rtol=0, atol=1e-10)
        assert abs(got.medians[r] - median) < TOLERANCE_HZ
    return got


# ---------- against the oracle ----------

@pytest.mark.parametrize("rule", ["continuity", "energy"])
@pytest.mark.parametrize("n", [8, 31, 64, 250, 253])
def test_follow_rows_agree_with_the_per_repeat_functions(kernels, rule, n):
    assert_follows_oracle(kernels, stack(n=n, seed=n), settings(rule=rule, lag=min(48, n)))


def test_follow_rows_reference_frequency_decides_between_neighbouring_components(kernels):
    rows = stack(frequencies=(0.012, 0.0085, 0.006, 0.002))
    low = assert_follows_oracle(kernels, rows, settings(reference=0.0058))
    high = assert_follows_oracle(kernels, rows, settings(reference=0.0125))
    assert (low.component != high.component).all()


def test_the_most_energetic_component_of_the_band_wins_under_the_energy_rule(kernels):
    rows = np.stack([tone(250, 0.012, amplitude=1.0), tone(250, 0.0085, amplitude=3.0), tone(250, 0.006, amplitude=2.0)])[None]
    assert kernels.follow_rows(rows, settings(rule="energy")).component[0] == 1


@pytest.mark.parametrize("rule", ["whatever", "enrgy", "", "Continuity", None])
def test_a_rule_that_is_neither_continuity_nor_energy_is_refused(kernels, rule):
    with pytest.raises(ValueError, match="rule"):
        kernels.follow_rows(stack(seed=3), settings(rule=rule))


# ---------- the decisions at the edges ----------

def test_two_identical_components_in_the_band_give_the_first(kernels):
    both = tone(250, 0.0085)
    rows = np.stack([tone(250, 0.04), both, both.copy(), tone(250, 0.002)])[None]
    for rule in ("continuity", "energy"):
        assert kernels.follow_rows(rows, settings(rule=rule)).component[0] == 1


def band_edge(kernels, rows, side):
    """The median frequency that decides the choice, found by bisection on one edge of the band: the last edge that still holds it."""
    holds = lambda edge: kernels.follow_rows(rows, settings(band=(edge, 0.014) if side == "low" else (0.004, edge))).found[0]
    inside, outside = (0.004, 0.014) if side == "low" else (0.014, 0.004)
    while np.nextafter(inside, outside) != outside:
        middle = 0.5 * (inside + outside)
        inside, outside = (middle, outside) if holds(middle) else (inside, middle)
    return inside


def test_a_band_that_ends_exactly_at_the_median_still_holds_it(kernels):
    rows = stack(repeats=1, seed=4, frequencies=(0.04, 0.0085, 0.002))
    low, high = band_edge(kernels, rows, "low"), band_edge(kernels, rows, "high")
    assert low == high  # one number decides: the lower edge may touch it from below, the upper from above
    assert kernels.follow_rows(rows, settings(band=(low, low))).found[0]  # a band of one frequency
    assert not kernels.follow_rows(rows, settings(band=(np.nextafter(low, 1), 0.014))).found[0]
    assert not kernels.follow_rows(rows, settings(band=(0.004, np.nextafter(low, 0)))).found[0]


def test_repeats_without_a_component_in_the_band_are_not_found_and_are_zero(kernels):
    rows = stack(repeats=3, frequencies=(0.04, 0.002))
    got = kernels.follow_rows(rows, settings())
    assert not got.found.any()
    assert not got.freq.any() and not got.amp.any() and not got.medians.any() and not got.component.any()
    assert got.freq.shape == (3, 250)


@pytest.mark.parametrize("n", [64, 211, 250, 844])
def test_zero_components_are_not_in_the_band(kernels, n):
    """Also where the FFT of NumPy returns negative zeros for a silent row (211, 844): its phase must not look like a signal."""
    rows = np.zeros((2, 4, n))
    rows[1, 2] = tone(n, 0.0085)
    got = kernels.follow_rows(rows, settings(lag=8))
    assert got.found.tolist() == [False, True] and got.component[1] == 2


def test_found_and_missing_repeats_in_one_batch_keep_their_slots(kernels):
    rows = stack(repeats=4, seed=9)
    rows[2] = tone(250, 0.04)  # no component in the band
    got = assert_follows_oracle(kernels, rows, settings())
    assert got.found.tolist() == [True, True, False, True]
    assert not got.freq[2].any()


@pytest.mark.parametrize("lag", [2, 3, 10, 249, 250, 1000])
def test_every_lag_from_two_up_is_the_oracles(kernels, lag):
    assert_follows_oracle(kernels, stack(repeats=2, seed=lag), settings(lag=lag))


@pytest.mark.parametrize("lag", [-3, 0, 1])
def test_a_lag_below_two_is_refused(kernels, lag):
    with pytest.raises(ValueError, match="lag"):
        kernels.follow_rows(stack(repeats=1), settings(lag=lag))


@pytest.mark.parametrize("n", [2, 3])
def test_the_shortest_windows_the_phase_can_be_differentiated_over(kernels, n):
    rows = np.random.default_rng(n).normal(size=(3, 2, n))
    got = kernels.follow_rows(rows, settings(band=(-1e9, 1e9), lag=2))
    assert got.found.all() and got.freq.shape == (3, n)
    assert_follows_oracle(kernels, rows, settings(band=(-1e9, 1e9), lag=2))


def test_an_empty_batch_gives_empty_arrays(kernels):
    got = kernels.follow_rows(np.empty((0, 3, 50)), settings())
    assert got.found.shape == (0,) and got.freq.shape == (0, 50) and got.amp.shape == (0, 50)


@pytest.mark.parametrize("shape", [(5, 3), (1, 2, 1), (2, 0, 10)])
def test_input_that_cannot_be_followed_is_refused(kernels, shape):
    with pytest.raises(ValueError):
        kernels.follow_rows(np.zeros(shape), settings())


def test_non_contiguous_and_integer_input_are_taken_as_float64(kernels):
    rows = stack(repeats=3, n=100)
    strided = np.asfortranarray(rows)
    np.testing.assert_array_equal(kernels.follow_rows(strided, settings()).freq, kernels.follow_rows(rows, settings()).freq)
    assert kernels.follow_rows(np.round(rows * 100).astype(int), settings()).freq.dtype == np.float64


# ---------- properties ----------

def test_the_frequency_of_a_tone_on_a_bin_of_the_fft_is_its_frequency_everywhere(kernels):
    """11 whole cycles in 250 samples of 5 s: 0.0088 Hz, no end effect."""
    rows = np.stack([tone(250, 0.04), tone(250, 11 / (250 * DT), phase=1.3)])[None]
    got = kernels.follow_rows(rows, settings())
    assert got.component[0] == 1
    np.testing.assert_allclose(got.freq[0], 0.0088, rtol=0, atol=1e-10)
    np.testing.assert_allclose(got.amp[0], 1.0, rtol=0, atol=1e-10)


def test_scaling_and_negating_the_signal_does_not_change_the_frequency(kernels):
    rows = stack(seed=12)
    base = kernels.follow_rows(rows, settings(rule="continuity"))
    for scale in (3.7, -1.0):
        got = kernels.follow_rows(scale * rows, settings(rule="continuity"))
        np.testing.assert_array_equal(got.component, base.component)
        np.testing.assert_allclose(got.freq, base.freq, rtol=0, atol=1e-12)
        np.testing.assert_allclose(got.amp, abs(scale) * base.amp, rtol=1e-12)


def test_the_repeats_of_a_batch_do_not_influence_each_other(kernels):
    rows = stack(repeats=6, seed=21)
    whole = kernels.follow_rows(rows, settings())
    for r in range(len(rows)):
        one = kernels.follow_rows(rows[r : r + 1], settings())
        np.testing.assert_array_equal(whole.freq[r], one.freq[0])
        np.testing.assert_array_equal(whole.amp[r], one.amp[0])


# ---------- the analytic signal ----------

def reference_analytic(a):
    n = a.shape[-1]
    weights = np.zeros(n)
    weights[0] = 1.0
    if n % 2 == 0:
        weights[n // 2] = 1.0
        weights[1 : n // 2] = 2.0
    else:
        weights[1 : (n + 1) // 2] = 2.0
    return np.fft.ifft(np.fft.fft(a, axis=-1) * weights, axis=-1)


SIZES = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 15, 16, 17, 25, 30, 49, 64, 97, 100, 121, 210, 211, 250, 253, 500, 844, 1000, 2500]


@pytest.mark.parametrize("n", SIZES)
def test_the_analytic_signal_is_the_one_numpy_computes(kernels, n):
    a = np.random.default_rng(n).normal(size=(3, n))
    got = kernels.analytic_rows(a)
    assert got.dtype == np.complex128 and got.shape == a.shape
    np.testing.assert_allclose(got, reference_analytic(a), rtol=0, atol=1e-11 * max(1.0, np.sqrt(n)))


@pytest.mark.parametrize("n", [16, 50, 211, 250, 844])
def test_the_analytic_signal_has_the_signal_as_real_part_and_no_negative_frequencies(kernels, n):
    a = np.random.default_rng(n).normal(size=(2, n))
    z = kernels.analytic_rows(a)
    np.testing.assert_allclose(z.real, a, rtol=0, atol=1e-11)
    spectrum = np.fft.fft(z, axis=-1)
    assert np.abs(spectrum[:, n // 2 + 1 :]).max() < 1e-9 * n


@pytest.mark.parametrize("n", [9, 12, 250, 211])
def test_the_hilbert_transform_of_a_cosine_on_the_grid_is_the_sine(kernels, n):
    k = np.arange(n)
    z = kernels.analytic_rows(np.cos(2 * np.pi * 3 * k / n)[None])
    np.testing.assert_allclose(z.imag[0], np.sin(2 * np.pi * 3 * k / n), rtol=0, atol=1e-12)


def test_analytic_rows_of_nothing_and_of_zero_length(kernels):
    assert kernels.analytic_rows(np.empty((0, 10))).shape == (0, 10)
    with pytest.raises(ValueError):
        kernels.analytic_rows(np.empty((2, 0)))
    with pytest.raises(ValueError):
        kernels.analytic_rows(np.zeros(5))


@pytest.mark.parametrize("dt", [0.0, -5.0, float("nan"), float("inf")])
def test_a_sample_spacing_that_is_not_positive_and_finite_is_refused(kernels, dt):
    with pytest.raises(ValueError, match="dt"):
        kernels.follow_rows(stack(repeats=1), settings(dt=dt))


def test_a_sample_spacing_below_one_is_followed(kernels):
    """Times in seconds at 100 Hz: dt = 0.01."""
    rows = np.cos(2 * np.pi * 10 * 0.01 * np.arange(100))[None, None, :]
    got = kernels.follow_rows(rows, FollowSettings(0.01, 10.0, (5.0, 15.0), "continuity", 4))
    assert got.found[0] and abs(got.medians[0] - 10) < 0.5


def test_a_batch_without_components_is_refused_by_name(kernels):
    with pytest.raises(ValueError, match="at least one component"):
        kernels.follow_rows(np.zeros((1, 0, 100)), FollowSettings(0.01, 10.0, (5.0, 15.0), "continuity", 4))
