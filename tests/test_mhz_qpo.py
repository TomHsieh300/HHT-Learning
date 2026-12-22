"""Pins for docs/_mhz_qpo.py (the analysis of the real 4U 1636-53 light curves) and docs/xmm_lightcurves.py (how they were made)."""

import pathlib
import sys

import numpy as np
import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "docs"))

import _mhz_qpo as q  # noqa: E402
import xmm_lightcurves as xmm  # noqa: E402

T = (np.arange(4000) + 0.5) * q.DT


@pytest.mark.parametrize("name", q.SEGMENTS)
@pytest.mark.parametrize("shift", range(q.SHIFTS))
def test_a_segment_has_the_whole_interval_and_no_burst_or_dropout(name, shift):
    _, start, stop = q.SEGMENTS[name]
    t, x = q.segment(name, shift)
    assert abs(t.size * q.DT - (stop - start)) < 2 * q.DT
    np.testing.assert_allclose(np.diff(t), q.DT)
    assert x.max() < 1.4 * np.median(x)
    assert x.min() > 0.7 * np.median(x)


def test_moving_the_bins_keeps_the_photons():
    a, b = (q.load("obs1", s)[1] for s in (0, 3))
    assert abs(a.sum() - b.sum()) * q.DT < 1000
    assert not np.array_equal(a, b)


def test_lomb_scargle_finds_a_tone_and_its_expected_power():
    rng = np.random.default_rng(0)
    x = 400 + 10 * np.cos(2 * np.pi * 0.008 * T) + 5 * rng.standard_normal(T.size)
    f = np.arange(0.004, 0.014, 5e-5)
    p = q.lomb_scargle(T, x, f)
    assert f[p.argmax()] == pytest.approx(0.008)
    assert p.max() == pytest.approx(T.size * 10**2 / 4 / x.var(), rel=0.1)


def test_lomb_scargle_does_not_need_even_sampling():
    keep = np.random.default_rng(1).random(T.size) < 0.6
    f = np.arange(0.004, 0.014, 5e-5)
    p = q.lomb_scargle(T[keep], np.cos(2 * np.pi * 0.0071 * T[keep]), f)
    assert f[p.argmax()] == pytest.approx(0.0071)


def test_hermite_passes_through_its_knots_and_does_not_overshoot():
    xk, yk = np.array([0, 10, 20, 30]), np.array([1.0, 1.0, 5.0, 5.0])
    y = q.hermite(xk, yk, np.arange(31))
    np.testing.assert_allclose(y[xk], yk)
    assert y.min() > 1 - 1e-12 and y.max() < 5 + 1e-12


def test_normalised_hilbert_recovers_an_amplitude_and_a_frequency_that_vary():
    a = 5 + np.cos(2 * np.pi * T / 3000)
    f = 0.008 + 0.001 * np.sin(2 * np.pi * T / 4000)
    amplitude, frequency, phase = q.normalised_hilbert(a * np.cos(2 * np.pi * np.cumsum(f) * q.DT))
    inner = slice(200, -200)
    np.testing.assert_allclose(amplitude[inner], a[inner], rtol=0.02)
    np.testing.assert_allclose(frequency[inner], f[inner], atol=2e-4)
    np.testing.assert_allclose(np.gradient(phase)[inner] / (2 * np.pi * q.DT), frequency[inner])


@pytest.mark.parametrize("setting", [q.PAPER, q.WIDE])
def test_the_components_add_up_to_the_light_curve_without_its_trend(setting):
    rng = np.random.default_rng(2)
    x = 400 + 10 * np.cos(2 * np.pi * 0.008 * T[:1500]) + 17 * rng.standard_normal(1500)
    c = q.components(x, 3, setting)
    assert np.std(x - c.sum(0)) < 0.3 * np.std(x)
    np.testing.assert_array_equal(c, q.components(x, 3, setting))


def test_repeats_do_not_depend_on_the_number_of_processes():
    x = 400 + 12 * np.cos(2 * np.pi * 0.008 * T[:900]) + 5 * np.random.default_rng(4).standard_normal(900)
    with q.workers(2) as pool:
        a = q.repeat([x], 0.008, q.WIDE, 4, 1, pool)[0]
    b = q.repeat([x], 0.008, q.WIDE, 4, 1)[0]
    np.testing.assert_array_equal(a.frequency, b.frequency)
    assert np.median(a.frequency) == pytest.approx(0.008, abs=5e-4)
    assert q.lower_limit(a) < a.amplitude.mean()


def test_fold_gives_back_the_profile_of_a_signal_at_its_own_phase():
    phase = 2 * np.pi * 0.008 * T
    centre = 2 * np.pi * (np.arange(20) + 0.5) / 20
    mean, error = q.fold(3 + np.cos(phase), phase, np.ones(T.size, bool))
    np.testing.assert_allclose(mean, 3 + np.cos(centre), atol=0.02)
    assert np.all(error < 0.02)


def test_binning_drops_nothing_inside_the_bins():
    times = np.sort(np.random.default_rng(5).uniform(1000, 1100, 5000))
    counts = xmm.bin_counts(times)
    assert counts.shape[0] == q.SHIFTS
    first = np.count_nonzero(times < times[0] + counts.shape[1] * q.DT)
    assert counts[0].sum() == first


def test_the_barycentric_delay_is_a_light_travel_time():
    pytest.importorskip("astropy")
    year = np.linspace(0, 365.25 * 86400, 400)
    d = xmm.barycentric_delay(year, 54000.0, 250.231251, -53.7513889)
    # the source is 31 degrees from the ecliptic: 499 s times cos(31 deg), and a few seconds for the Sun's own motion
    assert 420 < d.max() < 440 and -440 < d.min() < -420
