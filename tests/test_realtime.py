"""Pins for the teaching helpers of docs/_realtime.py (sliding-window HHT of a drifting mHz QPO).

Tolerances are wide on purpose: the default suite also runs on Linux, and an EMD can differ in its last bits there.
Neither the number of IMFs nor a particular random draw is asserted.
"""

from __future__ import annotations

import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "docs"))

from _realtime import DT, fir_phase, follow, lag_errors, phase_only_errors, phase_rate, pool, select_imf, simulate, track  # noqa: E402


def test_simulated_noise_ratio_is_the_requested_one():
    """sigma/a = 1/(a sqrt(N)): the Poisson spread of a bin over the amplitude of the fundamental in it."""
    t, rate, f, clean = simulate(ratio=2.0, amplitude=0.05, harmonic=0.0, seed=3)
    counts = rate * DT
    n_bar = np.mean(clean * DT)
    assert abs(np.sqrt(n_bar) / (0.05 * n_bar) - 2.0) < 1e-4
    assert abs(np.std(counts - clean * DT) / np.sqrt(n_bar) - 1.0) < 0.05  # Poisson: variance = mean


def test_simulated_frequency_drifts_down_linearly_from_start_to_end():
    t, _, f, _ = simulate(f_start=0.0095, f_end=0.0060)
    assert abs(f[0] - 0.0095) < 2e-5 and abs(f[-1] - 0.0060) < 2e-5
    assert np.all(np.diff(f) < 0)


def test_phase_rate_of_a_constant_frequency_is_that_frequency_everywhere_including_the_ends():
    t = np.arange(600) * DT
    phase = 2 * np.pi * 0.008 * t
    assert np.allclose(phase_rate(phase, DT, 48), 0.008, rtol=1e-9)


def test_phase_rate_at_the_newest_sample_averages_the_last_half_lag_so_it_trails_a_drift():
    """At the end only the past exists: the value is the mean frequency over the last lag/2 samples."""
    n, lag = 800, 48
    t = np.arange(n) * DT
    f = 0.009 - 1e-6 * t  # drifting down, Hz
    phase = 2 * np.pi * np.cumsum(f) * DT
    est = phase_rate(phase, DT, lag)
    assert est[-1] > f[-1]  # the estimate is the average over the past, where the frequency was higher
    assert abs(est[-1] - f[-1 - lag // 4]) < 2e-5  # i.e. about the true frequency lag/4 samples earlier
    assert abs(est[n // 2] - f[n // 2]) < 2e-6  # in the interior it is centred


def test_select_imf_picks_the_band_component_nearest_the_previous_median_and_none_without_one():
    t = np.arange(1200) * DT
    imfs = np.array([np.cos(2 * np.pi * 0.2 * t), np.cos(2 * np.pi * 0.006 * t), np.cos(2 * np.pi * 0.011 * t), np.cos(2 * np.pi * 0.0008 * t)])
    assert select_imf(imfs, DT, previous=0.0065)[0] == 1
    assert select_imf(imfs, DT, previous=0.0105)[0] == 2
    assert select_imf(imfs[[0, 3]], DT)[0] is None


def test_energy_rule_follows_the_more_energetic_band_component_whatever_the_previous_one():
    t = np.arange(1200) * DT
    imfs = np.array([0.3 * np.cos(2 * np.pi * 0.006 * t), np.cos(2 * np.pi * 0.011 * t)])
    assert select_imf(imfs, DT, previous=0.006, rule="energy")[0] == 1
    assert select_imf(imfs, DT, previous=0.006)[0] == 0


def test_track_finds_a_clean_drifting_oscillation_in_a_window_with_low_error():
    t, _, f, clean = simulate(ratio=0.05, harmonic=0.0, seed=1)  # almost noise-free
    e, w = 5000, 1125
    freq, median = track(clean[e - w : e], t[e - w : e], "EMD", lag=48, previous=None)
    assert freq is not None and 0.006 < median < 0.009
    assert abs(freq[w // 2] - f[e - w + w // 2]) < 5e-4  # in the middle of the window, to 0.5 mHz


def test_follow_gives_the_envelope_that_track_leaves_out_and_the_same_frequency():
    t, _, _, clean = simulate(ratio=0.05, harmonic=0.0, seed=1)
    e, w = 5000, 1125
    freq, amp, median = follow(clean[e - w : e], t[e - w : e], "EMD", lag=48)
    freq2, median2 = track(clean[e - w : e], t[e - w : e], "EMD", lag=48)
    assert np.array_equal(freq, freq2) and median == median2
    assert amp.shape == freq.shape and np.all(amp > 0)
    assert 0.5 < np.median(amp) / (0.05 * np.mean(clean)) < 1.5  # about the amplitude of the fundamental


def test_lag_errors_and_pool_give_the_rms_of_the_requested_samples():
    t = np.arange(100) * DT
    f_true = np.full(100, 0.008)
    sig = (t, None, f_true, None)
    runs = [(100, np.full(100, 0.009), 0.0), (100, None, 0.0)]  # the second window found nothing
    sq, n = lag_errors(sig, runs, [0.0, 10 * DT])
    assert np.allclose(n, [1, 1])
    assert np.allclose(pool([(sq, n), (sq, n)]), 1.0)  # 1 mHz in both lags


def test_hilbert_alone_has_a_large_error_at_the_window_end_even_without_noise_and_it_falls_with_the_lag():
    """No noise, no EMD: the end effect of the transform and of the one-sided difference is the whole error."""
    sigs = [simulate(ratio=1.0, harmonic=0.0, seed=0)]
    err = phase_only_errors(sigs, 1125.0, [0.0, 125.0, 500.0])
    assert err[0] > 2.0 and err[1] < 0.6 and err[2] < 0.4  # mHz


def test_fir_phase_is_exact_away_from_the_ends_and_has_no_end_effect_beyond_its_latency():
    n, taps = 1200, 94
    t = np.arange(n) * DT
    x = np.cos(2 * np.pi * 0.008 * t)
    phase = fir_phase(x, taps)
    inner = slice(2 * taps, n - 2 * taps)
    assert np.allclose(np.diff(phase)[inner], 2 * np.pi * 0.008 * DT, rtol=0.05)
    sigs = [simulate(ratio=1.0, harmonic=0.0, seed=0)]
    err = phase_only_errors(sigs, 1125.0, [(94 + 24) * DT, 500.0], taps=94)
    assert np.all(err < 0.3)  # mHz, from the latency (94 samples) plus half the difference on
