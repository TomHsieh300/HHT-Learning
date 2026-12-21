"""Pins for the teaching helpers of docs/_realtime.py (sliding-window HHT of a drifting mHz QPO).

Tolerances are wide on purpose: the default suite also runs on Linux, and an EMD can differ in its last bits there.
Neither the number of IMFs nor a particular random draw is asserted.
"""

from __future__ import annotations

import pathlib
import sys

import numpy as np
import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "docs"))

from _realtime import (  # noqa: E402
    DT,
    Repeats,
    decompose,
    fir_phase,
    follow,
    lag_errors,
    phase_only_errors,
    phase_rate,
    pool,
    postprocess,
    repeat_ceemd,
    repeat_stats,
    repeat_updates,
    select_imf,
    simulate,
    track,
)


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


def test_select_imf_refuses_a_rule_it_does_not_know():
    with pytest.raises(ValueError, match="rule must be one of"):
        select_imf(np.zeros((2, 64)), 1.0, rule="loudest")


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


def _window(n=400, seed=1):
    t, rate, f, clean = simulate(ratio=1.0, seed=seed)
    return t[:n], rate[:n], f[:n]


def test_decompose_ceemd_differs_from_eemd_and_reconstructs_the_window():
    t, x, _ = _window()
    ceemd = decompose(x, t, "CEEMD", n_ensemble=4, seed=0)
    eemd_ = decompose(x, t, "EEMD", n_ensemble=4, seed=0)
    assert ceemd.shape[1] == len(x) and not np.allclose(ceemd[0], eemd_[0])
    assert np.allclose(decompose(x, t, "CEEMD", n_ensemble=4, seed=0), ceemd)  # same seed, same result


def test_postprocess_leaves_true_imfs_alone_and_keeps_the_shape():
    t = np.arange(600) * DT
    fast, slow = np.cos(2 * np.pi * 0.02 * t), np.cos(2 * np.pi * 0.004 * t)
    imfs = np.array([fast, slow])
    out = postprocess(imfs, t)
    assert out.shape == (3, 600)  # the leftover after the last component is one more row
    assert np.allclose(out.sum(0), imfs.sum(0))  # nothing is lost
    inner = slice(60, -60)  # the ends of an EMD are the least certain
    assert np.max(np.abs(out[0][inner] - fast[inner])) < 0.15
    assert np.max(np.abs(out[1][inner] - slow[inner])) < 0.3
    assert np.max(np.abs(out[2][inner])) < 0.3


def test_postprocess_gives_a_leak_of_the_fast_mode_its_own_row():
    t = np.arange(600) * DT
    fast, slow = np.cos(2 * np.pi * 0.02 * t), np.cos(2 * np.pi * 0.004 * t)
    leaky = np.array([0.7 * fast, slow + 0.3 * fast])  # an average that is not made of IMFs
    out = postprocess(leaky, t)
    inner = slice(60, -60)
    assert np.allclose(out.sum(0), leaky.sum(0))
    assert np.max(np.abs(out[1][inner] - 0.3 * fast[inner])) < 0.15  # the leak is a component of its own
    assert np.max(np.abs(out[2][inner] - slow[inner])) < 0.3  # the slow mode is left alone, one row down


def test_repeat_ceemd_is_reproducible_and_the_repeats_differ():
    t, x, _ = _window()
    a = repeat_ceemd(x, t, repeats=4, n_ensemble=3, previous=0.008, seed=7)
    b = repeat_ceemd(x, t, repeats=4, n_ensemble=3, previous=0.008, seed=7)
    c = repeat_ceemd(x, t, repeats=4, n_ensemble=3, previous=0.008, seed=8)
    assert np.array_equal(a.freq, b.freq)
    assert not np.array_equal(a.freq, c.freq)
    assert len(a.freq) + a.failed == 4
    assert len(a.freq) > 1 and a.freq.std(0).min() > 0  # no two repeats share a noise draw
    assert a.freq.shape == a.amp.shape and len(a.indices) == len(a.medians) == len(a.freq)


def test_mean_std_head_and_significance_of_a_known_set_of_repeats():
    amp = np.array([[10.0, 10.0, 1.0, 1.0], [12.0, 12.0, 3.0, 3.0]])
    r = Repeats(np.array([[1.0, 2, 3, 4], [3.0, 2, 3, 6]]), amp, np.array([0.0, 0.0]), np.array([0, 0]), 0)
    m, sd = r.mean_std("freq")
    assert np.allclose(m, [2, 2, 3, 5]) and np.allclose(sd, np.std([[1, 2, 3, 4], [3, 2, 3, 6]], axis=0, ddof=1))
    assert r.head(1).freq.shape == (1, 4)
    assert np.array_equal(r.mean_std("freq")[1] * 0, np.zeros(4))
    # mean amplitude 11, 11, 2, 2; sigma sqrt(2); the time average of mean - 3 sigma is 6.5 - 3 sqrt(2) = 2.26
    assert r.significant().tolist() == [True, True, False, False]
    assert r.head(1).mean_std("freq")[1].tolist() == [0, 0, 0, 0]  # one repeat: no spread to speak of


def test_repeat_updates_and_stats_return_one_entry_per_window_and_lag():
    sig = simulate(duration=1800.0, ratio=1.0, seed=2)
    runs = repeat_updates(sig, window_s=600.0, repeats=3, stride_s=600.0, n_ensemble=3)
    assert len(runs) == 3 and all(len(r) == 3 for r in runs)
    stats = repeat_stats(sig, runs, [0.0, 125.0])
    for err, sd, flag in stats.values():
        assert len(err) == len(sd) == len(flag) == sum(r is not None for _, r, _ in runs)
    assert len(repeat_stats(sig, runs, [0.0], n=2)[0.0][0]) == len(stats[0.0][0])


def test_run_parallel_returns_results_in_job_order_like_a_serial_run():
    from _realtime import run_parallel

    t, x, _ = _window(300)
    jobs = [(repeat_ceemd, (x, t, 2, 3), {"previous": 0.008, "seed": s}) for s in (1, 2)]
    serial = [fn(*a, **k) for fn, a, k in jobs]
    parallel = run_parallel(jobs, processes=2)
    for s, p in zip(serial, parallel):
        assert np.array_equal(s.freq, p.freq)


def _square(i):
    return i * i


def test_run_parallel_runs_more_jobs_than_a_pool_may_have_workers_and_no_jobs_at_all():
    # Windows allows at most 61 worker processes; the jobs of a record easily outnumber them.
    from _realtime import run_parallel

    assert run_parallel([(_square, (i,), {}) for i in range(70)]) == [i * i for i in range(70)]
    assert run_parallel([]) == []


def _worker_backend_settings():
    import os

    return os.environ.get("HHT_CORE"), os.environ.get("HHT_THREADS")


def test_run_parallel_gives_the_workers_the_backend_settings_of_the_caller(monkeypatch):
    # A forkserver (the default start method of Python 3.14 on Linux) outlives the call and keeps the environment of the
    # moment it started, so the workers must be told the settings of this call, not those of the first one.
    from _realtime import run_parallel

    run_parallel([(_worker_backend_settings, (), {})], processes=1)
    monkeypatch.setenv("HHT_CORE", "0")
    monkeypatch.setenv("HHT_THREADS", "3")
    assert run_parallel([(_worker_backend_settings, (), {})], processes=1) == [("0", "3")]
    monkeypatch.setenv("HHT_CORE", "1")
    monkeypatch.setenv("HHT_THREADS", "2")
    assert run_parallel([(_worker_backend_settings, (), {})], processes=1) == [("1", "2")]
