"""The public tools for following an IMF over repeated decompositions: postprocess, phase_rate and repeat_ceemd.

Their agreement with the one-repeat-at-a-time oracle of the tutorial is tested in test_realtime_batched.py; these
tests call the package the way a user does.
"""

import numpy as np
import pytest

import hht
from hht import RepeatResult, eemd, emd, phase_rate, postprocess, repeat_ceemd


def qpo_window(n=250, dt=5.0, f=0.008, seed=0):
    t = np.arange(n) * dt
    rng = np.random.default_rng(seed)
    return t, np.cos(2 * np.pi * f * t) + 0.5 * np.cos(2 * np.pi * 2 * f * t + 0.7) + rng.normal(0, 0.8, n)


BAND, REFERENCE = (0.004, 0.014), 0.008


def run(x=None, t=None, **kw):
    if x is None:
        t, x = qpo_window()
    args = {"repeats": 6, "n_ensemble": 3, "band": BAND, "reference": REFERENCE, "seed": 1} | kw
    return repeat_ceemd(x, t, **args)


# postprocess


def test_postprocess_keeps_the_sum_and_adds_one_row():
    t, x = qpo_window(seed=2)
    imfs = eemd(x, t, n_ensemble=4, seed=1).imfs
    rows = postprocess(imfs, t)
    assert rows.shape == (imfs.shape[0] + 1, x.size)
    np.testing.assert_allclose(rows.sum(0), imfs.sum(0), rtol=0, atol=1e-12)


def test_postprocess_takes_the_first_imf_of_each_component_plus_the_carry():
    t, x = qpo_window(seed=4)
    imfs = eemd(x, t, n_ensemble=4, seed=1).imfs
    rows, carry = postprocess(imfs, t), np.zeros(x.size)
    for k, c in enumerate(imfs):
        found = emd(c + carry, t).imfs
        first = found[0] if len(found) else np.zeros(x.size)
        np.testing.assert_array_equal(rows[k], first)
        carry = c + carry - first
    np.testing.assert_array_equal(rows[-1], carry)


def test_an_exact_imf_is_left_alone_by_postprocess():
    t = np.arange(400) * 0.01
    tone = np.cos(2 * np.pi * 3 * t)
    rows = postprocess(tone[None, :], t)
    np.testing.assert_array_equal(rows[0], emd(tone, t).imfs[0])
    assert rows.shape == (2, t.size)


def test_postprocess_of_a_batch_is_postprocess_of_each_entry():
    t, x = qpo_window(seed=6)
    batch = np.stack([eemd(x, t, n_ensemble=2, seed=s, max_imfs=5).imfs for s in (1, 2, 3)])
    together = postprocess(batch, t)
    for one, rows in zip(batch, together):
        np.testing.assert_array_equal(rows, postprocess(one, t))


@pytest.mark.parametrize(
    ("imfs", "text"),
    [(np.zeros(10), "imfs must be 2-D"), (np.zeros((0, 10)), "at least one component"), (np.full((2, 10), np.nan), "NaN or inf")],
)
def test_postprocess_refuses_what_is_not_a_set_of_components(imfs, text):
    with pytest.raises(ValueError, match=text):
        postprocess(imfs)


# phase_rate


def test_phase_rate_of_a_linear_phase_is_its_slope_everywhere():
    dt, f = 0.5, 0.03
    phase = 2 * np.pi * f * np.arange(200) * dt
    np.testing.assert_allclose(phase_rate(phase, dt, 8), f, rtol=1e-12)


def test_phase_rate_is_a_centred_difference_inside_and_one_sided_at_the_ends():
    phase = np.arange(10.0) ** 2
    got = phase_rate(phase, 1.0, 4)
    assert got[5] == pytest.approx((phase[7] - phase[3]) / 4 / (2 * np.pi))
    assert got[-1] == pytest.approx((phase[9] - phase[7]) / 2 / (2 * np.pi))


@pytest.mark.parametrize(
    ("phase", "dt", "lag", "text"),
    [
        (np.arange(10.0), 1.0, 1, "lag must be at least 2"),
        (np.arange(10.0), 0.0, 4, "dt must be positive"),
        (np.arange(10.0), np.inf, 4, "dt must be positive"),
        (np.arange(10.0), True, 4, "dt must be a number"),
        (3.0, 1.0, 2, "phase must have at least 2 samples"),
        (np.zeros(0), 1.0, 2, "phase must have at least 2 samples"),
        (np.zeros(1), 1.0, 2, "phase must have at least 2 samples"),
        (np.r_[np.arange(9.0), np.nan], 1.0, 2, "phase contains NaN or inf"),
    ],
)
def test_phase_rate_refuses_what_gives_no_frequency(phase, dt, lag, text):
    with pytest.raises(ValueError, match=text):
        phase_rate(phase, dt, lag)


def test_a_lag_past_the_record_gives_its_average_frequency():
    phase = np.arange(10.0) ** 2
    np.testing.assert_allclose(phase_rate(phase, 1.0, 1000), (phase[-1] - phase[0]) / 9 / (2 * np.pi))


def test_phase_rate_works_on_the_last_axis_of_a_batch():
    phase = np.stack([np.arange(10.0), 2 * np.arange(10.0)])
    got = phase_rate(phase, 1.0, 4)
    np.testing.assert_allclose(got[1], 2 * got[0])


# repeat_ceemd


def test_repeat_ceemd_reports_every_repeat():
    t, x = qpo_window()
    got = run(x, t)
    assert isinstance(got, RepeatResult)
    assert got.found.shape == got.component.shape == got.medians.shape == (6,)
    assert got.freq.shape == got.amp.shape == (6, x.size)
    assert got.found.any()
    assert ((BAND[0] <= got.medians[got.found]) & (got.medians[got.found] <= BAND[1])).all()
    assert not got.freq[~got.found].any() and not got.amp[~got.found].any()


def test_repeat_ceemd_does_not_depend_on_the_batch_size_or_the_workers():
    base = run(repeats=7)
    for kw in ({"chunk": 1}, {"chunk": 3}, {"n_jobs": 2}):
        other = run(repeats=7, **kw)
        for a, b in zip(base, other):
            np.testing.assert_array_equal(a, b)


def test_repeat_ceemd_amplitude_follows_the_units_of_x_and_frequency_does_not():
    t, x = qpo_window()
    base, big = run(x, t), run(x * 2.0**600, t)
    np.testing.assert_array_equal(big.found, base.found)
    np.testing.assert_array_equal(big.freq, base.freq)
    np.testing.assert_array_equal(big.amp, base.amp * 2.0**600)


def test_a_repeat_of_repeat_ceemd_is_the_ceemd_of_its_seed():
    """The noise of repeat r is drawn from the r-th child of SeedSequence(seed), exactly as eemd draws it."""
    t, x = qpo_window()
    got = run(x, t, repeats=3, post=False)
    child = np.random.SeedSequence(1).spawn(3)[2]
    imfs = eemd(x, t, n_ensemble=3, complementary=True, seed=child).imfs
    k = got.component[2]
    assert got.found[2]
    np.testing.assert_allclose(got.amp[2], np.abs(hht.analytic_signal(imfs[k])), rtol=0, atol=1e-12)


def test_repeat_ceemd_takes_the_seeds_eemd_takes():
    """An int, a SeedSequence or a Generator: a SeedSequence is spawned as SeedSequence(int) would be, and a
    Generator spawns the children itself, so equal generators give equal runs."""
    base = run(repeats=3)
    for a, b in zip(base, run(repeats=3, seed=np.random.SeedSequence(1))):
        np.testing.assert_array_equal(a, b)
    one, two = run(repeats=3, seed=np.random.default_rng(5)), run(repeats=3, seed=np.random.default_rng(5))
    for a, b in zip(one, two):
        np.testing.assert_array_equal(a, b)


def test_a_seed_sequence_can_be_used_again():
    """The children are spawned from a copy: the caller's sequence is left as it was, so the same object gives the
    same run, as it does with eemd; one that has spawned before still gives its next children."""
    seed = np.random.SeedSequence(1)
    for a, b in zip(run(repeats=3, seed=seed), run(repeats=3, seed=seed)):
        np.testing.assert_array_equal(a, b)
    assert seed.n_children_spawned == 0
    used = np.random.SeedSequence(1)
    used.spawn(1)
    np.testing.assert_array_equal(run(repeats=2, seed=used).freq, run(repeats=3, seed=1).freq[1:])


@pytest.mark.parametrize(
    ("change", "text"),
    [
        ({"repeats": 0}, "repeats must be at least 1"),
        ({"n_ensemble": 1.5}, "n_ensemble must be an integer"),
        ({"chunk": 0}, "chunk must be at least 1"),
        ({"noise_std": -0.1}, "noise_std must be finite and non-negative"),
        ({"lag": 1}, "lag must be at least 2"),
        ({"rule": "loudest"}, "rule must be one of"),
        ({"band": (0.014, 0.004)}, "band"),
        ({"band": (0.0, np.inf)}, "band"),
        ({"reference": np.nan}, "reference must be finite"),
        ({"reference": "a"}, "reference must be a number"),
        ({"reference": True}, "reference must be a number"),
        ({"band": 0.01}, "band must be two finite frequencies"),
        ({"band": (0.004, 0.01, 0.014)}, "band must be two finite frequencies"),
        ({"band": ("a", 0.014)}, "band must be two finite frequencies"),
        ({"band": (False, True)}, "band must be two finite frequencies"),
        ({"post": "no"}, "post must be True or False"),
        ({"seed": "a"}, "seed must be"),
        ({"t": np.arange(250) ** 1.01}, "t must be evenly spaced"),
        ({"x": np.zeros(5), "t": None}, "at least 8 samples"),
    ],
)
def test_repeat_ceemd_refuses_what_it_cannot_use(change, text):
    t, x = qpo_window()
    args = {"x": x, "t": t} | change
    with pytest.raises(ValueError, match=text):
        run(**args)


def test_repeat_ceemd_with_times_in_seconds():
    t = np.arange(256) / 100.0
    got = repeat_ceemd(np.cos(2 * np.pi * 10 * t), t, band=(5, 15), reference=10, repeats=2, n_ensemble=2)
    assert got.found.all() and np.all(np.abs(got.medians - 10) < 1)
