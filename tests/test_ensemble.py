import numpy as np
import pytest

from hht import ceemdan, eemd, emd

FS = 100.0
T = np.arange(0, 20, 1 / FS)
LOW = 1.5 * np.cos(2 * np.pi * 0.5 * T)
BURST = np.where((T > 8) & (T < 12), 0.5 * np.cos(2 * np.pi * 12 * T), 0.0)
X = LOW + BURST  # intermittent fast oscillation on a slow one: classic mode mixing


def corr(a, b):
    if np.std(a) == 0:
        return 0.0
    return float(np.corrcoef(a, b)[0, 1])


def best(imfs, ref):
    return max(corr(i, ref) for i in imfs)


def test_plain_emd_mixes_modes_on_this_signal():
    # Guard for the other tests: EMD alone must fail here, otherwise they prove nothing.
    r = emd(X, t=T, max_imfs=6)
    assert best(r.imfs, LOW) < 0.8
    assert corr(r.imfs[0], BURST) < 0.5


@pytest.mark.parametrize(
    "run",
    [
        lambda: eemd(X, T, n_ensemble=30, seed=1),
        lambda: eemd(X, T, n_ensemble=15, complementary=True, seed=1),
        lambda: ceemdan(X, T, n_ensemble=30, seed=1),
    ],
    ids=["eemd", "ceemd", "ceemdan"],
)
def test_ensemble_methods_separate_the_modes(run):
    res = run()
    assert best(res.imfs, LOW) > 0.97
    assert corr(res.imfs[0], BURST) > 0.8


def test_reconstruction_error_ordering():
    n = 30
    e = eemd(X, T, n_ensemble=n, seed=2)
    c = eemd(X, T, n_ensemble=n, complementary=True, seed=2)
    a = ceemdan(X, T, n_ensemble=n, seed=2)
    err_e = np.max(np.abs(X - e.imfs.sum(0) - e.residue))
    err_c = np.max(np.abs(X - c.imfs.sum(0) - c.residue))
    err_a = np.max(np.abs(X - a.imfs.sum(0) - a.residue))
    assert err_c < 1e-12 and err_a < 1e-12  # noise cancels exactly / by construction
    assert 1e-3 < err_e < 0.3  # EEMD keeps the averaged noise, about 0.2*std/sqrt(n)


def test_seed_reproducible_and_seed_dependent():
    a = eemd(X, T, n_ensemble=5, seed=7).imfs
    b = eemd(X, T, n_ensemble=5, seed=7).imfs
    c = eemd(X, T, n_ensemble=5, seed=8).imfs
    np.testing.assert_array_equal(a, b)
    assert not np.allclose(a, c)


def test_zero_noise_is_plain_emd():
    r = emd(X, t=T, max_imfs=4)
    e = eemd(X, T, n_ensemble=1, noise_std=0.0, max_imfs=4)
    np.testing.assert_allclose(e.imfs[: r.imfs.shape[0]], r.imfs, atol=1e-12)


def test_trial_counts_and_spread():
    e = eemd(X, T, n_ensemble=4, seed=0)
    c = eemd(X, T, n_ensemble=4, complementary=True, seed=0)
    assert e.n_trials == 4 and c.n_trials == 8
    assert e.imfs_std.shape == e.imfs.shape and np.all(e.imfs_std >= 0)
    assert ceemdan(X, T, n_ensemble=3, seed=0).imfs_std is None


def test_ceemdan_mode_count_does_not_depend_on_the_draw():
    counts = {ceemdan(X, T, n_ensemble=8, seed=s).imfs.shape[0] for s in (0, 1, 2)}
    assert len(counts) == 1


def test_max_imfs_respected():
    assert eemd(X, T, n_ensemble=3, max_imfs=3, seed=0).imfs.shape[0] == 3
    assert ceemdan(X, T, n_ensemble=3, max_imfs=2, seed=0).imfs.shape[0] <= 2


@pytest.mark.parametrize("fn", [eemd, ceemdan])
@pytest.mark.parametrize(
    "kwargs",
    [dict(n_ensemble=0), dict(noise_std=-0.1), dict(max_imfs=0)],
)
def test_rejects_bad_arguments(fn, kwargs):
    with pytest.raises(ValueError):
        fn(X, T, **kwargs)


@pytest.mark.parametrize("fn", [eemd, ceemdan])
def test_rejects_bad_signals(fn):
    with pytest.raises(ValueError):
        fn(np.zeros((3, 20)))
    with pytest.raises(ValueError):
        fn(np.arange(4.0))
    with pytest.raises(ValueError):
        fn(np.r_[np.arange(30.0), np.nan])


def test_emd_options_are_forwarded_to_the_inner_emd():
    t = np.arange(400) / 100.0
    x = np.sin(2 * np.pi * 8 * t) + 1.5 * np.sin(2 * np.pi * 1.3 * t)
    kw = dict(n_ensemble=6, noise_std=0.2, seed=1, max_imfs=3)
    base = eemd(x, t, **kw)
    same = eemd(x, t, emd_options={"boundary": "mirror"}, **kw)
    other = eemd(x, t, emd_options={"boundary": "none"}, **kw)
    np.testing.assert_array_equal(base.imfs, same.imfs)
    assert not np.array_equal(base.imfs, other.imfs)
    c = ceemdan(x, t, n_ensemble=6, seed=1, max_imfs=3, emd_options={"stopping": "rilling"})
    np.testing.assert_allclose(c.imfs.sum(axis=0) + c.residue, x, atol=1e-10)


def test_emd_options_reject_unknown_or_invalid():
    x = np.sin(np.arange(100) / 5.0)
    for opts in ({"max_sifts": 5}, {"boundary": "x"}, {"nonsense": 1}):
        with pytest.raises(ValueError):
            eemd(x, n_ensemble=2, emd_options=opts)
        with pytest.raises(ValueError):
            ceemdan(x, n_ensemble=2, emd_options=opts)


# ---------- found by mutation testing: what no test pinned ----------

def test_the_default_number_of_modes_is_floor_log2_n_minus_1():
    from hht.ensemble import _default_max_imfs

    assert _default_max_imfs(256) == 7 and _default_max_imfs(255) == 6 and _default_max_imfs(2) == 1


def test_batches_draw_exactly_n_ensemble_trials_and_do_not_change_the_result(monkeypatch):
    """Long signals are cut into batches of draws to bound the memory; the last batch must not overdraw."""
    from hht import ensemble

    x = np.sin(np.arange(64) * 0.7)
    whole = eemd(x, n_ensemble=5, seed=0)
    monkeypatch.setattr(ensemble, "BATCH_BYTES", 2 * 6 * 64 * 8)  # two draws per batch
    batched = eemd(x, n_ensemble=5, seed=0)
    assert batched.n_trials == 5
    np.testing.assert_array_equal(batched.imfs, whole.imfs)
