"""n_jobs changes how the work is scheduled, never what it computes."""

import numpy as np
import pytest

from hht import EMDOptions, ceemdan, decompose, eemd

T = np.arange(300) / 30.0
X = np.sin(2 * np.pi * 4 * T) + 1.2 * np.sin(2 * np.pi * 0.5 * T) + 0.1 * np.cos(2 * np.pi * 9 * T)

RUNS = {
    "eemd": lambda **k: eemd(X, T, n_ensemble=5, seed=3, max_imfs=4, **k),
    "ceemd": lambda **k: eemd(X, T, n_ensemble=3, seed=3, max_imfs=4, complementary=True, **k),
    "ceemdan": lambda **k: ceemdan(X, T, n_ensemble=5, seed=3, max_imfs=4, **k),
    "eemd_opts": lambda **k: eemd(
        X, T, n_ensemble=4, seed=9, max_imfs=3, emd_options=EMDOptions(stopping="rilling"), **k
    ),
}


def assert_identical(a, b):
    np.testing.assert_array_equal(a.imfs, b.imfs)
    np.testing.assert_array_equal(a.residue, b.residue)
    if a.imfs_std is None:
        assert b.imfs_std is None
    else:
        np.testing.assert_array_equal(a.imfs_std, b.imfs_std)
    assert a.n_trials == b.n_trials


@pytest.mark.parametrize("name", sorted(RUNS))
def test_parallel_result_is_bit_for_bit_the_serial_one(name):
    serial = RUNS[name]()
    assert_identical(serial, RUNS[name](n_jobs=1))
    assert_identical(serial, RUNS[name](n_jobs=2))


def test_all_cores_gives_the_same_result():
    assert_identical(RUNS["eemd"](), RUNS["eemd"](n_jobs=-1))


def test_decompose_forwards_n_jobs():
    a = decompose(X, T, method="ceemdan", n_ensemble=4, seed=1, max_imfs=3)
    b = decompose(X, T, method="ceemdan", n_ensemble=4, seed=1, max_imfs=3, n_jobs=2)
    assert_identical(a, b)


@pytest.mark.parametrize("bad", [0, -2, 1.5, "2", None, True])
@pytest.mark.parametrize("fn", [eemd, ceemdan])
def test_n_jobs_must_be_a_positive_integer_or_minus_one(fn, bad):
    with pytest.raises(ValueError, match="n_jobs"):
        fn(X, n_ensemble=2, n_jobs=bad)


# ---------- how n_jobs is resolved ----------

def test_resolve_jobs_maps_minus_one_to_the_core_count(monkeypatch):
    from hht._input import as_jobs as _resolve_jobs

    for cores, want in ((4, 4), (1, 1), (None, 1)):
        monkeypatch.setattr("os.cpu_count", lambda c=cores: c)
        assert _resolve_jobs(-1) == want
    assert _resolve_jobs(3) == 3
    assert _resolve_jobs(np.int64(2)) == 2


def test_resolve_jobs_error_says_what_is_accepted():
    from hht._input import as_jobs as _resolve_jobs

    for bad in (0, -2, 1.5, "2", None, True):
        with pytest.raises(ValueError, match="^n_jobs must be a positive integer or -1$"):
            _resolve_jobs(bad)


# ---------- the pool is used when asked for, and only then ----------

class SpyPool:
    """Stands in for ProcessPoolExecutor: runs in this process, records the calls."""

    created = 0
    maps = 0

    def __init__(self, max_workers=None):
        type(self).created += 1

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def map(self, fn, items):
        type(self).maps += 1
        return map(fn, items)


@pytest.fixture
def spy(monkeypatch):
    SpyPool.created = SpyPool.maps = 0
    monkeypatch.setattr("hht._reference.ProcessPoolExecutor", SpyPool)
    return SpyPool


@pytest.mark.reference_only
def test_default_n_jobs_never_creates_a_pool(spy):
    eemd(X, T, n_ensemble=2, seed=0, max_imfs=2)
    ceemdan(X, T, n_ensemble=2, seed=0, max_imfs=2)
    eemd(X, T, n_ensemble=2, seed=0, max_imfs=2, n_jobs=1)
    assert spy.created == 0


@pytest.mark.reference_only
def test_eemd_sends_its_trials_to_one_pool(spy):
    eemd(X, T, n_ensemble=5, seed=0, max_imfs=2, n_jobs=2)
    assert (spy.created, spy.maps) == (1, 1)  # all five draws fit in one batch


@pytest.mark.reference_only
def test_ceemdan_sends_the_noise_and_every_stage_to_the_pool(spy):
    res = ceemdan(X, T, n_ensemble=3, seed=0, max_imfs=3, n_jobs=2)
    assert spy.created == 1
    assert spy.maps >= 1 + res.imfs.shape[0]  # the noise modes, then one map per stage


# ---------- the arguments reach every inner decomposition ----------

def test_ceemdan_decomposes_its_noise_with_the_settings_of_the_call():
    n = 200
    t = np.cumsum(1.0 + 0.5 * np.sin(np.arange(n) / 5.0)) / 40.0
    x = np.sin(t * 9.0)
    kw = dict(n_ensemble=2, seed=4, max_imfs=3)
    base = ceemdan(x, t, **kw)
    assert not np.allclose(base.imfs, ceemdan(x, np.arange(float(n)), **kw).imfs)  # t matters
    assert not np.allclose(base.imfs, ceemdan(x, t, sd_threshold=0.5, **kw).imfs)  # so does sd_threshold
    assert not np.allclose(base.imfs, ceemdan(x, t, max_sifts=2, **kw).imfs)  # and max_sifts


def test_a_loose_sd_threshold_reaches_the_inner_decompositions():
    from hht import emd

    kw = dict(sd_threshold=0.9)
    plain = emd(X, T, max_imfs=2, **kw)
    assert plain.n_sifts != emd(X, T, max_imfs=2).n_sifts  # the threshold matters here
    ens = eemd(X, T, n_ensemble=2, noise_std=0.0, seed=0, max_imfs=2, **kw)
    np.testing.assert_allclose(ens.imfs, plain.imfs, atol=1e-10)


# ---------- behaviour that does not depend on the pool ----------

def test_the_default_ensemble_has_a_hundred_trials():
    x = np.sin(np.arange(64.0))
    assert eemd(x, seed=0, max_imfs=1).n_trials == 100
    assert ceemdan(x, seed=0, max_imfs=1).n_trials == 100


def test_ceemdan_does_not_depend_on_the_amplitude_of_the_signal():
    big = ceemdan(X, T, n_ensemble=3, seed=2, max_imfs=3)
    small = ceemdan(1e-13 * X, T, n_ensemble=3, seed=2, max_imfs=3)
    assert small.imfs.shape == big.imfs.shape and big.imfs.shape[0] > 0
    np.testing.assert_allclose(small.imfs, 1e-13 * big.imfs, rtol=1e-6, atol=1e-22)


def test_ceemdan_stops_with_the_signal_as_residue_when_sifting_makes_no_progress():
    # A huge offset with wiggles far below its rounding scale: the first stage
    # removes nothing but the wiggles, so no mode is extracted and the signal is the residue.
    x = 1e6 + 1e-6 * np.sin(np.arange(64.0) / 3.0)
    res = ceemdan(x, n_ensemble=2, seed=0)
    assert res.imfs.shape == (0, 64)
    np.testing.assert_array_equal(res.residue, x)
    assert res.n_trials == 2


def test_argument_errors_name_the_argument():
    x = np.sin(np.arange(16.0))
    with pytest.raises(ValueError, match="^n_ensemble must be at least 1$"):
        eemd(x, n_ensemble=0)
    with pytest.raises(ValueError, match="^noise_std must be finite and non-negative$"):
        ceemdan(x, noise_std=-1.0)
    with pytest.raises(ValueError, match="^max_imfs must be at least 1$"):
        eemd(x, max_imfs=0)


def test_ceemdan_decomposes_its_noise_on_the_same_time_axis(monkeypatch):
    from hht import ensemble

    seen = []
    real = ensemble.open_kernels

    def spy(n_jobs=1):
        session = real(n_jobs)
        emd_rows = session.emd_rows

        def recording(rows, t, *args, **kw):
            seen.append(t)
            return emd_rows(rows, t, *args, **kw)

        session.emd_rows = recording
        return session

    monkeypatch.setattr(ensemble, "open_kernels", spy)
    t = np.cumsum(1.0 + 0.5 * np.sin(np.arange(X.size) / 7.0)) / 30.0
    ceemdan(X, t, n_ensemble=2, seed=0, max_imfs=2)
    assert len(seen) == 1  # the noise of every draw in one call
    ratio = seen[0] / t  # the same axis, in units of a power of two (see hht._input.in_units)
    assert np.all(ratio == ratio[0]) and np.frexp(ratio[0])[0] == 0.5
