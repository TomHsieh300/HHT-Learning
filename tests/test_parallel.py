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
