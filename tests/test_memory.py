"""Calling the compiled core over and over, through every path including the failing ones, does not grow the process.

The core never allocates (hht_core.h), so a leak could only come from the bridge or from a regression in that
rule. The test measures resident memory around many calls: after a warm-up the allocator has settled, and a leak
of even one scratch buffer per call (about 150 kB at 2000 samples) would add up to hundreds of MB.
"""

import gc

import numpy as np
import pytest

from hht import EMDOptions, _core, ceemdan, eemd
from hht._kernels import FollowSettings, SiftSettings

psutil = pytest.importorskip("psutil")
pytestmark = [
    pytest.mark.reference_only,  # it drives the core directly
    pytest.mark.skipif(not _core.available(), reason="compiled core not built (python -m hht._build_core)"),
]

N = 2000
T = np.arange(float(N))
X = np.sin(T / 9.0) + 0.5 * np.sin(T / 3.1) + 0.3 * np.random.default_rng(0).standard_normal(N)
SETTINGS = SiftSettings(EMDOptions(), 0.05, 100)
ALLOWED_GROWTH = 20 << 20  # bytes; allocator noise, far below what a leak would add


def rss() -> int:
    gc.collect()
    return psutil.Process().memory_info().rss


def growth(call, repeats: int) -> int:
    for _ in range(max(5, repeats // 10)):  # warm-up: the allocator, caches and thread pools settle
        call()
    before = rss()
    for _ in range(repeats):
        call()
    return rss() - before


def failing_emd(kernels):
    with pytest.raises(ValueError):
        kernels.emd_rows(X[None, :], np.zeros(N), 3, SETTINGS)  # all time stamps equal: the error path


@pytest.fixture
def kernels():
    return _core.CoreKernels()


def test_the_kernels_do_not_leak_across_many_calls(kernels):
    rows = np.stack([X, X[::-1], X + 1.0])

    def call():
        kernels.find_extrema(X)
        kernels.spline(T[::50], X[::50], T)
        kernels.sift_rows(rows, T, SETTINGS)
        kernels.emd_rows(rows, T, 8, SETTINGS)

    assert growth(call, 300) < ALLOWED_GROWTH


def test_the_error_path_does_not_leak(kernels):
    assert growth(lambda: failing_emd(kernels), 1500) < ALLOWED_GROWTH


def test_threaded_batches_do_not_leak():
    rows = np.stack([X + k for k in range(24)])

    def call():
        with _core.CoreKernels(4) as pooled:
            pooled.emd_rows(rows, T, 8, SETTINGS)

    assert growth(call, 60) < ALLOWED_GROWTH


def test_the_ensemble_methods_do_not_leak(monkeypatch):
    monkeypatch.setenv("HHT_CORE", "1")

    def call():
        eemd(X[:512], n_ensemble=4, seed=0, complementary=True)
        ceemdan(X[:512], n_ensemble=4, seed=0)

    assert growth(call, 40) < ALLOWED_GROWTH


def test_the_hilbert_stage_does_not_leak_across_many_calls_of_every_fft_path(kernels):
    """A smooth length, a length that goes through Bluestein's algorithm, a threaded call and a refused one."""
    settings = FollowSettings(5.0, 0.008, (0.004, 0.014), "continuity", 48)
    batches = [np.random.default_rng(n).normal(size=(6, 5, n)) for n in (250, 253, 500, 844)]

    def call():
        for rows in batches:
            kernels.follow_rows(rows, settings)
            kernels.analytic_rows(rows[0])
        with _core.CoreKernels(3) as pooled:
            pooled.follow_rows(batches[0], settings)
        with pytest.raises(ValueError):
            kernels.follow_rows(batches[0], settings._replace(lag=1))

    assert growth(call, 200) < ALLOWED_GROWTH
