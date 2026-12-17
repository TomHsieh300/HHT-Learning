"""The Hilbert spectrum grid is filled sparsely when it is much larger than the data; same numbers."""

import numpy as np
import pytest

from hht import emd, hilbert_spectrum
from hht import spectrum
from hht.spectrum import _add_dense, _add_sparse, _add_to_grid


def cells(n_cells, n, seed):
    rng = np.random.default_rng(seed)
    flat = rng.integers(0, n_cells, n)  # many samples share a cell
    weights = rng.random(n) * 10.0 ** rng.integers(-8, 8, n)  # summation order would show
    return flat, weights


@pytest.mark.parametrize("n_cells, n", [(10, 500), (1000, 300), (50000, 20000)])
def test_sparse_and_dense_accumulation_agree_bit_for_bit(n_cells, n):
    flat, w = cells(n_cells, n, seed=n)
    start = np.random.default_rng(1).random(n_cells)  # a grid that already holds earlier IMFs
    dense, sparse = start.copy(), start.copy()
    _add_dense(dense, flat, w)
    _add_sparse(sparse, flat, w)
    np.testing.assert_array_equal(dense, sparse)
    expected = start + np.bincount(flat, weights=w, minlength=n_cells)
    np.testing.assert_array_equal(dense, expected)


@pytest.mark.parametrize("add", [_add_dense, _add_sparse, _add_to_grid])
def test_nothing_to_add_leaves_the_grid_alone(add):
    grid = np.arange(6.0)
    add(grid, np.empty(0, dtype=np.intp), np.empty(0))
    np.testing.assert_array_equal(grid, np.arange(6.0))


def test_the_sparse_path_is_taken_only_when_the_grid_is_much_larger_than_the_data(monkeypatch):
    calls = []
    monkeypatch.setattr(spectrum, "_add_sparse", lambda g, f, w: calls.append("sparse"))
    monkeypatch.setattr(spectrum, "_add_dense", lambda g, f, w: calls.append("dense"))
    flat, w = cells(100, 10, seed=0)
    _add_to_grid(np.zeros(10 * spectrum._SPARSE_RATIO + 1), flat, w)  # just above the ratio
    _add_to_grid(np.zeros(10 * spectrum._SPARSE_RATIO), flat, w)  # exactly at it
    assert calls == ["sparse", "dense"]


@pytest.mark.parametrize("kw", [{}, {"n_time": 40}, {"n_time": 7, "power": 1.0}])
def test_the_spectrum_is_the_same_whichever_path_fills_the_grid(monkeypatch, kw):
    t = np.arange(1500) / 100.0
    x = np.cos(2 * np.pi * 4 * t) + 0.5 * np.cos(2 * np.pi * 11 * t) + 0.05 * np.random.default_rng(0).standard_normal(t.size)
    imfs = emd(x).imfs
    runs = {}
    for name, ratio in (("dense", 10**9), ("sparse", -1)):
        monkeypatch.setattr(spectrum, "_SPARSE_RATIO", ratio)
        runs[name] = hilbert_spectrum(imfs, 100.0, fmax=25.0, trim=50, **kw)
    for field in ("spectrum", "freq", "time", "dt"):
        np.testing.assert_array_equal(getattr(runs["dense"], field), getattr(runs["sparse"], field))
    assert runs["dense"].df == runs["sparse"].df and runs["dense"].dropped == runs["sparse"].dropped
