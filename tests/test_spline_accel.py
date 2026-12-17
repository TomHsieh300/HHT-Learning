"""The optional numba path of the tridiagonal solver changes speed, never the numbers."""

import numpy as np
import pytest

from hht import spline
from hht.spline import _solve_tridiagonal, _thomas


def system(n, seed=0):
    rng = np.random.default_rng(seed)
    return rng.random(n), 4.0 + rng.random(n), rng.random(n), rng.standard_normal(n)


def test_the_reference_solver_solves_a_known_system():
    # [2 1 0; 1 2 1; 0 1 2] x = [4 8 8]  ->  x = [1 2 3]
    a = np.array([0.0, 1.0, 1.0])
    b = np.array([2.0, 2.0, 2.0])
    c = np.array([1.0, 1.0, 0.0])
    np.testing.assert_allclose(_thomas(a, b, c, np.array([4.0, 8.0, 8.0])), [1.0, 2.0, 3.0])


@pytest.mark.parametrize("n", [1, 2, 3, 10, 500])
def test_default_is_the_reference_solver(monkeypatch, n):
    monkeypatch.delenv("HHT_NUMBA", raising=False)
    monkeypatch.setattr(spline, "_compiled", None)
    np.testing.assert_array_equal(_solve_tridiagonal(*system(n)), _thomas(*system(n)))
    assert spline._compiled is None


@pytest.mark.parametrize("n", [1, 2, 3, 10, 500, 20000])
def test_numba_gives_bit_for_bit_the_reference_result(monkeypatch, n):
    pytest.importorskip("numba")
    monkeypatch.setenv("HHT_NUMBA", "1")
    monkeypatch.setattr(spline, "_compiled", None)
    np.testing.assert_array_equal(_solve_tridiagonal(*system(n, seed=n)), _thomas(*system(n, seed=n)))
    assert spline._compiled is not None  # the compiled solver really ran


def test_asking_for_numba_without_numba_is_an_error_not_a_silent_fallback(monkeypatch):
    monkeypatch.setenv("HHT_NUMBA", "1")
    monkeypatch.setattr(spline, "_compiled", None)
    monkeypatch.setitem(__import__("sys").modules, "numba", None)  # makes `import numba` fail
    with pytest.raises(ImportError, match="^HHT_NUMBA=1 needs numba: pip install numba$"):
        _solve_tridiagonal(*system(5))


@pytest.mark.parametrize("value", ["0", "", "true", "yes"])
def test_only_the_value_1_turns_numba_on(monkeypatch, value):
    monkeypatch.setenv("HHT_NUMBA", value)
    monkeypatch.setitem(__import__("sys").modules, "numba", None)
    np.testing.assert_array_equal(_solve_tridiagonal(*system(5)), _thomas(*system(5)))
