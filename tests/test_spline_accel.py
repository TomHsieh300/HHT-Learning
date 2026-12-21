"""The optional numba path changes speed, not the numbers beyond rounding."""

import os

import numpy as np
import pytest

from hht import spline
from hht.spline import _solve_tridiagonal, _thomas

pytestmark = pytest.mark.reference_only  # numba compiles the NumPy reference; the core has its own tests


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


# ---------- the evaluation of the spline ----------

from hht.spline import _eval_sorted, _evaluate, _second_derivatives, natural_cubic_spline  # noqa: E402


EXACT = os.environ.get("HHT_ACCEL_EXACT") == "1"


def assert_same(got, want):
    """array_equal where the compiled code is known to round like NumPy (HHT_ACCEL_EXACT=1), else equal to rounding.

    The compiled evaluation matched NumPy bit for bit on the development machine and differed in the last
    bit or two on the GitHub runner, so the default only demands agreement to rounding.
    """
    if EXACT:
        np.testing.assert_array_equal(got, want)
    else:
        np.testing.assert_allclose(got, want, rtol=1e-10, atol=1e-12)


def knots(n, seed=0):
    rng = np.random.default_rng(seed)
    xk = np.cumsum(0.2 + rng.random(n))
    return xk, rng.standard_normal(n)


def queries(xk, seed=0):
    rng = np.random.default_rng(seed)
    inside = np.sort(rng.uniform(xk[0], xk[-1], 200))
    around = np.array([xk[0] - 1.0, xk[0] - 1e-9, xk[0], xk[-1], xk[-1] + 1e-9, xk[-1] + 2.0])
    return np.sort(np.concatenate([inside, xk, xk, around]))  # on the knots, repeated, outside


@pytest.mark.parametrize("n", [2, 3, 4, 10, 200])
def test_the_sorted_walk_finds_the_same_intervals_as_a_binary_search(n):
    xk, yk = knots(n, seed=n)
    xq = queries(xk, seed=n)
    h = np.diff(xk)
    m = _second_derivatives(yk, h)
    np.testing.assert_allclose(_eval_sorted(xk, yk, m, h, xq), _evaluate(xk, yk, m, h, xq), rtol=0, atol=1e-12)


@pytest.mark.parametrize("n", [2, 3, 4, 10, 500, 6000])
def test_numba_evaluation_is_the_numpy_evaluation_to_rounding(monkeypatch, n):
    pytest.importorskip("numba")
    xk, yk = knots(n, seed=n)
    xq = queries(xk, seed=n)
    monkeypatch.delenv("HHT_NUMBA", raising=False)
    want = natural_cubic_spline(xk, yk, xq)
    monkeypatch.setenv("HHT_NUMBA", "1")
    monkeypatch.setattr(spline, "_compiled_eval", None)
    assert_same(natural_cubic_spline(xk, yk, xq), want)
    assert spline._compiled_eval is not None  # the compiled evaluation really ran


def test_numba_is_not_loaded_for_the_evaluation_unless_asked_for(monkeypatch):
    monkeypatch.delenv("HHT_NUMBA", raising=False)
    monkeypatch.setattr(spline, "_compiled_eval", None)
    xk, yk = knots(10)
    natural_cubic_spline(xk, yk, queries(xk))
    assert spline._compiled_eval is None


@pytest.mark.parametrize("kind", ["unsorted", "2-D", "empty", "scalar"])
def test_queries_the_compiled_walk_cannot_take_still_work(monkeypatch, kind):
    pytest.importorskip("numba")
    xk, yk = knots(20)
    base = queries(xk)
    xq = {
        "unsorted": base[::-1].copy(),
        "2-D": base[: base.size // 2 * 2].reshape(2, -1),
        "empty": np.empty(0),
        "scalar": np.float64(base[7]),
    }[kind]
    monkeypatch.delenv("HHT_NUMBA", raising=False)
    want = natural_cubic_spline(xk, yk, xq)
    monkeypatch.setenv("HHT_NUMBA", "1")
    np.testing.assert_array_equal(natural_cubic_spline(xk, yk, xq), want)


@pytest.mark.parametrize("bad", [np.nan, np.inf])
def test_a_query_that_is_not_finite_is_refused_with_or_without_numba(monkeypatch, bad):
    pytest.importorskip("numba")
    xk, yk = knots(20)
    xq = np.concatenate([queries(xk)[:5], [bad]])
    for flag in ("0", "1"):
        monkeypatch.setenv("HHT_NUMBA", flag)
        with pytest.raises(ValueError, match="xq contains NaN or inf"):
            natural_cubic_spline(xk, yk, xq)


def test_emd_gives_the_same_imfs_with_numba_on_and_off(monkeypatch):
    pytest.importorskip("numba")
    from hht import emd

    t = np.arange(3000) / 100.0
    x = np.sin(2 * np.pi * 5 * t) + 1.5 * np.sin(2 * np.pi * 0.7 * t) + 0.3 * np.random.default_rng(0).standard_normal(t.size)
    monkeypatch.delenv("HHT_NUMBA", raising=False)
    off = emd(x)
    monkeypatch.setenv("HHT_NUMBA", "1")
    on = emd(x)
    assert_same(on.imfs, off.imfs)
    assert_same(on.residue, off.residue)
