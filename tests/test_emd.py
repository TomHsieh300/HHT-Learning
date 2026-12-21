import numpy as np
import pytest

from hht import emd, find_extrema, natural_cubic_spline


# ---------- spline ----------

def test_spline_interpolates_knots():
    xk = np.array([0.0, 1.0, 2.5, 4.0, 5.0])
    yk = np.array([1.0, -2.0, 0.5, 3.0, 0.0])
    np.testing.assert_allclose(natural_cubic_spline(xk, yk, xk), yk, atol=1e-12)


def test_spline_reproduces_a_line():
    xk = np.array([0.0, 1.0, 2.5, 4.0, 5.0])
    yk = 3.0 * xk - 2.0
    xq = np.linspace(0, 5, 41)
    np.testing.assert_allclose(natural_cubic_spline(xk, yk, xq), 3.0 * xq - 2.0, atol=1e-12)


def test_spline_two_knots_is_linear():
    out = natural_cubic_spline([0.0, 2.0], [1.0, 5.0], [0.0, 1.0, 2.0])
    np.testing.assert_allclose(out, [1.0, 3.0, 5.0])


def test_spline_rejects_unsorted_knots():
    with pytest.raises(ValueError):
        natural_cubic_spline([0.0, 2.0, 1.0], [0.0, 1.0, 2.0], [0.5])


# ---------- extrema ----------

def test_find_extrema_simple():
    x = np.array([0, 1, 0, -1, 0, 2, 0], dtype=float)
    mx, mn = find_extrema(x)
    assert list(mx) == [1, 5]
    assert list(mn) == [3]


def test_find_extrema_plateau_counts_once():
    x = np.array([0, 1, 1, 1, 0, -1, 0], dtype=float)
    mx, mn = find_extrema(x)
    assert list(mx) == [3]  # last sample of the plateau
    assert list(mn) == [5]


def test_find_extrema_monotonic_has_none():
    mx, mn = find_extrema(np.arange(10.0))
    assert mx.size == 0 and mn.size == 0


# ---------- EMD ----------

def _two_tone(n=2000, f_hi=0.1, f_lo=0.01):
    t = np.arange(n, dtype=float)
    hi = np.sin(2 * np.pi * f_hi * t)
    lo = 2.0 * np.sin(2 * np.pi * f_lo * t)
    return t, hi, lo


def test_reconstruction_is_exact():
    t, hi, lo = _two_tone()
    x = hi + lo + 0.001 * t
    res = emd(x)
    np.testing.assert_allclose(res.imfs.sum(axis=0) + res.residue, x, atol=1e-10)


def test_two_tone_is_separated():
    t, hi, lo = _two_tone()
    res = emd(hi + lo)
    assert res.imfs.shape[0] >= 2
    core = slice(200, -200)  # ignore the end effect
    err_hi = np.sqrt(np.mean((res.imfs[0][core] - hi[core]) ** 2))
    err_lo = np.sqrt(np.mean((res.imfs[1][core] - lo[core]) ** 2))
    assert err_hi < 0.1  # tone amplitude is 1
    assert err_lo < 0.2  # tone amplitude is 2


def test_imfs_satisfy_extrema_zero_crossing_condition():
    t, hi, lo = _two_tone()
    res = emd(hi + lo)
    for imf in res.imfs:
        mx, mn = find_extrema(imf)
        n_ext = mx.size + mn.size
        n_zc = int(np.sum(imf[:-1] * imf[1:] < 0))
        assert abs(n_ext - n_zc) <= 1


def test_trend_goes_to_residue():
    t, hi, _ = _two_tone()
    trend = 0.002 * t
    res = emd(hi + trend)
    core = slice(200, -200)
    err = np.sqrt(np.mean((res.residue[core] - trend[core]) ** 2))
    assert err < 0.1


def test_monotonic_input_yields_no_imfs():
    x = np.linspace(0, 1, 50)
    res = emd(x)
    assert res.imfs.shape == (0, 50)
    np.testing.assert_allclose(res.residue, x)


def test_max_imfs_is_respected():
    t, hi, lo = _two_tone()
    res = emd(hi + lo, max_imfs=1)
    assert res.imfs.shape[0] == 1


def test_uneven_time_axis_is_accepted():
    rng = np.random.default_rng(0)
    t = np.sort(rng.uniform(0, 100, 600))
    x = np.sin(2 * np.pi * 0.5 * t) + 2 * np.sin(2 * np.pi * 0.05 * t)
    res = emd(x, t=t)
    np.testing.assert_allclose(res.imfs.sum(axis=0) + res.residue, x, atol=1e-10)


def test_rejects_nan():
    with pytest.raises(ValueError):
        emd(np.array([0.0, np.nan, 1.0, 0.0]))


def test_single_imf_signal_terminates():
    # With a 2:1 frequency ratio and a dominant slow tone the sum has no extra
    # extrema, so it is already one IMF. The decomposition must still stop and
    # must not spawn endless near-zero IMFs from the rounding-noise residue.
    t = np.arange(800) / 20.0
    x = np.cos(2 * np.pi * t) + 3.98 * np.cos(2 * np.pi * 0.5 * t + 0.7)
    res = emd(x, t=t)
    assert res.imfs.shape[0] < 10
    np.testing.assert_allclose(res.imfs.sum(axis=0) + res.residue, x, atol=1e-10)


# ---------- optional stopping / boundary / interpolation arguments ----------

def _three_scale(n=1000):
    t = np.arange(n) / 100.0
    return t, np.sin(2 * np.pi * 8 * t) + 1.5 * np.sin(2 * np.pi * 1.3 * t) + 0.01 * t


def test_default_arguments_are_explicit_defaults():
    t, x = _three_scale()
    a = emd(x, t=t)
    b = emd(x, t=t, stopping="sd", boundary="mirror", interpolation="cubic")
    assert np.array_equal(a.imfs, b.imfs)
    assert np.array_equal(a.residue, b.residue)
    assert a.n_sifts == b.n_sifts


def test_rilling_stopping_reconstructs_and_separates():
    t, x = _three_scale()
    res = emd(x, t=t, stopping="rilling")
    np.testing.assert_allclose(res.imfs.sum(axis=0) + res.residue, x, atol=1e-10)
    core = slice(100, -100)
    ref = np.sin(2 * np.pi * 8 * t)
    assert np.sqrt(np.mean((res.imfs[0][core] - ref[core]) ** 2)) < 0.1


def test_rilling_tighter_thresholds_never_sift_less():
    t, x = _three_scale()
    loose = emd(x, t=t, stopping="rilling", theta1=0.5, theta2=1.0, alpha=0.5)
    tight = emd(x, t=t, stopping="rilling", theta1=0.01, theta2=0.1, alpha=0.01)
    assert tight.n_sifts[0] >= loose.n_sifts[0]


@pytest.mark.parametrize("boundary", ["mirror", "none"])
@pytest.mark.parametrize("interpolation", ["cubic", "linear"])
def test_boundary_and_interpolation_options_reconstruct(boundary, interpolation):
    t, x = _three_scale()
    res = emd(x, t=t, boundary=boundary, interpolation=interpolation)
    assert res.imfs.shape[0] >= 2
    np.testing.assert_allclose(res.imfs.sum(axis=0) + res.residue, x, atol=1e-10)


def test_invalid_option_values_are_rejected():
    x = np.sin(np.arange(50) / 3.0)
    for kw in ({"stopping": "x"}, {"boundary": "x"}, {"interpolation": "x"}):
        with pytest.raises(ValueError):
            emd(x, **kw)


def test_rilling_thresholds_are_validated():
    x = np.sin(np.arange(60) / 3.0)
    for kw in ({"theta1": 0.0}, {"theta2": -1.0}, {"alpha": 1.5}):
        with pytest.raises(ValueError):
            emd(x, stopping="rilling", **kw)
    emd(x, theta1=0.0)  # ignored unless stopping="rilling"


# ---------- natural cubic spline: values and argument errors ----------

def test_three_knot_natural_spline_has_the_hand_computed_values():
    # Knots 0, 1, 2 with values 0, 1, 0 and unit spacing: the second derivative at the
    # middle knot M solves 4 M = 6 (-1 - 1), so M = -3, and S(0.5) = 0.5 + 0.375 * 3 / 6.
    out = natural_cubic_spline([0.0, 1.0, 2.0], [0.0, 1.0, 0.0], [0.5, 1.5])
    np.testing.assert_allclose(out, [0.6875, 0.6875], atol=1e-14)


def test_spline_argument_errors_say_what_is_wrong():
    import pytest

    with pytest.raises(ValueError, match="^need at least 2 knots and len\\(xk\\) == len\\(yk\\)$"):
        natural_cubic_spline([0.0], [1.0], [0.0])
    with pytest.raises(ValueError, match="^need at least 2 knots and len\\(xk\\) == len\\(yk\\)$"):
        natural_cubic_spline([0.0, 1.0, 2.0], [1.0, 2.0], [0.5])
    with pytest.raises(ValueError, match="^knot positions must be strictly increasing$"):
        natural_cubic_spline([0.0, 1.0, 1.0], [0.0, 1.0, 2.0], [0.5])  # a repeated knot


def test_max_imfs_holds_when_the_imfs_are_asked_for_in_several_chunks(monkeypatch):
    from hht import decomposition

    monkeypatch.setattr(decomposition, "_default_chunk", lambda n: 2)
    x = np.random.default_rng(3).standard_normal(512)
    assert emd(x, max_imfs=3).imfs.shape[0] == 3
    assert emd(x, max_imfs=5).imfs.shape[0] == 5
