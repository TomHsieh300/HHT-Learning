"""Boundaries of the pure functions that decide when sifting and EMD stop."""

import numpy as np
import pytest

from hht import EMDOptions, ceemdan, eemd, emd, find_extrema
from hht.decomposition import (
    _envelope,
    _is_exhausted,
    _made_no_progress,
    _rilling_converged,
    _sd_converged,
)

ZIGZAG = np.array([0.0, 1.0, 0.0, -1.0, 0.0, 1.0, 0.0])  # 3 extrema


# ---------- SD criterion ----------

def test_sd_converges_strictly_below_the_threshold():
    h = np.array([1.0, 1.0])
    mean = np.array([0.5, 0.5])  # sd = 0.5 / 2 = 0.25 exactly
    assert _sd_converged(h, mean, 0.25 + 1e-12)
    assert not _sd_converged(h, mean, 0.25)
    assert not _sd_converged(h, mean, 0.1)


def test_sd_of_a_zero_signal_counts_as_converged():
    z = np.zeros(4)
    assert _sd_converged(z, z, 1e-9)


# ---------- Rilling criterion ----------

def test_an_oscillation_through_exact_zeros_is_an_imf_for_rilling():
    """[0, 1, 0, -1, ...] crosses zero at every zero sample: one IMF, found at once, not 100 sifts."""
    res = emd(np.tile([0.0, 1.0, 0.0, -1.0], 16), stopping="rilling")
    assert res.imfs.shape[0] == 1 and res.n_sifts[0] <= 2


def test_a_crossing_between_tiny_values_is_still_a_crossing():
    """The sign decides, not the product: 1e-200 * -1e-200 underflows to -0.0, which is not < 0."""
    tiny = 1e-200 * np.array([1.0, -1.0, 1.0, -1.0, 1.0])
    amp = np.ones(5)
    assert _rilling_converged(tiny, 0.01 + amp, 0.01 - amp, 4, EMDOptions())


def test_touching_zero_without_changing_sign_is_not_a_crossing():
    h = np.array([1.0, 0.0, 1.0, -1.0, 0.0, 0.0, -1.0, 1.0])  # crosses twice: 1 -> -1 and -1 -> 1
    amp = np.ones(8)
    opts = EMDOptions()
    assert _rilling_converged(h, 0.01 + amp, 0.01 - amp, 3, opts)
    assert not _rilling_converged(h, 0.01 + amp, 0.01 - amp, 5, opts)

def _rilling_case(sigma, n_extrema=4):
    """h has 4 zero crossings; mean/amp give a constant sigma."""
    h = np.array([1.0, -1.0, 1.0, -1.0, 1.0])
    amp = np.ones(5)
    upper, lower = sigma * amp + amp, sigma * amp - amp  # mean = sigma, amp = 1
    return h, upper, lower, n_extrema


def test_rilling_thresholds_are_strict():
    o = EMDOptions(stopping="rilling", theta1=0.25, theta2=0.5, alpha=0.0)
    assert not _rilling_converged(*_rilling_case(0.25), o)  # sigma == theta1
    assert _rilling_converged(*_rilling_case(0.2), o)
    o2 = EMDOptions(stopping="rilling", theta1=0.5, theta2=0.25, alpha=0.0)
    assert not _rilling_converged(*_rilling_case(0.25), o2)  # sigma == theta2


def test_rilling_alpha_allows_a_fraction_of_samples_above_theta1():
    h, up, lo, n = _rilling_case(0.2)
    up[0], lo[0] = 1.0 + 0.4, -1.0 + 0.4  # sigma 0.4 at one of 5 samples
    ok = EMDOptions(stopping="rilling", theta1=0.25, theta2=0.5, alpha=0.2)
    assert _rilling_converged(h, up, lo, n, ok)  # 4/5 = 1 - alpha exactly
    assert not _rilling_converged(h, up, lo, n, EMDOptions(stopping="rilling", theta1=0.25, theta2=0.5, alpha=0.1))


def test_rilling_extrema_must_match_zero_crossings_within_one():
    h, up, lo, _ = _rilling_case(0.1)  # 4 zero crossings
    o = EMDOptions(stopping="rilling", theta1=0.5, theta2=0.9)
    assert _rilling_converged(h, up, lo, 5, o)
    assert _rilling_converged(h, up, lo, 3, o)
    assert not _rilling_converged(h, up, lo, 6, o)
    assert not _rilling_converged(h, up, lo, 2, o)


def test_rilling_counts_a_touching_zero_as_no_crossing():
    h = np.array([1.0, 0.0, -1.0])  # one sign change, but products are 0 and 0
    up, lo = np.full(3, 1.1), np.full(3, -1.0)
    assert _rilling_converged(h, up, lo, 1, EMDOptions(stopping="rilling"))
    assert not _rilling_converged(h, up, lo, 3, EMDOptions(stopping="rilling"))


def test_rilling_never_converges_where_the_envelopes_touch():
    h, _, _, n = _rilling_case(0.0)
    flat = np.zeros(5)
    assert not _rilling_converged(h, flat, flat, n, EMDOptions(stopping="rilling"))


# ---------- decomposition guards ----------

def test_exhausted_needs_fewer_than_three_extrema():
    assert not _is_exhausted(ZIGZAG, float(ZIGZAG @ ZIGZAG))
    assert _is_exhausted(ZIGZAG[:4], 1.0)  # 2 extrema
    assert _is_exhausted(np.arange(10.0), 285.0)  # monotonic


def test_exhausted_when_only_rounding_noise_is_left():
    total = float(ZIGZAG @ ZIGZAG)
    assert not _is_exhausted(ZIGZAG, total * 10.0)  # energy 1e-24 * 10 total still above
    assert _is_exhausted(ZIGZAG * 1e-13, total)  # energy 4e-26 * total... below 1e-24 * total


def test_no_progress_when_the_mode_is_negligible():
    r = np.array([1.0, -1.0])
    assert _made_no_progress(r * 1e-11, r)
    assert not _made_no_progress(r * 1e-9, r)


# ---------- envelope fallback ----------

def test_envelope_without_two_knots_holds_one_value_or_zero():
    t = np.arange(6.0)
    x = np.array([0.0, 3.0, 0.0, 0.0, 0.0, 0.0])
    none = EMDOptions(boundary="none")
    np.testing.assert_array_equal(_envelope(t, x, np.array([1]), none), np.full(6, 3.0))
    np.testing.assert_array_equal(_envelope(t, x, np.array([], dtype=int), none), np.zeros(6))


# ---------- find_extrema size boundary ----------

def test_find_extrema_works_from_three_samples():
    mx, mn = find_extrema(np.array([0.0, 1.0, 0.0]))
    assert list(mx) == [1] and list(mn) == []
    for short in ([], [1.0], [1.0, 2.0]):
        mx, mn = find_extrema(np.array(short))
        assert mx.size == 0 and mn.size == 0
        assert mx.dtype == np.intp and mn.dtype == np.intp


def test_find_extrema_of_a_constant_signal_is_empty_and_typed():
    mx, mn = find_extrema(np.ones(5))
    assert mx.shape == (0,) and mx.dtype == np.intp and mn.dtype == np.intp


# ---------- behaviour of the whole decomposition ----------

def _two_tones(n=400):
    t = np.arange(n) / 50.0
    return t, np.sin(2 * np.pi * 6 * t) + 1.5 * np.sin(2 * np.pi * 0.7 * t)


def test_emd_does_not_depend_on_where_the_time_axis_starts():
    t, x = _two_tones()
    a, b = emd(x, t=t), emd(x, t=t + 100.0)
    assert a.n_sifts == b.n_sifts
    np.testing.assert_allclose(a.imfs, b.imfs, atol=1e-8)


def test_a_monotonic_signal_has_no_imfs_and_keeps_its_shape():
    x = np.arange(16.0)
    for res in (emd(x), ceemdan(x, n_ensemble=2, seed=0), eemd(x, n_ensemble=2, seed=0)):
        assert res.residue.shape == (16,)
    assert emd(x).imfs.shape == (0, 16)
    c = ceemdan(x, n_ensemble=3, seed=0)
    assert c.imfs.shape == (0, 16) and c.n_trials == 3 and c.imfs_std is None
    np.testing.assert_array_equal(c.residue, x)


@pytest.mark.parametrize("run", ["eemd", "ceemdan"])
def test_without_noise_an_ensemble_method_reduces_to_emd(run):
    # Uneven sampling and a forced 1-sift cap make t, sd_threshold and max_sifts
    # all visible in the result, so a dropped argument changes it.
    n = 300
    t = np.cumsum(1.0 + 0.5 * np.sin(np.arange(n) / 7.0)) / 40.0
    x = np.sin(2 * np.pi * 5 * t) + 1.5 * np.sin(2 * np.pi * 0.6 * t)
    kw = dict(sd_threshold=0.0, max_sifts=1)
    plain = emd(x, t=t, **kw)
    assert plain.n_sifts[0] == 1
    assert not np.allclose(plain.imfs[0], emd(x, t=t).imfs[0])  # the cap matters
    assert not np.allclose(plain.imfs[0], emd(x, **kw).imfs[0])  # so does t
    fn = eemd if run == "eemd" else ceemdan
    ens = fn(x, t=t, n_ensemble=2, noise_std=0.0, seed=1, max_imfs=plain.imfs.shape[0], **kw)
    np.testing.assert_allclose(ens.imfs, plain.imfs, atol=1e-10)
    np.testing.assert_allclose(ens.residue, plain.residue, atol=1e-10)


def test_ensemble_defaults():
    import inspect

    for fn in (eemd, ceemdan):
        p = inspect.signature(fn).parameters
        assert (p["n_ensemble"].default, p["noise_std"].default) == (100, 0.2)
    from hht import instantaneous_frequency

    assert inspect.signature(instantaneous_frequency).parameters["fs"].default == 1.0


def test_ensemble_sample_count_and_mode_count_boundaries():
    x8 = np.sin(np.arange(8.0))
    eemd(x8, n_ensemble=1, seed=0)  # exactly 8 samples is enough
    eemd(x8, n_ensemble=1, seed=0, max_imfs=1)  # a single mode is allowed
    with pytest.raises(ValueError):
        eemd(x8, n_ensemble=1, max_imfs=0)
    with pytest.raises(ValueError):
        eemd(x8, n_ensemble=0)
    with pytest.raises(ValueError):
        eemd(x8, noise_std=-0.1)
