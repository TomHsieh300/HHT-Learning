import numpy as np
import pytest

from hht import ceemdan, decompose, eemd, emd

T = np.arange(160) / 16.0
X = np.sin(2 * np.pi * 3 * T) + 0.5 * np.sin(2 * np.pi * 0.4 * T)


def same(a, b):
    assert type(a) is type(b)
    for u, v in zip(a, b):
        if isinstance(u, np.ndarray):
            np.testing.assert_array_equal(u, v)
        else:
            assert u == v


def test_default_method_is_emd():
    same(decompose(X, T), emd(X, T))


def test_emd_forwards_its_keywords():
    kw = dict(max_imfs=2, stopping="rilling", boundary="none")
    same(decompose(X, T, method="emd", **kw), emd(X, T, **kw))


def test_eemd_matches_eemd():
    kw = dict(n_ensemble=3, noise_std=0.1, seed=5, max_imfs=3)
    same(decompose(X, T, method="eemd", **kw), eemd(X, T, **kw))


def test_ceemd_is_complementary_eemd():
    kw = dict(n_ensemble=3, seed=5, max_imfs=3)
    same(decompose(X, T, method="ceemd", **kw), eemd(X, T, complementary=True, **kw))


def test_ceemdan_matches_ceemdan():
    kw = dict(n_ensemble=3, seed=5, max_imfs=3, emd_options={"boundary": "none"})
    same(decompose(X, T, method="ceemdan", **kw), ceemdan(X, T, **kw))


def test_unknown_method_names_the_choices():
    with pytest.raises(ValueError, match="emd.*eemd.*ceemd.*ceemdan"):
        decompose(X, method="vmd")


def test_ceemd_already_implies_complementary():
    with pytest.raises(ValueError, match="complementary"):
        decompose(X, method="ceemd", complementary=True)


def test_options_of_another_method_are_a_type_error():
    with pytest.raises(TypeError):
        decompose(X, method="emd", n_ensemble=3)
    with pytest.raises(TypeError):
        decompose(X, method="ceemdan", complementary=True)


def test_a_method_added_to_the_registry_is_reachable_through_decompose(monkeypatch):
    from hht import methods

    monkeypatch.setitem(methods.METHODS, "twice", lambda x, t=None, **kw: 2 * np.asarray(x))
    np.testing.assert_array_equal(decompose([1.0, 2.0], method="twice"), [2.0, 4.0])
    with pytest.raises(ValueError, match="twice"):
        decompose([1.0], method="nope")
