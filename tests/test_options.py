import dataclasses

import numpy as np
import pytest

from hht import EMDOptions, ceemdan, eemd


def test_defaults_are_the_documented_ones():
    o = EMDOptions()
    assert (o.stopping, o.theta1, o.theta2, o.alpha) == ("sd", 0.05, 0.5, 0.05)
    assert (o.boundary, o.interpolation) == ("mirror", "cubic")


def test_options_are_immutable():
    with pytest.raises(dataclasses.FrozenInstanceError):
        EMDOptions().boundary = "none"


@pytest.mark.parametrize(
    "bad",
    [
        {"stopping": "x"},
        {"boundary": "x"},
        {"interpolation": "x"},
        {"stopping": "rilling", "theta1": 0.0},
        {"stopping": "rilling", "theta2": -1.0},
        {"stopping": "rilling", "alpha": 1.5},
    ],
)
def test_an_invalid_option_cannot_be_constructed(bad):
    with pytest.raises(ValueError):
        EMDOptions(**bad)


def test_rilling_thresholds_are_ignored_under_sd_stopping():
    EMDOptions(theta1=0.0, alpha=7.0)


@pytest.mark.parametrize("bad", [{"max_sifts": 5}, {"sd_threshold": 0.1}, {"nonsense": 1}])
def test_a_mapping_with_unknown_keys_is_a_value_error(bad):
    with pytest.raises(ValueError, match="unknown"):
        EMDOptions.coerce(bad)


def test_coerce_accepts_none_a_mapping_or_an_instance():
    o = EMDOptions(boundary="none")
    assert EMDOptions.coerce(None) == EMDOptions()
    assert EMDOptions.coerce(o) is o
    assert EMDOptions.coerce({"boundary": "none"}) == o


def test_coerce_rejects_other_types():
    with pytest.raises(TypeError):
        EMDOptions.coerce("none")


@pytest.mark.parametrize("fn", [eemd, ceemdan])
def test_ensembles_take_the_dataclass_as_well_as_a_dict(fn):
    x = np.sin(2 * np.pi * np.arange(160) / 16) + 0.5 * np.sin(2 * np.pi * np.arange(160) / 70)
    kw = dict(n_ensemble=2, max_imfs=2, seed=4)
    a = fn(x, emd_options={"stopping": "rilling", "interpolation": "linear"}, **kw)
    b = fn(x, emd_options=EMDOptions(stopping="rilling", interpolation="linear"), **kw)
    np.testing.assert_array_equal(a.imfs, b.imfs)
