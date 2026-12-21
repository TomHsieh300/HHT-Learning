"""Every number and code that the Python layer and the C core must agree on is the same in both.

The C sources are read as text, so this runs without a compiler or a built library: a change made on one
side only fails here, in every CI job, before any parity test could notice a difference in a result.
"""

import re

import pytest

from hht import _core, decomposition
from hht._kernels import FOLLOW_RULES
from hht._library import SOURCE_DIR


def _c_text() -> str:
    return "\n".join(p.read_text() for p in sorted([*SOURCE_DIR.glob("*.c"), *SOURCE_DIR.glob("*.h")]))


def _define(name: str) -> float:
    found = re.findall(rf"^#define {name} (\S+)", _c_text(), flags=re.MULTILINE)
    assert len(found) == 1, f"{name} must be defined exactly once in the C sources, found {found}"
    return float(found[0])


def _enum(name: str) -> dict[str, int]:
    body = re.search(rf"enum {name} \{{(.*?)\}};", _c_text(), flags=re.DOTALL)
    assert body, name
    return {k: int(v) for k, v in re.findall(r"(\w+)\s*=\s*(-?\d+)", body.group(1))}


@pytest.mark.parametrize(
    ("c_name", "python_value"),
    [
        ("EXHAUSTED_ENERGY", decomposition.EXHAUSTED_ENERGY),
        ("NO_PROGRESS_ENERGY", decomposition.NO_PROGRESS_ENERGY),
        ("MIN_EXTREMA", decomposition.MIN_EXTREMA),
        ("MIRRORED", decomposition.MIRRORED),
        ("HHT_ABI_VERSION", _core.ABI_VERSION),
    ],
)
def test_thresholds_and_counts_are_the_same_in_c(c_name, python_value):
    assert _define(c_name) == python_value


@pytest.mark.parametrize(
    ("enum", "mapping", "prefix"),
    [
        ("hht_stopping", _core._STOPPING, "HHT_STOP_"),
        ("hht_boundary", _core._BOUNDARY, "HHT_BOUNDARY_"),
        ("hht_interpolation", _core._INTERPOLATION, "HHT_INTERP_"),
        ("hht_rule", _core._RULE, "HHT_RULE_"),
    ],
)
def test_option_codes_are_the_c_enums(enum, mapping, prefix):
    assert {prefix + name.upper(): code for name, code in mapping.items()} == _enum(enum)


def test_the_follow_rules_are_the_ones_the_core_can_run():
    assert tuple(_core._RULE) == FOLLOW_RULES


def test_every_error_status_of_the_core_has_its_message():
    statuses = {code for code in _enum("hht_status").values() if code != 0}
    assert set(_core._ERRORS) == statuses
