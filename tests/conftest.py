"""Every test runs once on the NumPy reference and once on the compiled core.

The core variant is skipped when the library is not built, unless HHT_CORE=1 is set in the environment of the
run: that is the run that must exercise the core, and there a missing core fails the run instead of skipping.
A test that pins the reference alone (its internals, the numba path), or that compares the two itself, carries
``@pytest.mark.reference_only`` and runs once.
"""

import os

import pytest

from hht import _core

CORE_REQUIRED = os.environ.get("HHT_CORE") == "1"


def pytest_configure(config):
    config.addinivalue_line("markers", "reference_only: pins the NumPy reference; not run against the core")


def pytest_collection_modifyitems(config, items):
    """Drop the core variant of the tests that run once."""
    def is_repeat(item):
        return item.get_closest_marker("reference_only") and item.callspec.params.get("backend") == "core"

    kept = [i for i in items if not is_repeat(i)]
    config.hook.pytest_deselected(items=[i for i in items if i not in kept])
    items[:] = kept


@pytest.fixture(params=["reference", "core"], autouse=True)
def backend(request, monkeypatch):
    """Select the implementation with HHT_CORE for the duration of one test."""
    if request.param == "core":
        if not _core.available():
            if CORE_REQUIRED:
                pytest.fail("HHT_CORE=1 but the compiled core is not built: python -m hht._build_core")
            pytest.skip("compiled core not built (python -m hht._build_core)")
    monkeypatch.setenv("HHT_CORE", "1" if request.param == "core" else "0")
    return request.param
