"""Building the core, and what happens when it cannot be built."""

import ctypes
import shutil
import sys

import pytest

from hht import _build_core

pytestmark = pytest.mark.reference_only  # nothing here depends on the backend


@pytest.fixture
def scratch_library(monkeypatch, tmp_path):
    """Point the build at a temporary output so the installed library is left alone."""
    target = tmp_path / "_lib" / _build_core.LIBRARY.name
    monkeypatch.setattr(_build_core, "LIBRARY", target)
    return target


def test_the_sources_are_listed_in_a_fixed_order():
    names = [p.name for p in _build_core.sources()]
    assert names == sorted(names) and "emd.c" in names and "hht_core.h" not in names


def test_the_build_produces_a_library_that_loads_and_reports_its_abi(scratch_library):
    try:
        built = _build_core.build()
    except RuntimeError as exc:
        if "no C compiler" in str(exc):
            pytest.skip("no C compiler on this machine")
        raise
    assert built == scratch_library and built.exists()
    assert ctypes.CDLL(str(built)).hht_abi_version() == 2


def test_a_missing_compiler_is_reported_by_name(monkeypatch, scratch_library):
    monkeypatch.delenv("CC", raising=False)
    monkeypatch.setattr(shutil, "which", lambda name: None)
    monkeypatch.setattr(_build_core, "_msvc_environment", lambda: None)
    with pytest.raises(RuntimeError, match="no C compiler found .set CC"):
        _build_core.build()


@pytest.mark.skipif(sys.platform == "win32", reason="the unix command line")
def test_compiler_output_is_part_of_the_error(monkeypatch, scratch_library, tmp_path):
    (tmp_path / "bad.c").write_text("this is not C")
    monkeypatch.setattr(_build_core, "SOURCE_DIR", tmp_path)
    cc = next((c for c in ("gcc", "clang", "cc") if shutil.which(c)), None)
    if cc is None:
        pytest.skip("no C compiler on this machine")
    with pytest.raises(RuntimeError, match=f"{cc} failed"):
        _build_core._build_unix(cc)


def test_without_visual_studio_there_is_no_msvc_environment(monkeypatch, tmp_path):
    monkeypatch.setenv("ProgramFiles(x86)", str(tmp_path))
    assert _build_core._msvc_environment() is None


def test_warnings_are_errors_only_when_asked(monkeypatch):
    monkeypatch.delenv("HHT_WERROR", raising=False)
    assert not _build_core._warnings_are_errors()
    monkeypatch.setenv("HHT_WERROR", "1")
    assert _build_core._warnings_are_errors()
