"""Where the compiled core lives on disk (shared by the loader and the build script, which must not import each other)."""

from __future__ import annotations

import hashlib
import os
import pathlib
import sys

_SUFFIX = {"win32": ".dll", "darwin": ".dylib"}.get(sys.platform, ".so")
# in a folder of its own, not a package: next to the modules a ".so" would be listed as a module by pkgutil
LIBRARY = pathlib.Path(__file__).resolve().parent / "_lib" / f"hhtcore{_SUFFIX}"
if "HHT_LIBRARY" in os.environ:  # another build (a sanitizer build, a mutant) to load instead
    LIBRARY = pathlib.Path(os.environ["HHT_LIBRARY"])

SOURCE_DIR = pathlib.Path(__file__).resolve().parent / "_c"


def stamp_of(library: pathlib.Path) -> pathlib.Path:
    """The file next to a library that names the sources it was built from (written by the build script only)."""
    return library.with_name(library.name + ".sha256")


def source_digest() -> str:
    """SHA-256 of the C sources and headers, by name, with line endings normalised (a checkout may convert them)."""
    digest = hashlib.sha256()
    for path in sorted([*SOURCE_DIR.glob("*.c"), *SOURCE_DIR.glob("*.h")], key=lambda p: p.name):
        digest.update(path.name.encode() + b"\0" + path.read_bytes().replace(b"\r\n", b"\n") + b"\0")
    return digest.hexdigest()
