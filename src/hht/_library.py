"""Where the compiled core lives on disk (shared by the loader and the build script, which must not import each other)."""

from __future__ import annotations

import os
import pathlib
import sys

_SUFFIX = {"win32": ".dll", "darwin": ".dylib"}.get(sys.platform, ".so")
# in a folder of its own, not a package: next to the modules a ".so" would be listed as a module by pkgutil
LIBRARY = pathlib.Path(__file__).resolve().parent / "_lib" / f"hhtcore{_SUFFIX}"
if "HHT_LIBRARY" in os.environ:  # another build (a sanitizer build, a mutant) to load instead
    LIBRARY = pathlib.Path(os.environ["HHT_LIBRARY"])
