"""Build the optional compiled core: ``python -m hht._build_core``.

Looks for a C compiler (``$CC``, then gcc, clang, cc; on Windows MSVC through the Visual Studio build tools)
and writes the shared library to ``_lib`` next to the sources in ``_c``. Floating-point contraction and
fast-math are off on purpose: the core is meant to agree with the Python reference to rounding, and they
would change the rounding. ``HHT_WERROR=1`` turns warnings into errors (what the tests of the core set).
"""

from __future__ import annotations

import os
import pathlib
import shutil
import subprocess
import sys
import tempfile

from ._library import LIBRARY

SOURCE_DIR = pathlib.Path(__file__).resolve().parent / "_c"


def sources() -> list[pathlib.Path]:
    """The translation units of the core, in a fixed order."""
    return sorted(SOURCE_DIR.glob("*.c"))


def _warnings_are_errors() -> bool:
    return os.environ.get("HHT_WERROR") == "1"


def _msvc_environment() -> str | None:
    """Path of vcvars64.bat from vswhere, or None."""
    vswhere = pathlib.Path(os.environ.get("ProgramFiles(x86)", r"C:\Program Files (x86)")) / "Microsoft Visual Studio" / "Installer" / "vswhere.exe"
    if not vswhere.exists():
        return None
    out = subprocess.run(
        [str(vswhere), "-latest", "-products", "*", "-requires", "Microsoft.VisualStudio.Component.VC.Tools.x86.x64", "-property", "installationPath"],
        capture_output=True, text=True, errors="replace",
    ).stdout.strip()
    bat = pathlib.Path(out) / "VC" / "Auxiliary" / "Build" / "vcvars64.bat" if out else None
    return str(bat) if bat is not None and bat.exists() else None


def _msvc_command() -> list[str]:
    flags = ["/nologo", "/O2", "/fp:precise", "/W4", "/LD", f"/I{SOURCE_DIR}"]
    if _warnings_are_errors():
        flags.append("/WX")
    return ["cl", *flags, *map(str, sources()), f"/Fe:{LIBRARY}"]


def _build_msvc() -> pathlib.Path | None:
    """Compile with MSVC (cl on the path, or through vcvars64.bat of the build tools); None when there is no MSVC."""
    with tempfile.TemporaryDirectory() as tmp:  # the object files go here, not next to the sources
        if shutil.which("cl"):
            cmd = _msvc_command()
        else:
            bat = _msvc_environment()
            if bat is None:
                return None
            script = pathlib.Path(tmp) / "build.bat"  # a script, since cmd /c mangles nested quotes
            line = subprocess.list2cmdline(_msvc_command())
            script.write_text(f'@echo off\ncall "{bat}" >nul\n{line}\n')
            cmd = ["cmd", "/c", str(script)]
        r = subprocess.run(cmd, capture_output=True, text=True, errors="replace", cwd=tmp)
    if r.returncode != 0 or not LIBRARY.exists():
        raise RuntimeError(f"cl failed:\n{r.stdout}\n{r.stderr}")
    return LIBRARY


def _build_unix(cc: str) -> pathlib.Path:
    flags = ["-O2", "-shared", "-fPIC", "-std=c99", "-Wall", "-Wextra", "-ffp-contract=off", "-fno-fast-math", f"-I{SOURCE_DIR}"]
    if _warnings_are_errors():
        flags.append("-Werror")
    r = subprocess.run([cc, *flags, *map(str, sources()), "-o", str(LIBRARY), "-lm"], capture_output=True, text=True, errors="replace")
    if r.returncode != 0:
        raise RuntimeError(f"{cc} failed:\n{r.stderr}")
    return LIBRARY


def build() -> pathlib.Path:
    """Compile the sources to LIBRARY; returns its path or raises RuntimeError."""
    LIBRARY.parent.mkdir(exist_ok=True)
    if sys.platform == "win32":  # MSVC first: a MinGW library would need its runtime DLLs next to it
        built = _build_msvc()
        if built is not None:
            return built
    cc = next((c for c in (os.environ.get("CC"), "gcc", "clang", "cc") if c and shutil.which(c)), None)
    if cc is None:
        raise RuntimeError("no C compiler found (set CC, or install gcc or clang)")
    return _build_unix(cc)


if __name__ == "__main__":
    try:
        print(build())
    except RuntimeError as exc:
        sys.exit(str(exc))
