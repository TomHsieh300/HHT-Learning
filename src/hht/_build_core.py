"""Build the optional compiled core: ``python -m hht._build_core``.

Looks for a C compiler (``$CC``, then gcc, clang, cc; on Windows MSVC through the Visual Studio build tools)
and writes the shared library to ``_lib`` next to ``_core.c``. Floating-point contraction and fast-math are off on purpose:
the core is meant to agree with the Python code to rounding, and they would change the rounding.
"""

from __future__ import annotations

import os
import pathlib
import shutil
import subprocess
import sys
import tempfile

from ._core import LIBRARY

SOURCE = pathlib.Path(__file__).resolve().with_name("_core.c")


def _msvc_environment() -> str | None:
    """Path of vcvars64.bat from vswhere, or None."""
    vswhere = pathlib.Path(os.environ.get("ProgramFiles(x86)", r"C:\Program Files (x86)")) / "Microsoft Visual Studio" / "Installer" / "vswhere.exe"
    if not vswhere.exists():
        return None
    out = subprocess.run(
        [str(vswhere), "-latest", "-products", "*", "-requires", "Microsoft.VisualStudio.Component.VC.Tools.x86.x64", "-property", "installationPath"],
        capture_output=True, text=True,
    ).stdout.strip()
    bat = pathlib.Path(out) / "VC" / "Auxiliary" / "Build" / "vcvars64.bat" if out else None
    return str(bat) if bat is not None and bat.exists() else None


def _build_msvc() -> pathlib.Path | None:
    """Compile with MSVC (cl on the path, or through vcvars64.bat of the build tools); None when there is no MSVC."""
    with tempfile.TemporaryDirectory() as tmp:  # the object file goes here, not next to the source
        if shutil.which("cl"):
            cmd = ["cl", "/nologo", "/O2", "/fp:precise", "/LD", str(SOURCE), f"/Fe:{LIBRARY}"]
        else:
            bat = _msvc_environment()
            if bat is None:
                return None
            script = pathlib.Path(tmp) / "build.bat"  # a script, since cmd /c mangles nested quotes
            script.write_text(f'@echo off\ncall "{bat}" >nul\ncl /nologo /O2 /fp:precise /LD "{SOURCE}" /Fe:"{LIBRARY}"\n')
            cmd = ["cmd", "/c", str(script)]
        r = subprocess.run(cmd, capture_output=True, text=True, cwd=tmp)
    if r.returncode != 0 or not LIBRARY.exists():
        raise RuntimeError(f"cl failed:\n{r.stdout}\n{r.stderr}")
    return LIBRARY


def build() -> pathlib.Path:
    """Compile _core.c to LIBRARY; returns its path or raises RuntimeError."""
    LIBRARY.parent.mkdir(exist_ok=True)
    if sys.platform == "win32":  # MSVC first: a MinGW library would need its runtime DLLs next to it
        built = _build_msvc()
        if built is not None:
            return built
    cc = next((c for c in (os.environ.get("CC"), "gcc", "clang", "cc") if c and shutil.which(c)), None)
    if cc is None:
        raise RuntimeError("no C compiler found (set CC, or install gcc or clang)")
    flags = ["-O2", "-shared", "-fPIC", "-std=c99", "-ffp-contract=off", "-fno-fast-math"]
    r = subprocess.run([cc, *flags, str(SOURCE), "-o", str(LIBRARY), "-lm"], capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"{cc} failed:\n{r.stderr}")
    return LIBRARY


if __name__ == "__main__":
    try:
        print(build())
    except RuntimeError as exc:
        sys.exit(str(exc))
