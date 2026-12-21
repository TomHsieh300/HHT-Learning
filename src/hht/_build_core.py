"""Build the optional compiled core: ``python -m hht._build_core``.

Looks for a C compiler (``$CC``, then gcc, clang, cc; on Windows MSVC through the Visual Studio build tools)
and writes the shared library to ``_lib`` next to the sources in ``_c``. The library is compiled in a temporary
folder and then put in place, so a failed build leaves the old library as it was, a library that a running
process holds is replaced all the same, and no build files are left next to it. Next to it goes the digest of
the sources it was built from, which the loader compares with the sources it finds. Floating-point contraction and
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
import time

from ._library import LIBRARY, SOURCE_DIR, source_digest, stamp_of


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


def _msvc_command(out: pathlib.Path) -> list[str]:
    flags = ["/nologo", "/O2", "/fp:precise", "/W4", "/LD", f"/I{SOURCE_DIR}"]
    if _warnings_are_errors():
        flags.append("/WX")
    return ["cl", *flags, *map(str, sources()), f"/Fe:{out}"]


def _build_msvc(tmp: pathlib.Path) -> pathlib.Path | None:
    """Compile with MSVC (cl on the path, or through vcvars64.bat of the build tools) into tmp; None when there is no MSVC."""
    out = tmp / LIBRARY.name  # the object, import library and export files go to tmp with it
    if shutil.which("cl"):
        cmd = _msvc_command(out)
    else:
        bat = _msvc_environment()
        if bat is None:
            return None
        script = tmp / "build.bat"  # a script, since cmd /c mangles nested quotes
        line = subprocess.list2cmdline(_msvc_command(out))
        script.write_text(f'@echo off\ncall "{bat}" >nul\n{line}\n')
        cmd = ["cmd", "/c", str(script)]
    r = subprocess.run(cmd, capture_output=True, text=True, errors="replace", cwd=tmp)
    if r.returncode != 0 or not out.exists():
        raise RuntimeError(f"cl failed:\n{r.stdout}\n{r.stderr}")
    return out


def _build_unix(cc: str, tmp: pathlib.Path) -> pathlib.Path:
    """Compile with cc into tmp."""
    out = tmp / LIBRARY.name
    flags = ["-O2", "-shared", "-fPIC", "-std=c99", "-Wall", "-Wextra", "-ffp-contract=off", "-fno-fast-math", f"-I{SOURCE_DIR}"]
    if _warnings_are_errors():
        flags.append("-Werror")
    r = subprocess.run([cc, *flags, *map(str, sources()), "-o", str(out), "-lm"], capture_output=True, text=True, errors="replace")
    if r.returncode != 0:
        raise RuntimeError(f"{cc} failed:\n{r.stderr}")
    return out


def _install(built: pathlib.Path, digest: str) -> pathlib.Path:
    """Put the library built in a temporary folder at LIBRARY, with the digest of its sources next to it.

    A library that a process has loaded cannot be overwritten on Windows, but it can be renamed: the old one is
    moved aside first and deleted once no process holds it (by this build, or by a later one).
    """
    staged = LIBRARY.with_name(LIBRARY.name + ".new")
    shutil.copyfile(built, staged)  # the temporary folder may be on another drive, where a rename cannot go
    if LIBRARY.exists():
        os.replace(LIBRARY, LIBRARY.with_name(f"{LIBRARY.name}.old-{os.getpid()}-{time.monotonic_ns()}"))
    os.replace(staged, LIBRARY)
    stamp_of(LIBRARY).write_text(digest)
    for old in LIBRARY.parent.glob(LIBRARY.name + ".old-*"):
        try:
            old.unlink()
        except OSError:
            pass  # still loaded somewhere
    return LIBRARY


def _compile(tmp: pathlib.Path) -> pathlib.Path:
    if sys.platform == "win32":  # MSVC first: a MinGW library would need its runtime DLLs next to it
        built = _build_msvc(tmp)
        if built is not None:
            return built
    cc = next((c for c in (os.environ.get("CC"), "gcc", "clang", "cc") if c and shutil.which(c)), None)
    if cc is None:
        raise RuntimeError("no C compiler found (set CC, or install gcc or clang)")
    return _build_unix(cc, tmp)


def build() -> pathlib.Path:
    """Compile the sources to LIBRARY; returns its path or raises RuntimeError (and then leaves LIBRARY as it was)."""
    digest = source_digest()  # of the sources as they are when the compiler reads them
    LIBRARY.parent.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        return _install(_compile(pathlib.Path(tmp)), digest)


if __name__ == "__main__":
    try:
        print(build())
    except RuntimeError as exc:
        sys.exit(str(exc))
