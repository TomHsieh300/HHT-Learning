"""Manual mutation testing of the C core: change one operator or constant at a time, rebuild, run the tests.

Run (Linux or WSL, gcc):  python tools/mutate_c.py [jobs]

Every mutant is built into a temporary directory and loaded through HHT_LIBRARY, so the sources and the installed
library are never touched. Two checks look at it: the sanitizer driver (tests/c/driver*.c, built with AddressSanitizer
and UBSan) and the test files below. A mutant is *killed* when either fails, and *survives* when both pass: a survivor
is either an equivalent mutation (the program means the same) or a gap in the tests.
"""

from __future__ import annotations

import os
import pathlib
import re
import subprocess
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor

ROOT = pathlib.Path(__file__).resolve().parents[1]
SOURCES = ROOT / "src" / "hht" / "_c"
TESTS = ["tests/test_kernels.py", "tests/test_ensemble_backends.py"]
SWAPS = [("<=", "<"), ("<", "<="), (">=", ">"), (">", ">="), ("==", "!="), ("!=", "=="), ("&&", "||"), ("||", "&&"),
         (" + ", " - "), (" - ", " + "), (" * ", " / "), (" / ", " * "), ("++", "--"), ("0.5", "0.25"), ("2.0", "3.0"),
         ("1e-24", "1e-23"), ("1e-20", "1e-19")]
CODE = re.compile(r"^\s*(?!/\*|\*|//|#)\S")


def candidates() -> list[tuple[pathlib.Path, int, int, str, str]]:
    """(file, line index, column, old, new) for every swap that applies to a line of code."""
    found = []
    for path in sorted(SOURCES.glob("*.c")):
        for number, line in enumerate(path.read_text().splitlines()):
            if not CODE.match(line):
                continue
            code = line.split("/*")[0]
            for old, new in SWAPS:
                for m in re.finditer(re.escape(old), code):
                    if old in ("<", ">", "-") and code[m.end() : m.end() + 1] in ("=", ">") or code[m.start() - 1 : m.start()] in ("<", ">", "-"):
                        continue  # part of a longer operator
                    found.append((path, number, m.start(), old, new))
    return found


def driver_fails(work: pathlib.Path) -> bool:
    """Build the sanitizer driver against the mutated sources in `work` and run it; True when it reports or hangs."""
    sources = [*map(str, sorted(work.glob("*.c"))), *map(str, sorted((ROOT / "tests" / "c").glob("driver*.c")))]
    flags = ["-std=c99", "-O1", "-g", "-fsanitize=address,undefined", "-fno-sanitize-recover=undefined", f"-I{work}"]
    if subprocess.run(["gcc", *flags, *sources, "-o", str(work / "driver"), "-lm"], capture_output=True).returncode != 0:
        return False  # the library build below reports a mutant that does not compile
    try:
        return subprocess.run([str(work / "driver")], capture_output=True, timeout=60).returncode != 0
    except subprocess.TimeoutExpired:
        return True


def run_mutant(job: tuple[pathlib.Path, int, int, str, str]) -> tuple[bool, str]:
    path, number, column, old, new = job
    label = f"{path.name}:{number + 1}:{column} {old.strip()} -> {new.strip()}"
    with tempfile.TemporaryDirectory() as tmp:
        work = pathlib.Path(tmp)
        for f in SOURCES.iterdir():
            (work / f.name).write_text(f.read_text())
        lines = (work / path.name).read_text().splitlines()
        line = lines[number]
        lines[number] = line[:column] + new + line[column + len(old) :]
        (work / path.name).write_text("\n".join(lines) + "\n")
        if driver_fails(work):
            return True, label + " (driver)"
        library = work / "mutant.so"
        build = subprocess.run(["gcc", "-std=c99", "-O1", "-shared", "-fPIC", "-ffp-contract=off", f"-I{work}", *map(str, sorted(work.glob("*.c"))), "-o", str(library), "-lm"], capture_output=True)
        if build.returncode != 0:
            return True, label + " (does not compile)"
        env = dict(os.environ, HHT_CORE="1", HHT_LIBRARY=str(library), PYTHONPATH=str(ROOT / "src"))
        try:
            run = subprocess.run([sys.executable, "-m", "pytest", "-q", "-x", "-p", "no:cacheprovider", *TESTS], cwd=ROOT, env=env, capture_output=True, timeout=300)
        except subprocess.TimeoutExpired:
            return True, label + " (timeout)"
        return run.returncode != 0, label


def main(jobs: int) -> int:
    mutants = candidates()
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        results = list(pool.map(run_mutant, mutants))
    survivors = [label for killed, label in results if not killed]
    print(f"{len(results) - len(survivors)} of {len(results)} mutants killed")
    for label in survivors:
        print("SURVIVED", label)
    return 1 if survivors else 0


if __name__ == "__main__":
    sys.exit(main(int(sys.argv[1]) if len(sys.argv) > 1 else os.cpu_count() or 1))
