"""CRAP score of every function of src/hht: complexity**2 * (1 - coverage)**3 + complexity.

Run:  python -m coverage run -m pytest -q -p no:cacheprovider && python tools/crap.py [limit]

Complexity is the cyclomatic complexity of radon; coverage is the share of the function's statements that the
last ``coverage run`` executed. Prints the functions whose score exceeds ``limit`` (default 10), worst first,
and exits 1 when there are any.
"""

from __future__ import annotations

import pathlib
import sys

import coverage
from radon.complexity import cc_visit

ROOT = pathlib.Path(__file__).resolve().parents[1]


def function_scores(cov: coverage.Coverage, path: pathlib.Path):
    _, statements, _, missing, _ = cov.analysis2(str(path))
    for block in cc_visit(path.read_text(encoding="utf8")):
        inside = [s for s in statements if block.lineno <= s <= block.endline]
        covered = 1.0 if not inside else 1.0 - len([s for s in inside if s in missing]) / len(inside)
        yield block, block.complexity**2 * (1.0 - covered) ** 3 + block.complexity, covered


def main(limit: float) -> int:
    cov = coverage.Coverage()
    cov.load()
    rows = []
    for path in sorted((ROOT / "src" / "hht").glob("*.py")):
        try:
            rows += [(score, path.name, b.name, b.complexity, cover) for b, score, cover in function_scores(cov, path)]
        except coverage.exceptions.NoSource:
            continue
    worst = sorted((r for r in rows if r[0] > limit), reverse=True)
    for score, module, name, cc, cover in worst:
        print(f"{score:7.1f}  CC {cc:3d}  cov {cover:4.0%}  {module}:{name}")
    print(f"{len(rows)} functions, {len(worst)} above {limit:g}")
    return 1 if worst else 0


if __name__ == "__main__":
    sys.exit(main(float(sys.argv[1]) if len(sys.argv) > 1 else 10.0))
