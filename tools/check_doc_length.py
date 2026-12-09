"""Warn about docstrings longer than MAX lines (CI job "lint", warnings only).

Exempt: the module and ``main()`` docstrings of the workflow steps
(``s??_*.py``: the user documentation of each step), ``msnoise/guide``
(documentation pages) and the CLI (``--help`` text).
"""
import ast
import pathlib
import sys

MAX = 12
ROOT = pathlib.Path(__file__).resolve().parents[1] / "msnoise"


def offenders():
    for path in sorted(ROOT.rglob("*.py")):
        rel = path.relative_to(ROOT.parent)
        if {"guide", "test", "scripts"} & set(rel.parts):
            continue
        step = path.name[:1] == "s" and path.name[1:3].isdigit()
        tree = ast.parse(path.read_text(encoding="utf-8"))
        nodes = [tree] + [n for n in ast.walk(tree) if isinstance(
            n, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef))]
        for node in nodes:
            doc = ast.get_docstring(node)
            if not doc:
                continue
            name = getattr(node, "name", "<module>")
            if step and name in ("<module>", "main"):
                continue
            n = doc.count("\n") + 1
            if n > MAX:
                yield rel, getattr(node, "lineno", 1), name, n


if __name__ == "__main__":
    found = list(offenders())
    for rel, line, name, n in found:
        print(f"::warning file={rel},line={line}::docstring of {name}: "
              f"{n} lines (> {MAX})")
    print(f"{len(found)} docstring(s) longer than {MAX} lines", file=sys.stderr)
