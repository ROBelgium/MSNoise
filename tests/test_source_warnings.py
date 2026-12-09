"""No SyntaxWarning (invalid escape sequences in docstrings) in the package."""
import pathlib
import warnings

ROOT = pathlib.Path(__file__).resolve().parents[1] / "msnoise"


def test_no_syntax_warning():
    bad = []
    for path in sorted(ROOT.rglob("*.py")):
        with warnings.catch_warnings():
            warnings.simplefilter("error", SyntaxWarning)
            try:
                compile(path.read_text(encoding="utf-8"), str(path), "exec")
            except SyntaxWarning as e:
                bad.append(f"{path.relative_to(ROOT)}: {e}")
    assert not bad, "\n".join(bad)
