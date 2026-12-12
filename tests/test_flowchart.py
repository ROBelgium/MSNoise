"""Flow charts drawn from ``# flow:`` comments (doc/_ext/msnoise_flowchart.py)."""
import pathlib
import re
import shutil
import subprocess
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "doc" / "_ext"))
from msnoise_flowchart import flow_dot  # noqa: E402


def _targets():
    out = set()
    for p in (ROOT / "msnoise").rglob("*.py"):
        out.update(re.findall(r"\.\. msnoise-flow:: ([\w.]+)", p.read_text(encoding="utf-8")))
    return sorted(out)


@pytest.mark.parametrize("qualname", _targets())
def test_flow_chart(qualname):
    dot = flow_dot(qualname)
    assert "START" in dot and "END" in dot
    if shutil.which("dot"):
        subprocess.run(["dot", "-Tsvg"], input=dot.encode(), check=True,
                       capture_output=True)


def _sample(a, b):
    # flow: ? each item
    for x in a:
        # flow: ? skip it?
        if x is None:
            continue
        # flow: Use it
        b.append(x)
    # flow: Done  # noqa: ERA001
    return b


def test_structure():
    dot = flow_dot(f"{__name__}._sample")
    assert 'label="each item"' in dot and "shape=hexagon" in dot
    assert 'label="skip it?"' in dot and "shape=diamond" in dot
    # continue goes back to the loop head, as a dashed back edge
    assert re.search(r"n2 -> n1 \[label=\"yes\", constraint=false", dot)
    assert 'n1 -> n4 [label="done"]' in dot


def _misplaced():
    # flow: ? not above an if
    return 1


def test_misplaced_decision():
    with pytest.raises(ValueError, match="just above an if"):
        flow_dot(f"{__name__}._misplaced")


def test_flow_comments_fit_a_box():
    """``# flow:`` comments are box labels: at most 80 characters."""
    import pathlib
    import re
    root = pathlib.Path(__file__).resolve().parents[1] / "msnoise"
    long = [f"{p.relative_to(root)}:{i}" for p in root.rglob("*.py")
            for i, line in enumerate(p.read_text(encoding="utf-8").splitlines(), 1)
            if (m := re.search(r"# flow: (.*)$", line)) and len(m.group(1)) > 80]
    assert not long, long
