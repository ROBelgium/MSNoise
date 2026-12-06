"""Links to the documentation printed by ``--help`` point to existing pages."""
import pathlib
import re

ROOT = pathlib.Path(__file__).resolve().parents[1]


def test_cli_doc_links():
    src = (ROOT / "msnoise" / "scripts" / "msnoise.py").read_text(encoding="utf-8")
    pages = re.findall(r"https://docs\.msnoise\.org/latest/([\w/]+)\.html", src)
    assert pages
    missing = [p for p in pages if not (ROOT / "doc" / f"{p}.rst").is_file()]
    assert not missing, missing
