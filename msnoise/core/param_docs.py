"""Parameter documentation, read from the ``config_<category>.csv`` files.

One source for the web interface, ``msnoise config list/explain`` and the
documentation. Columns: ``name, default, definition, type, possible_values``
(seeded into the database) and ``unit, level`` (documentation only).

``level`` is ``essential`` (shown first), ``advanced`` (folded) or
``deprecated`` (hidden; not read by the processing). CSV files of plugins
without these columns still load: ``unit=""``, ``level="advanced"``.
"""
import csv
import os
import re
from functools import lru_cache

LEVELS = ("essential", "advanced", "deprecated")
_DIR = os.path.join(os.path.dirname(os.path.dirname(__file__)), "config")


@lru_cache(maxsize=None)
def params(category):
    """``{name: dict(default, definition, type, choices, unit, level)}`` of a
    category, in CSV order (empty for an unknown category)."""
    path = os.path.join(_DIR, f"config_{category}.csv")
    out = {}
    try:
        with open(path, newline="", encoding="utf-8") as f:
            for r in csv.DictReader(f):
                out[r["name"]] = {
                    "default": r.get("default", "") or "",
                    "definition": r.get("definition", "") or "",
                    "type": r.get("type", "str") or "str",
                    "choices": [c for c in (r.get("possible_values") or "").split("/") if c],
                    "unit": (r.get("unit") or "").strip(),
                    "level": (r.get("level") or "advanced").strip() or "advanced",
                }
    except OSError:
        pass
    return out


def param_doc(category, name):
    """Documentation of one parameter, or ``None``."""
    return params(category).get(name)


def unit(category, name):
    d = param_doc(category, name)
    return d["unit"] if d else ""


def level(category, name):
    d = param_doc(category, name)
    return d["level"] if d else "advanced"


def plain(text):
    """Definition text without HTML tags and RST backticks."""
    text = re.sub(r"<[^>]+>", "", text or "")
    return re.sub(r"`+([^`]+)`+", r"\1", text).strip()
