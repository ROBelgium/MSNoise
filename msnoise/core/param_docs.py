"""Parameter documentation, read from the ``config_<category>.csv`` files.

One source for the web interface, ``msnoise config list/explain`` and the
documentation. Columns: ``name, default, definition, type, possible_values``
(seeded into the database) and ``unit, level, depends`` (documentation
only).

``level`` is ``essential`` (shown first), ``advanced`` (folded) or
``deprecated`` (hidden; not read by the processing).

``depends`` says when a parameter is used, from other parameters of the same
category: ``cond[;cond…]`` (all must hold), each ``[!]name OP a|b|…`` with OP
``=`` (equals one of), ``!=`` (none of), ``<`` or ``>`` (numbers). An empty
value is the empty string: ``rotation_components!=`` = "is set". Examples:
``stack_method=pws|tfpws``, ``whitening!=N;whitening_type=PSD``,
``!ref_begin<0``. A parameter is unused when its condition fails or when a
parameter it depends on is itself unused.

CSV files of plugins without these columns still load: ``unit=""``,
``level="advanced"``, no ``depends``.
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
                    "depends": (r.get("depends") or "").strip(),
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


# ── dependencies ────────────────────────────────────────────────────────────

_COND = re.compile(r"^(!?)\s*([A-Za-z_]\w*)\s*(!=|=|<|>)\s*(.*)$")


def parse_depends(text):
    """``[(negate, name, op, [values])]`` of a ``depends`` cell.

    :raises ValueError: on a condition that does not parse.
    """
    out = []
    for part in (text or "").split(";"):
        part = part.strip()
        if not part:
            continue
        m = _COND.match(part)
        if not m:
            raise ValueError(f"bad condition {part!r}")
        neg, name, op, vals = m.groups()
        out.append((neg == "!", name, op, [v.strip() for v in vals.split("|")]))
    return out


def _num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def _norm(v, ptype):
    """Comparable form of a value: Y/N for booleans, a float for numbers,
    else the lower-cased text."""
    if isinstance(v, bool):
        v = "Y" if v else "N"
    t = "" if v is None else str(v).strip()
    if ptype == "bool":
        return "Y" if t.upper() in ("Y", "YES", "TRUE", "1") else "N"
    n = _num(t)
    return n if n is not None else t.lower()


def _holds(cond, values, defs):
    neg, name, op, vals = cond
    d = defs.get(name, {})
    raw = values.get(name, d.get("default", ""))
    if op in ("<", ">"):
        a, b = _num(raw), _num(vals[0])
        ok = a is not None and b is not None and (a < b if op == "<" else a > b)
    else:
        cur = _norm(raw, d.get("type"))
        hit = any(cur == _norm(v, d.get("type")) for v in vals)
        ok = hit if op == "=" else not hit
    return ok != neg


def _show(v):
    return "empty" if v in ("", None) else str(v)


def condition_text(cond):
    """A condition in words, e.g. ``stack_method = pws or tfpws``."""
    neg, name, op, vals = cond
    if op in ("<", ">"):
        if not neg:
            return f"{name} {op} {vals[0]}"
        if _num(vals[0]) == 0:
            return f"{name} is not {'negative' if op == '<' else 'positive'}"
        return f"{name} is not {'below' if op == '<' else 'above'} {vals[0]}"
    if vals == [""]:
        txt = f"{name} is set" if op == "!=" else f"{name} is empty"
    else:
        txt = f"{name} {'=' if op == '=' else '≠'} " + " or ".join(
            _show(v) for v in vals)
    return f"not ({txt})" if neg else txt


def depends_text(category, name):
    """"Used when …" sentence of a parameter, or ``""``."""
    d = param_doc(category, name)
    if not d or not d.get("depends"):
        return ""
    return "Used when " + " and ".join(
        condition_text(c) for c in parse_depends(d["depends"])) + "."


def inactive_reason(category, name, values, _seen=None):
    """Why *name* is unused with these *values*, or ``None`` if it is used.

    :param values: ``{name: value}`` of the config set (strings as stored,
        or Python values); missing names take their default.
    """
    defs = params(category)
    d = defs.get(name)
    if not d or not d.get("depends"):
        return None
    _seen = (_seen or set()) | {name}
    for cond in parse_depends(d["depends"]):
        ctrl = cond[1]
        if ctrl not in _seen:
            up = inactive_reason(category, ctrl, values, _seen)
            if up:
                return f"{ctrl} is unused ({up})"
        if not _holds(cond, values, defs):
            cur = values.get(ctrl, defs.get(ctrl, {}).get("default", ""))
            return f"{ctrl} is {_show(cur)}"
    return None


def unused_params(category, values):
    """``{name: reason}`` of every unused parameter of a config set."""
    out = {}
    for n in params(category):
        r = inactive_reason(category, n, values)
        if r:
            out[n] = r
    return out
