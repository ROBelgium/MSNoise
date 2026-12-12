"""Catalogue of the project checks, for ``.. msnoise-checks::`` (doc build)."""


def catalog():
    """Every issue :mod:`msnoise.core.checks` can report, read from its source.

    :returns: list of dicts ``{code, level, message, fix, rule}``; parts of
        messages computed at run time are shown as ``…``. Used to document
        the checks (``.. msnoise-checks::``).
    """
    import ast
    import inspect

    def text(n):
        if n is None:
            return ""
        if isinstance(n, ast.Constant):
            return str(n.value)
        if isinstance(n, ast.JoinedStr):
            return "".join(v.value if isinstance(v, ast.Constant) else "…"
                           for v in n.values)
        if isinstance(n, ast.BinOp):
            return text(n.left) + text(n.right)
        if isinstance(n, ast.IfExp):
            return text(n.body) + " / " + text(n.orelse)
        return "…"

    from msnoise.core import checks
    tree = ast.parse(inspect.getsource(checks))
    # helpers called with the code (or category) as a literal argument
    helpers = {"_band_issue": (0, "{}"), "_lag_window_rule": (3, "{}.lag")}
    filled = {h: [] for h in helpers}
    for c in ast.walk(tree):
        name = getattr(getattr(c, "func", None), "id", "")
        if isinstance(c, ast.Call) and name in helpers:
            i, fmt = helpers[name]
            if len(c.args) > i and isinstance(c.args[i], ast.Constant):
                filled[name].append(fmt.format(c.args[i].value))
    out = []
    for f in ast.walk(tree):
        if not isinstance(f, ast.FunctionDef):
            continue
        for c in ast.walk(f):
            if not (isinstance(c, ast.Call) and getattr(c.func, "id", "") == "Issue"):
                continue
            a = list(c.args) + [None] * 4
            kw = {k.arg: k.value for k in c.keywords}
            item = {
                "rule": f.name,
                "level": text(a[0] or kw.get("level")),
                "code": text(a[1] or kw.get("code")),
                "message": text(a[2] or kw.get("message")),
                "fix": text(a[3] or kw.get("fix")),
            }
            if item["code"] == "…" and filled.get(f.name):
                codes = filled[f.name]
            elif item["code"].startswith("…") and filled.get(f.name):
                codes = sorted(set(filled[f.name]))
            else:
                codes = [item["code"].replace("…", "<category>", 1)]
            for code in dict.fromkeys(codes):
                out.append(dict(item, code=code))
    return sorted(out, key=lambda i: (i["code"], ("error", "warning", "info", "error / warning",
                                                   "warning / info").index(i["level"])
                                      if i["level"] in ("error", "warning", "info",
                                                        "error / warning", "warning / info")
                                      else 9))
