"""``msnoise utils bugreport``: system, Python modules and MSNoise info for issues."""
import importlib.metadata as md
import os
import platform
import re
import sys

#: optional packages worth reporting (not in MSNoise's requirements)
OPTIONAL = ["psutil", "IPython", "notebook", "jupyterlab", "dask", "h5netcdf"]


def ispresent(module):
    """``[X] module: version`` when installed, ``[ ] module`` otherwise."""
    try:
        return f"[X] {module}: {md.version(module)}"
    except md.PackageNotFoundError:
        return f"[ ] {module}: not found"


def _requirements():
    """MSNoise's own requirements: ``(required, {extra: [names]})``."""
    try:
        reqs = md.requires("msnoise") or []
    except md.PackageNotFoundError:
        return [], {}
    required, extras = [], {}
    for r in reqs:
        name = re.split(r"[ ;<>=!~\[]", r, maxsplit=1)[0]
        m = re.search(r'extra == "([^"]+)"', r)
        (extras.setdefault(m.group(1), []) if m else required).append(name)
    return required, extras


def main(system=False, modules=False, env=False, all=False, show=True):
    """Text report for bug reports.

    System, Python packages (MSNoise's requirements, extras, a few optional
    ones), environment variables (values of variables whose name contains PASS,
    TOKEN, SECRET or KEY are hidden). Printed when ``show``, else returned as a
    list of lines.
    """
    out = ["************* Computer Report *************", ""]
    if system or all:
        out += ["----------------+SYSTEM+-------------------",
                *platform.uname(), ""]
    out += ["----------------+PYTHON+-------------------",
            "Python: " + sys.version, "",
            "MSNoise: " + ispresent("msnoise").split(": ", 1)[-1]
            + " at " + os.path.dirname(os.path.abspath(__file__)), ""]
    if modules or all:
        required, extras = _requirements()
        out += ["---------------+MODULES+-------------------", "Required:"]
        out += [ispresent(m) for m in required]
        for extra, names in extras.items():
            out += ["", f"Extra [{extra}]:"] + [ispresent(m) for m in names]
        out += ["", "Optional:"] + [ispresent(m) for m in OPTIONAL] + [""]
    if env or all:
        out.append("------------------+ENV+--------------------")
        for key, value in sorted(os.environ.items()):
            out.append(key)
            if any(w in key.upper() for w in ("PASS", "TOKEN", "SECRET", "KEY")):
                out.append("  (hidden)")
                continue
            for v in value.split(os.pathsep):
                out.append(f"  [{'X' if os.path.exists(v) else ' '}] {v}")
    if show:
        print("\n".join(out))
    else:
        return out


if __name__ == "__main__":
    main(all=True)
