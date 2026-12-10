"""MSNoise core infrastructure.

``db``, ``config``, ``stations``, ``workflow``, ``signal``, ``io``, ``fdsn``,
``compute``, ``preprocessing`` (and the others in this package).

The submodules are imported lazily (PEP 562): ``import msnoise.core`` stays
cheap, a submodule loads when one of its names is used
(``from msnoise.core import get_params`` works).
"""

import importlib
import importlib.util

_SUBMODULES = (
    "db",
    "config",
    "stations",
    "workflow",
    "signal",
    "io",
    "fdsn",
    "compute",
    "preprocessing",
)

# name -> submodule, filled on first access
_resolved = {}


def __getattr__(name):
    if name.startswith("__"):
        raise AttributeError(name)
    if name in _resolved:
        return getattr(importlib.import_module(f".{_resolved[name]}", __name__), name)
    # a submodule itself (``from msnoise.core import progress``): import only
    # it, not every module of the list below (ObsPy, scipy.signal: ~0.5 s)
    if importlib.util.find_spec(f"{__name__}.{name}") is not None:
        return importlib.import_module(f".{name}", __name__)
    for mod in _SUBMODULES:
        m = importlib.import_module(f".{mod}", __name__)
        if name in getattr(m, "__all__", ()) or hasattr(m, name):
            _resolved[name] = mod
            return getattr(m, name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__():
    return sorted(set(globals()) | set(_resolved))
