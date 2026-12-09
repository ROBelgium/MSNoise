"""Public API of MSNoise."""

# The one symbol most code needs (msnoise.core is lazy — see core/__init__.py)
from .core.db import connect  # noqa: F401


def __getattr__(name):
    # Full core namespace re-export, lazily (PEP 562): heavy submodules are
    # only imported when one of their symbols is actually accessed.
    from . import core
    return getattr(core, name)


def __dir__():
    from . import core
    return sorted(set(globals()) | set(dir(core)))
