"""MSNoise public API.

The universal entry point::

    from msnoise.api import connect
    # or equivalently:
    from msnoise import connect
    # or directly:
    from msnoise.core.db import connect

All other public symbols live in ``msnoise.core.*`` and are importable from
there directly.  This module re-exports the full ``core`` namespace for
convenience::

    from msnoise.api import get_params, get_next_lineage_batch, xr_get_ccf
"""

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
