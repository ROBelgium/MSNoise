# Documentation module: the text below is the page "Public API" of the MSNoise
# documentation (rendered by Sphinx automodule). Edit it here.
r'''.. currentmodule:: msnoise.api

MSNoise public API.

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
'''
