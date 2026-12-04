"""MSNoise core infrastructure — re-exported for convenient access.

Submodules
----------
db             database connection, engine, logging
config         configuration CRUD, parameters, plot filename helpers
stations       station and data-availability management
workflow       workflow topology, job management, lineage, scheduling
signal         DSP, preprocessing helpers, stacking, PSD RMS, Wiener filter
io             xarray I/O for all result types (CCF/MWCS/DTT/STR/WCT/DVV/PSD)
fdsn           FDSN/EIDA waveform fetching and DataSource helpers
compute        core CC/whitening/MWCS/WCT computation helpers
preprocessing  waveform preprocessing pipeline

Usage
-----
    from msnoise.core.db           import connect, get_logger
    from msnoise.core.config       import get_config, get_params, build_plot_outfile
    from msnoise.core.stations     import get_stations, get_station_pairs
    from msnoise.core.workflow     import get_next_lineage_batch, reset_jobs
    from msnoise.core.signal       import stack, winsorizing, xwt, psd_rms
    from msnoise.core.io           import xr_save_ccf, xr_get_ccf, aggregate_dvv_pairs
    from msnoise.core.compute      import myCorr2, whiten2, mwcs
    from msnoise.core.preprocessing import preprocess

The submodules are imported lazily (PEP 562): ``import msnoise.core`` stays
cheap, and each heavy submodule (obspy/scipy via ``compute``, pandas via
``workflow``, xarray via ``io`` ...) is only loaded when one of its symbols
is actually accessed.  ``from msnoise.core import <name>`` works as before.
"""

import importlib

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
    for mod in _SUBMODULES:
        m = importlib.import_module(f".{mod}", __name__)
        if name in getattr(m, "__all__", ()) or hasattr(m, name):
            _resolved[name] = mod
            return getattr(m, name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__():
    return sorted(set(globals()) | set(_resolved))
