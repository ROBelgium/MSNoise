"""Deprecated: use :class:`msnoise.project.MSNoiseProject`.

``project.create(folder, data, ...)`` is
:meth:`MSNoiseProject.create(folder, data, ..., overwrite=True)
<msnoise.project.MSNoiseProject.create>` and returns the folder;
``project.msnoise(folder, *args)`` is :func:`msnoise.project.run_cli`.
Kept so that scripts and notebooks written for the 2.0 development
versions keep working.
"""
import warnings

from ..project import MSNoiseProject, run_cli

__all__ = ["msnoise", "create"]


def _warn(name, new):
    warnings.warn(f"msnoise.demo.project.{name} is deprecated: use {new}",
                  DeprecationWarning, stacklevel=3)


def msnoise(folder, *args, check=True, quiet=True):
    """Deprecated: :func:`msnoise.project.run_cli`."""
    _warn("msnoise", "MSNoiseProject.run / msnoise.project.run_cli")
    return run_cli(folder, *args, check=check, quiet=quiet)


def create(folder, data, structure="SDS", stations=None, config=None,
           stationxml=None, startdate=None, enddate=None, overwrite=True):
    """Deprecated: :meth:`MSNoiseProject.create`; returns the folder (Path)."""
    import pathlib
    _warn("create", "MSNoiseProject.create")
    p = MSNoiseProject.create(folder, data, structure=structure, stations=stations,
                              config=config, stationxml=stationxml,
                              startdate=startdate, enddate=enddate,
                              overwrite=overwrite)
    return pathlib.Path(p.project_dir)
