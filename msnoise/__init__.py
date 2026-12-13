"""MSNoise: monitoring seismic velocity changes with ambient noise.

Command line: ``msnoise`` (see ``msnoise --help``). Python entry points:
:func:`connect` (database session), :mod:`msnoise.results` (read results of
any lineage), :mod:`msnoise.core` (configuration, workflow, I/O, signal
processing). Documentation: https://msnoise.org
"""
__author__ = "Thomas LECOCQ, Corentin CAUDRON and Florent BRENGUIER"
__copyright__ = "Copyright 2015-2021, The Authors"
__credits__ = []
__license__ = "GPL"
try:
    from ._version import version as __version__
except ImportError:
    __version__ = "0.0.0.dev0"
__maintainer__ = "Thomas LECOCQ"
__email__ = "Thomas.Lecocq at seismology.be"
__status__ = "Production"


class MSNoiseError(Exception):
    """Base class of the MSNoise exceptions."""


class DBConfigNotFoundError(MSNoiseError):
    """No ``db.ini`` here: the current folder is not an MSNoise project."""


class FatalError(MSNoiseError):
    """An error the command cannot recover from (bad project state)."""

# Convenience: connect is the universal entry point
from .core.db import connect  # noqa: F401,E402

# Project object (creation + CLI + results); stdlib-only imports, stays cheap
from .project import MSNoiseProject, run_cli  # noqa: F401,E402
