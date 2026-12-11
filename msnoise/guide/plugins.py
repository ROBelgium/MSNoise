# Documentation module: the text below is the page "Plugins" of the MSNoise
# documentation (rendered by Sphinx automodule). Edit it here.
r'''.. currentmodule:: msnoise.plugins

.. _plugins:

Extending MSNoise with plugins
==============================

.. versionadded:: 1.4
.. versionchanged:: 2.0 Stable import surface via :mod:`msnoise.plugins`.
   The workflow topology is fixed; the 1.x job-type entry point is gone.

MSNoise supports plugins — external Python packages that add ``msnoise
plugin`` commands and their own config table. Plugins work on the outputs of
the built-in ``preprocess → CC → stack → mwcs/stretching/wavelet → dv/v``
workflow; they cannot add workflow categories.

.. contents::
    :local:


Stable import surface
---------------------

Plugin code should import from :mod:`msnoise.plugins` rather than from
``msnoise.core.*`` directly.  This protects plugins from internal restructuring:

.. code-block:: python

    from msnoise.plugins import (
        connect,
        get_config, update_config,
        get_params,
        get_workflow_chains, get_workflow_order,
        get_next_lineage_batch, is_next_job_for_step,
        massive_update_job, propagate_downstream,
        xr_get_ccf, xr_save_ccf,
        get_stations, get_station_pairs,
    )

The names above are re-exported by :mod:`msnoise.plugins` (stable surface).


pyproject.toml entry points
----------------------------

Declare all entry points in your ``pyproject.toml``:

.. code-block:: toml

    [project.entry-points."msnoise.plugins.commands"]
    myplugin = "myplugin.cli:cli"

    [project.entry-points."msnoise.plugins.table_def"]
    myplugin = "myplugin.tabledef:MyPluginConfig"

Alternatively, using the legacy ``setup.py`` format:

.. code-block:: python

    entry_points = {
        "msnoise.plugins.commands":       ["myplugin = myplugin.cli:cli"],
        "msnoise.plugins.table_def":      ["myplugin = myplugin.tabledef:MyPluginConfig"],
    }


Entry point groups
------------------

msnoise.plugins.commands
~~~~~~~~~~~~~~~~~~~~~~~~

Adds a :class:`click.Group` (or :class:`click.Command`) to the ``msnoise``
CLI.  Once the plugin is declared in the project's ``plugins`` config key and
the package is installed, the command appears under ``msnoise plugin``:

.. code-block:: python

    # myplugin/cli.py
    import click

    @click.group()
    def cli():
        """My Plugin commands."""

    @cli.command()
    def compute():
        """Run my custom computation."""
        from .compute import main
        main()

.. code-block:: sh

    $ msnoise plugin myplugin compute


msnoise.plugins.table_def
~~~~~~~~~~~~~~~~~~~~~~~~~~

Exposes a plugin's SQLAlchemy config table class so that
:func:`~msnoise.core.config.get_config` and
:func:`~msnoise.core.config.update_config` can access it via the
``plugin=`` argument:

.. code-block:: python

    # myplugin/tabledef.py
    from sqlalchemy import Column, String
    from sqlalchemy.orm import declarative_base

    Base = declarative_base()

    class MyPluginConfig(Base):
        __tablename__ = "myplugin-config"
        name  = Column(String(255), primary_key=True)
        value = Column(String(255))

    def get_table_def():
        return MyPluginConfig

Usage from Python:

.. code-block:: python

    from msnoise.plugins import connect, get_config
    db = connect()
    val = get_config(db, "myparam", plugin="MyPlugin")


Declaring the plugin in a project
----------------------------------

After installing the plugin package, declare its **package name** in the
project's ``plugins`` global configuration key (comma-separated, no spaces):

.. code-block:: sh

    $ msnoise config set plugins myplugin
    # or for multiple plugins:
    $ msnoise config set plugins myplugin,anotherplugin

The plugin will then appear in ``msnoise plugin``.


Minimal plugin structure
-------------------------

.. code-block:: text

    msnoise-myplugin/
    ├── pyproject.toml
    └── myplugin/
        ├── __init__.py
        ├── cli.py        ← click commands
        ├── compute.py    ← worker main()
        └── tabledef.py   ← SQLAlchemy config table
'''
