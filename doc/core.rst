Core modules
============

.. module:: msnoise
   :no-index:

The ``msnoise.core`` package holds the internal modules. Plugins should
import from :mod:`msnoise.plugins`, whose API stays stable.

Database and connection
-----------------------

.. automodule:: msnoise.core.db
   :members:

Configuration and parameters
----------------------------

.. automodule:: msnoise.guide.api_config

.. automodule:: msnoise.core.config
   :members:

.. automodule:: msnoise.guide.api_params

.. automodule:: msnoise.params
   :members: MSNoiseParams

Workflow and jobs
-----------------

.. automodule:: msnoise.guide.api_workflow

.. automodule:: msnoise.core.workflow
   :members:

Logging and progress
--------------------

.. automodule:: msnoise.guide.api_log

.. automodule:: msnoise.core.log
   :members:

.. automodule:: msnoise.guide.api_progress

.. automodule:: msnoise.core.progress
   :members: snapshot, ProgressView, follow, run_step, wanted, LogTail

I/O
---

.. automodule:: msnoise.guide.api_io

.. automodule:: msnoise.core.io
   :members:

Signal processing
-----------------

.. automodule:: msnoise.guide.api_signal

.. automodule:: msnoise.core.signal
   :members:

Computation (CC / MWCS / WCT)
------------------------------

.. automodule:: msnoise.core.compute
   :members:

Preprocessing
-------------

.. footbibliography::

.. automodule:: msnoise.core.preprocessing
   :members:

Stations and data sources
-------------------------

.. automodule:: msnoise.guide.api_stations

.. automodule:: msnoise.core.stations
   :members:

FDSN and EIDA data access
-------------------------

.. automodule:: msnoise.guide.api_fdsn

.. automodule:: msnoise.core.fdsn
   :members:

Rotation
--------

.. automodule:: msnoise.guide.api_rotation

.. automodule:: msnoise.core.rotation
   :members:

H/V spectral ratio
------------------

Reader: :meth:`msnoise.results.MSNoiseResult.get_hvsr`.

.. automodule:: msnoise.core.hvsr
   :members:

Peak tracking
-------------

.. automodule:: msnoise.core.peaks
   :members:

Window quality control
----------------------

Reader: :meth:`msnoise.results.MSNoiseResult.get_window_power`.

.. automodule:: msnoise.core.qc
   :members:

Project archive I/O
--------------------

.. automodule:: msnoise.guide.project_io

.. automodule:: msnoise.core.project_io
   :members:

Time-series analysis
--------------------

Guide: :ref:`tsa`.

.. automodule:: msnoise.core.tsa
   :members:

.. automodule:: msnoise.core.tsa_circular
   :members:

.. automodule:: msnoise.plots.tsa
   :members:

.. automodule:: msnoise.plots.tsa_circular
   :members:

Plot themes
-----------

Guide: :ref:`plotting`.

.. automodule:: msnoise.plots.theme
   :members: set_theme, use_theme, theme_rc, ink, paper

Benchmarks and synthetics (``msnoise.demo``)
--------------------------------------------

See :ref:`benchmarks`.

.. autofunction:: msnoise.demo.defaults

.. automodule:: msnoise.guide.api_demo_synth

.. automodule:: msnoise.demo.synth
   :members:

.. automodule:: msnoise.guide.api_demo_dvv

.. automodule:: msnoise.demo.dvv
   :members:

.. automodule:: msnoise.demo.metrics
   :members:

.. automodule:: msnoise.guide.api_demo_data

.. automodule:: msnoise.demo.data
   :members: fetch_testdata, reference_ccf, build_reference_ccf, synthetic_noise_levels,
              synthetic_azimuths, synthetic_hv_azimuths

.. automodule:: msnoise.project
   :members:
