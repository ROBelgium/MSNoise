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

.. automodule:: msnoise.core.config
   :members:

.. automodule:: msnoise.params
   :members: MSNoiseParams

Workflow and jobs
-----------------

.. automodule:: msnoise.core.workflow
   :members:

Logging and progress
--------------------

.. automodule:: msnoise.core.log
   :members:

.. automodule:: msnoise.core.progress
   :members: snapshot, ProgressView, follow, run_step, wanted, LogTail

I/O
---

.. automodule:: msnoise.core.io
   :members:

Signal processing
-----------------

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

.. automodule:: msnoise.core.stations
   :members:

FDSN and EIDA data access
-------------------------

.. automodule:: msnoise.core.fdsn
   :members:

Rotation
--------

.. automodule:: msnoise.core.rotation
   :members:

Flow charts
-----------

.. automodule:: msnoise.core.flowchart
   :members: flow_dot

Project archive I/O
--------------------

.. automodule:: msnoise.guide.project_io

.. automodule:: msnoise.core.project_io
   :members:

Benchmarks and synthetics (``msnoise.demo``)
--------------------------------------------

See :ref:`benchmarks`.

.. autofunction:: msnoise.demo.defaults

.. automodule:: msnoise.demo.synth
   :members:

.. automodule:: msnoise.demo.dvv
   :members:

.. automodule:: msnoise.demo.metrics
   :members:

.. automodule:: msnoise.demo.data
   :members: fetch_testdata, reference_ccf, build_reference_ccf

.. automodule:: msnoise.demo.project
   :members:
