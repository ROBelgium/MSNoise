Core Modules
============

.. module:: msnoise
   :no-index:

The ``msnoise.core`` package contains all internal implementation modules.
Plugin authors should import from :mod:`msnoise.plugins` for a stable API.

Database & Connection
---------------------

.. automodule:: msnoise.core.db
   :members:

Configuration & Params
-----------------------

.. automodule:: msnoise.core.config
   :members:

.. automodule:: msnoise.params
   :members: MSNoiseParams

Workflow & Jobs
---------------

.. automodule:: msnoise.core.workflow
   :members:

I/O
---

.. automodule:: msnoise.core.io
   :members:

Signal Processing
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

Stations & Data Sources
-----------------------

.. automodule:: msnoise.core.stations
   :members:

FDSN / EIDA Data Access
------------------------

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

Project Archive I/O
--------------------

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
