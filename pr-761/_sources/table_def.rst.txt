Table definitions
=================

.. module:: msnoise
   :no-index:

These SQLAlchemy ORM classes define the MSNoise database tables. Each class
describes its columns.

Job
---

.. autoclass:: msnoise.msnoise_table_def.Job
   :members: config_category, config_set_number, lineage, step_name

Station
-------

.. autoclass:: msnoise.msnoise_table_def.Station
   :members: chans, locs

Config
------

.. autoclass:: msnoise.msnoise_table_def.Config

DataAvailability
----------------

.. autoclass:: msnoise.msnoise_table_def.DataAvailability

DataSource
----------

.. autoclass:: msnoise.msnoise_table_def.DataSource

Lineage
-------

.. autoclass:: msnoise.msnoise_table_def.Lineage

WorkflowStep
------------

.. autoclass:: msnoise.msnoise_table_def.WorkflowStep

WorkflowLink
------------

.. autoclass:: msnoise.msnoise_table_def.WorkflowLink

