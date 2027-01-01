Core modules
============


The ``msnoise.core`` package holds the internal modules. Plugins should
import from :mod:`msnoise.plugins`, whose API stays stable.

One page per module. Readers of the outputs: :doc:`results` and
:doc:`project`; the stable API for plugins: :doc:`api`.

.. toctree::
   :maxdepth: 1

   core/database_and_connection
   core/configuration_and_parameters
   core/workflow_and_jobs
   core/logging_and_progress
   core/io
   core/signal_processing
   core/computation
   core/preprocessing
   core/stations_and_data_sources
   core/fdsn_and_eida_data_access
   core/rotation
   core/ocean_bottom
   core/huddle_tests
   core/hvsr
   core/peak_tracking
   core/window_quality_control
   core/project_io
   core/time_series_analysis
   core/plot_themes
   core/benchmarks_and_synthetics
