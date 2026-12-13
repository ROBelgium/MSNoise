.. include:: ../configs.hrst

.. _workflow_stats:

**********************************************
Workflow: single-station statistics (``stats``)
**********************************************

The ``msnoise stats`` steps describe the noise at each station: power
spectral densities and band RMS (``psd``, ``psd_rms``), band envelopes and
amplitude distributions (``amplitude``, opt-in). They read the raw data and
run separately from the CCF and dv/v steps (``msnoise cc``).

.. toctree::
   :maxdepth: 1

   ../workflow_psd/009_compute_psd
   ../workflow_psd/010_plot_psd
   ../workflow_psd/010_compute_psd_rms
   ../workflow_psd/010b_plot_psd_rms
   ../workflow_psd/020_compute_amplitude

