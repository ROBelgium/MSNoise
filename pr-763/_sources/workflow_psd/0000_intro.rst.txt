.. include:: ../configs.hrst

.. _workflow_stats:

***********************************************
Workflow: single-station statistics (``stats``)
***********************************************

The ``msnoise stats`` steps describe the noise at each station: power
spectral densities and band RMS (``psd``, ``psd_rms``), band envelopes and
amplitude distributions (``amplitude``, opt-in). They read the raw data and
run separately from the CCF and dv/v steps (``msnoise cc``).

Which step for what?

.. list-table::
   :header-rows: 1
   :widths: 22 40 38

   * - Step
     - Gives
     - Use it for
   * - ``psd`` (``stats compute-psd``)
     - PPSD per channel and hour-long window (dB, acceleration or counts)
     - noise levels against the Peterson models, station quality, H/V
   * - ``psd_rms`` (``stats compute-psd-rms``)
     - RMS ground motion in frequency bands, from the PSDs
     - anthropogenic noise cycles (clock plots), long-term noise levels
   * - ``amplitude`` envelopes (``stats compute-amplitude``)
     - band envelopes at 1 s (RSAM, SSAM, DSAR, SARA when read)
     - volcano and tremor monitoring, amplitude ratios between bands or stations
   * - ``amplitude`` distributions
     - percentile intervals, peak factor, symmetry, noise class per window
     - character of the noise (Gaussian, transients, asymmetric), data quality

.. toctree::
   :maxdepth: 1

   ../workflow_psd/009_compute_psd
   ../workflow_psd/010_plot_psd
   ../workflow_psd/010_compute_psd_rms
   ../workflow_psd/010b_plot_psd_rms
   ../workflow_psd/020_compute_amplitude
   ../workflow_psd/020b_plot_amplitude

