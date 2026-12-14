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

- **PSD** (``stats compute-psd``): a probabilistic PSD per channel and
  hour-long window. Noise levels against the Peterson models, station
  quality, H/V.
- **PSD RMS** (``stats compute-psd-rms``): RMS ground motion in frequency
  bands, from the PSDs. Cultural noise cycles (clock plots), long-term levels.
- **Amplitude, envelopes** (``stats compute-amplitude``, opt-in): band
  envelopes every second or so; RSAM, SSAM, DSAR and SARA when read. Volcano
  and tremor monitoring, ratios between bands or stations.
- **Amplitude, distributions** (same step): percentile intervals, peak
  factor, symmetry and the noise class of each window. Character of the noise
  (Gaussian, transients, asymmetric), data quality.

.. toctree::
   :maxdepth: 1

   ../workflow_psd/009_compute_psd
   ../workflow_psd/010_plot_psd
   ../workflow_psd/010_compute_psd_rms
   ../workflow_psd/010b_plot_psd_rms
   ../workflow_psd/020_compute_amplitude
   ../workflow_psd/020b_plot_amplitude

