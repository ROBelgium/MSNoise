# Documentation module: the text below is the page "Glossary" of the MSNoise
# documentation (rendered by Sphinx automodule). Edit it here.
r'''.. _glossary:

Glossary
========

The terms used across MSNoise, its documentation and its outputs. Link to one
with ``:term:`CCF```.

.. glossary::
   :sorted:

   CCF
   cross-correlation function
      The correlation of the noise recorded at two stations (or two components
      of one station) as a function of lag time. Its coda is used to measure
      :term:`dv/v`. Computed per window by :mod:`msnoise.s03_compute_no_rotation`
      and stacked per day.

   pair type
      ``CC``: two stations (inter-station); ``SC``: two components of one
      station (single-station cross-component); ``AC``: a component with itself
      (autocorrelation). Set per :term:`filter` (``filter.CC``, ``SC``,
      ``AC``); the :term:`dv/v` aggregate can keep them apart.

   AC
   autocorrelation
      A trace correlated with itself: see :term:`pair type`.

   SC
      Single-station cross-component correlation: see :term:`pair type`.

   component
      Two letters for the two traces correlated, e.g. ``ZZ``, ``ZE``, ``RT``
      (R/T after :mod:`rotation <msnoise.s04_rotate>`).

   lag
   lag time
      Time axis of a :term:`CCF`, from ``-maxlag`` to ``+maxlag``. Positive
      lags: waves from station 1 to station 2.

   coda
   lag window
      The later part of a :term:`CCF` (multiply scattered waves), where a
      velocity change gives a delay growing with lag. The dv/v methods measure
      in a lag window that starts after the direct wave (``dynamic``) or at a
      fixed lag (``static``).

   dv/v
      Relative change of seismic velocity, in percent or fraction. A
      homogeneous change gives :math:`\delta t / t = -dv/v` in the coda.

   dt/t
      Delay divided by lag time, :math:`-dv/v`; the slope fitted by
      :mod:`msnoise.s06_compute_mwcs_dtt` and :mod:`msnoise.s09_compute_wct_dtt`.

   MWCS
      Moving-Window Cross-Spectral method: delays between a stack and the
      :term:`REF` in sliding lag windows, from the cross-spectrum phase
      (:mod:`msnoise.s05_compute_mwcs`).

   stretching
      dv/v from the dilation of the :term:`REF` coda that best matches a stack
      (:mod:`msnoise.s10_stretching`).

   WCT
   wavelet coherence
      Wavelet coherence transform: delays per frequency and lag
      (:mod:`msnoise.s08_compute_wct`).

   moving stack
   mov_stack
      Mean of the daily CCFs over a window, sampled every step: ``('7D',
      '1D')`` is a 7-day stack every day (``stack.mov_stack``,
      :mod:`msnoise.s04_stack_mov`).

   REF
   reference
      The CCF every moving stack is compared with
      (:mod:`msnoise.s04_refstack`). See :term:`fixed reference`,
      :term:`rolling reference`.

   fixed reference
      A REF stacked over a date range (``refstack.ref_begin`` …
      ``ref_end``); dv/v is relative to that period.

   rolling reference
      Each stack is compared with the mean of earlier stacks (negative
      ``ref_begin``/``ref_end``). The measurements are relative changes; the
      aggregate step reconstructs dv/v (:ref:`rolling_reference`).

   time label
      The time of a moving stack: the end of its window
      (:ref:`concepts_time_labels`).

   whitening
      Dividing a spectrum by its (smoothed) amplitude, keeping the phase.
      Before correlation (``cc.whitening``) it balances frequencies; before
      dv/v (``mwcs_whiten`` …) it removes the bias of a peaked spectrum
      (:ref:`whitening_dvv`).

   PCC
      Phase cross-correlation (PCC2): a correlation of the instantaneous
      phases, insensitive to amplitude transients (``cc.cc_type``).

   filter
      A frequency band (``filter.freqmin``–``freqmax``) and the pair types to
      compute in it. A :term:`config set` of category ``filter``.

   config set
      A numbered set of parameters for one step category, e.g. ``mwcs_1``,
      ``mwcs_2`` (:ref:`concepts_configsets`).

   step
      One config set placed in the workflow, e.g. ``stack_1``; steps are
      linked into a graph (:ref:`concepts_steps_links`).

   lineage
      The chain of steps from preprocessing to a result, e.g.
      ``preprocess_1/cc_1/filter_1/stack_1``; it is also the output path
      (:ref:`concepts_lineages`).

   job
      One unit of work for one step: a day, a pair and day, a station and day…
      Its flag is ``T`` (Todo), ``I`` (In progress), ``D`` (Done) or ``F``
      (Failed) (:ref:`concepts_jobs`).

   batch
      The jobs a worker claims together (e.g. all days of one pair).

   worker
      A process running one step: ``msnoise -t 4 cc stack`` starts four.

   hpc
      ``global.hpc = Y``: Done jobs do not create the next step's jobs;
      ``msnoise new-jobs --after <category>`` does, between steps (clusters).
      ``msnoise utils run-workflow`` always works this way.

   data source
      Where waveforms are read: a local archive (SDS, …) or an FDSN / EIDA
      service (``msnoise datasource``).

   data availability
      The table of waveform files found by ``msnoise scan-archive``; the
      preprocessing reads through it.

   PPSD
   PSD
      Probabilistic power spectral density (McNamara & Buland): a noise
      spectrum per window, per station and channel (:mod:`msnoise.s20_psd_compute`).

   RSAM
   SSAM
      Real-time seismic amplitude (Endo & Murray 1991): the mean amplitude of
      the signal over minutes, in one band (RSAM) or several (SSAM); from the
      band envelopes of the amplitude step (:ref:`step_amplitude`).

   DSAR
      Displacement seismic amplitude ratio (Caudron et al. 2019): low band
      (4.5–8 Hz) over high band (8–16 Hz) at one station
      (:meth:`~msnoise.results.MSNoiseResult.get_dsar`).

   SARA
      Seismic amplitude ratio analysis (Taisne et al. 2011): the ratio of one
      band at two stations; it follows a moving source
      (:meth:`~msnoise.results.MSNoiseResult.get_sara_ratio`).

   noise class
      Character of the amplitude distribution of a window (Groos & Ritter
      2009): Gaussian (NC1, NC2), positive kurtosis or transients (NC3, NC4),
      negative kurtosis (NC5), asymmetric (NC6), corrupt (NC10–NC13)
      (:ref:`step_amplitude`).

   MSNoiseResult
      The Python object that reads the outputs of a lineage
      (:ref:`msnoise_result`).

   RAMN
      Running absolute mean normalisation: each sample divided by the mean
      absolute amplitude around it, to damp earthquakes and bursts
      (:confval:`cc.time_norm_after_whiten` = −2, :ref:`step_cc`).

   one-bit
      Time normalisation that keeps only the sign of each sample
      (``time_norm_* = -1``, :ref:`recipe_onebit`).

   spectroscopy
      dv/v from the shift of the spectral fluctuations of the whole CCF
      (df/f = dv/v, :ref:`step_spectro`).

   link scope
      A restriction of a workflow link to some lineages (``--via``), so that
      not every combination of branches is computed
      (:ref:`concepts_steps_links_scopes`).

   pass-through step
      A step that only holds parameters and has no jobs (``global``,
      ``filter``).

   project YAML
      One file with the config sets, links, data sources and stations of a
      project (``msnoise db export-yaml`` / ``db init --from-yaml``,
      :ref:`workflow_project_yaml`).

   project archive
      A ``.tar.zst`` of a project's outputs at one level, readable without a
      database (:doc:`/project`, :doc:`/share_project`).

   MRP
      MSNoise Reproducible Papers: the registry of project files reproducing
      published studies (:doc:`/papers`).
'''
