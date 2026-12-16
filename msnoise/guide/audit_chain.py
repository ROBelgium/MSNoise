# Documentation module: the text below is the page "Audit the processing chain" of the
# MSNoise documentation (rendered by Sphinx automodule). Edit it here.
r'''.. _audit_chain:

Audit the processing chain
==========================

Every operation between a raw day and a dv/v value, in order, with the
parameter that controls it and whether it can be switched off. Each step page
(*How it works*) gives the formulas and a flow chart drawn from the
``# flow:`` comments of the code; :doc:`benchmarks` shows each step on a known
input. Nothing else is done to the data.

.. contents::
    :local:

From raw data to daily correlations
-----------------------------------

.. list-table::
   :header-rows: 1
   :widths: 30 32 18 20

   * - Operation
     - Parameter (default)
     - Can be off?
     - Details
   * - Read the day, merge overlaps, split at gaps
     - —
     - no
     - :ref:`step_preprocess`
   * - Shift samples onto the common grid (sub-sample, frequency domain)
     - —
     - no
     - :ref:`step_preprocess`
   * - Interpolate short gaps
     - :confval:`preprocess.preprocess_max_gap` (10 s)
     - 0 = keep every gap
     - :ref:`step_preprocess`
   * - Linear detrend, cosine taper
     - :confval:`preprocess.preprocess_taper_length` (20 s)
     - no
     - :ref:`step_preprocess`
   * - High-pass, Butterworth order 4, zero phase
     - :confval:`preprocess.preprocess_highpass` (0.01 Hz)
     - no (lower it)
     - :ref:`step_preprocess`
   * - Anti-alias low-pass (order 8) and resampling, only if the rate differs
     - :confval:`preprocess.preprocess_lowpass` (8 Hz), :confval:`preprocess.resampling_method` (Decimate)
     - only by recording at ``cc_sampling_rate``
     - :ref:`step_preprocess`
   * - Instrument response removal
     - :confval:`preprocess.remove_response` (N)
     - yes (default off)
     - :ref:`step_preprocess`
   * - Cut into windows on a grid from 00:00
     - :confval:`cc.corr_duration` (1800 s), :confval:`cc.overlap` (0)
     - no
     - :ref:`step_cc`
   * - Drop traces with a gap, short or constant in the window
     - —
     - no
     - :ref:`step_cc`
   * - Demean each window
     - —
     - no
     - :ref:`step_cc`
   * - Time normalisation of the broadband trace
     - :confval:`cc.time_norm_before_whiten` (3: clip at 3 × RMS)
     - 0
     - :ref:`step_cc`
   * - Cosine taper of the window
     - :confval:`cc.cc_taper_fraction` (0.04)
     - 0
     - :ref:`step_cc`
   * - Spectral whitening in the filter band
     - :confval:`cc.whitening` (A: all but autocorrelations), :confval:`cc.whitening_type` (B)
     - N
     - :ref:`step_cc`
   * - Band-pass of the filter (without whitening: Butterworth order 4)
     - :confval:`filter.freqmin`, :confval:`filter.freqmax` (0.1–1 Hz)
     - no
     - :ref:`step_cc`
   * - Time normalisation per band
     - :confval:`cc.time_norm_after_whiten` (−2: RAMN)
     - 0
     - :ref:`step_cc`
   * - Correlation: CC (FFT, no padding) or PCC
     - :confval:`cc.cc_type` (CC), :confval:`cc.cc_type_single_station_AC` (PCC)
     - —
     - :ref:`step_cc`
   * - Normalisation of each window CCF
     - :confval:`cc.cc_normalisation` (NO)
     - NO
     - :ref:`step_cc`
   * - Daily stack of the windows
     - :confval:`cc.stack_method` (linear)
     - —
     - :ref:`step_cc`

From daily correlations to dv/v
-------------------------------

.. list-table::
   :header-rows: 1
   :widths: 30 32 18 20

   * - Operation
     - Parameter (default)
     - Can be off?
     - Details
   * - Wiener filter of the CCF image
     - :confval:`stack.wienerfilt` (N)
     - yes (default off)
     - :ref:`step_stack`
   * - Moving stacks, labelled by their end
     - :confval:`stack.mov_stack`, :confval:`stack.stack_method` (linear)
     - —
     - :ref:`step_stack`
   * - Reference stack
     - :confval:`refstack.ref_begin`, :confval:`refstack.ref_end` (whole period)
     - —
     - :ref:`step_refstack`
   * - Whitening of stacks and reference before dv/v
     - ``mwcs_whiten``, ``stretching_whiten``, ``wct_whiten`` (N)
     - yes (default off)
     - :ref:`whitening_dvv`
   * - Lag window (after the direct wave for station pairs)
     - ``*_lag`` (dynamic), ``*_minlag``, ``*_width``, ``*_ac_minlag``
     - static
     - :ref:`concepts_time_labels`
   * - dv/v measurement and error
     - MWCS, stretching, WCT parameters
     - —
     - :doc:`methods`
   * - Quality gates (a value failing them is NaN)
     - e.g. :confval:`mwcs_dtt.dtt_mincoh`, :confval:`mwcs_dtt.dtt_maxerr_cycles`, :confval:`mwcs_dtt.dtt_maxdtt`
     - set to their loosest value
     - :doc:`methods_tests`
   * - Network dv/v: weighted mean, trimmed mean, percentiles over pairs
     - :confval:`mwcs_dtt_dvv.dvv_weighted_mean` (Y), ``dvv_trimmed_mean`` (Y)
     - N
     - :ref:`step_dvv`

.. _audit_minimal:

Minimal processing
------------------

To see the effect of each option, switch off everything that can be:

.. code-block:: sh

    msnoise config set cc.time_norm_before_whiten 0
    msnoise config set cc.whitening N
    msnoise config set cc.time_norm_after_whiten 0
    msnoise config set cc.cc_type_single_station_AC CC
    msnoise config check

The data are then only detrended, tapered, high-passed (0.01 Hz), demeaned
per window, band-passed and correlated. Add the options back one by one and
compare the CCFs (``msnoise cc plot interferogram``) and the dv/v.

Reproduce one window by hand
----------------------------

The tutorials write each operation out in a few lines (simplified versions
of the package functions, named in their text), then run MSNoise itself on
real data: :doc:`notebooks/nb_tutorial_preprocessing` (normalisation and
whitening), :doc:`notebooks/nb_tutorial_cc_pcc` (CC and PCC; PCC with the
package function).
:doc:`notebooks/nb_unit_99_end_to_end` runs the whole chain on synthetics
with a known dv/v and compares each output to the answer. Read the
intermediate files with :class:`~msnoise.results.MSNoiseResult`
(``get_ccf_raw`` for each window when :confval:`cc.keep_all` = Y).

What the documentation's numbers rest on: :ref:`test_data`.
'''
