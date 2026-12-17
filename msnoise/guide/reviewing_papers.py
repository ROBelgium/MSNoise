# Documentation module: the text below is the page "Reporting and reviewing MSNoise processing" of the
# MSNoise documentation (rendered by Sphinx automodule). Edit it here.
r'''.. _reviewing_papers:

Reporting and reviewing MSNoise processing
==========================================

"Processed with MSNoise" does not say how: the result depends on a few
dozen parameters. This page lists what a paper should report, how to get it
in one file, and what a reviewer can check, including for papers processed
with MSNoise 1.x.

.. contents::
    :local:

For authors: report the project file
------------------------------------

The project YAML holds every value that differs from the defaults, the
workflow (bands, references, methods), the data sources and the stations:

.. code-block:: sh

    msnoise db export-yaml project.yaml     # attach it, or add it to the MRP registry
    msnoise --version

Give the MSNoise version with it: defaults change between versions. Files
written by :meth:`~msnoise.results.MSNoiseResult.export_dvv` carry the full
parameters of their lineage and the version in their attributes
(``msnoise_params``, ``msnoise_version``). Publishing in the
:doc:`registry <papers>` lets anyone rerun the processing with one command.

In the text, state at least:

- data: network, stations, channels, period, sampling rate, response removed
  or not;
- cross-correlation: window length and overlap, time normalisation before
  and after whitening, whitening type, CC or PCC, components and pair types
  (station pairs, single-station, autocorrelations), band(s);
- stacks: moving-stack windows and method; reference period (fixed dates or
  rolling);
- dv/v: method(s), band, lag window (start, width; after the direct wave or
  fixed), quality thresholds, how pairs are combined (weighted mean, median…),
  what the error bars are.

For reviewers: what to check
----------------------------

- **The lag window.** For station pairs it should start after the direct
  wave (2.0 default: distance / ``*_v``); a fixed 5 s start (1.x default)
  includes surface waves on pairs further apart than a few km.
- **The reference.** A reference that includes the change makes it smaller;
  a rolling reference gives changes against the previous days, not an
  absolute curve.
- **The error bars.** In 2.0 they are calibrated standard deviations
  (:ref:`methods_errors`); in 1.x they were not, and the MWCS of 1.x
  recovered about 2/3 of the dv/v at low SNR
  (:ref:`migration_1x_differences`).
- **The number of pairs** behind each value (``n_pairs`` in the dv/v files):
  after a large event few pairs pass the tests (:ref:`recipe_large_earthquake`).
- **Changes of the noise source**: seasonal dv/v at the period of the
  microseism, or a change at the same time as a change of the spectrum
  (:ref:`whitening_dvv`, :doc:`result_quality`).
- **The time labels**: 2.0 labels a stack by the end of its window, 1.x by
  its start: one day of difference on daily stacks
  (:ref:`concepts_time_labels`).

The full list of operations and what can be switched off:
:doc:`audit_chain`.

Papers processed with MSNoise 1.x
---------------------------------

When a 1.x paper does not report a parameter, it was probably the default
of its version. The processing defaults were the same from 1.3 to 1.6.5
except for the rows below (checked in the released sources; 1.4 not
checked):

.. list-table::
   :header-rows: 1
   :widths: 30 23 23 24

   * - Parameter
     - 1.3
     - 1.5
     - 1.6, 1.6.5
   * - ``resampling_method``
     - Resample (scikits.samplerate), ``decimation_factor`` 5
     - Lanczos (a = 1)
     - Lanczos (a = 1)
   * - ``ref_begin`` / ``ref_end``
     - −100 / 0 (rolling, days)
     - 1970-01-01 / 2018-01-01
     - 1970-01-01 / 2021-01-01
   * - ``whitening``
     - always
     - A
     - A; ``whitening_type`` B
   * - ``cc_type``
     - CC
     - CC
     - CC (PCC available)
   * - ``stretching_max`` / ``nsteps``
     - —
     - —
     - 0.01 / 1000

Same in all of them: ``cc_sampling_rate`` 20 Hz, ``corr_duration`` 1800 s,
``overlap`` 0, ``maxlag`` 120 s, ``windsorizing`` 3 (clip at 3 × RMS),
``keep_all`` N, ``mov_stack`` 5 (days), ``dtt_lag`` static, ``dtt_minlag``
5 s, ``dtt_width`` 30 s, ``dtt_sides`` both, ``dtt_mincoh`` 0.65,
``dtt_maxerr`` 0.1, ``dtt_maxdt`` 0.1. The frequency bands and MWCS windows
were in the ``filters`` table, without defaults.

What 1.x computed differently, including its bugs, and the 2.0 settings
closest to it: :ref:`migration_1x_differences` and
:ref:`migration_1x_behaviour`. On real data: :doc:`comparison`.
'''
