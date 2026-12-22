# Documentation module: the text below is the page "Choosing parameters" of the
# MSNoise documentation (rendered by Sphinx automodule). Edit it here.
r'''.. _choosing_parameters:

Choosing parameters
===================

The defaults run a complete dv/v project for cross-correlations between
stations at 0.1–1 Hz. This page says what to change for your network and
target, in the order you decide it. Every parameter is in
:doc:`config_reference`; ``msnoise config explain NAME`` prints its meaning,
unit and values, and ``msnoise config check`` flags combinations that do not
fit.

.. contents::
    :local:

Example: five stations, 0.1–1 Hz
--------------------------------

.. code-block:: sh

    msnoise config set filter.freqmin 0.1          # the defaults already,
    msnoise config set filter.freqmax 1.0          # shown for clarity
    msnoise config set cc.components_to_compute ZZ # vertical, station pairs
    msnoise config set stack.mov_stack "(('1D','1D'),('5D','1D'))"
    msnoise config check

Five stations give 10 station pairs. The 5-day stack smooths the daily
values; the reference is, by default, the whole period. The sections below
explain each choice.

1. Frequency band
-----------------

Lower frequencies sample deeper and are more stable (the microseism, about
0.1–0.5 Hz, is strong everywhere); higher frequencies sample the shallow
part, with a weaker and more variable noise source, so they need more
stacking. The band is ``filter.freqmin`` / ``freqmax``. The dv/v methods
follow it: an empty (or 0) band parameter takes the band of the step before
it, so ``mwcs.freqmin``, ``wavelet.wct_freqmin``,
``wavelet_dtt.wct_dtt_freqmin`` and ``wavelet_dtt_dvv.dvv_freqmin`` are
empty by default and change with the filter. Set them to measure in a
narrower band; ``msnoise config check`` then lists them, and
``msnoise config follow-band filter_1`` (or the button on the step page of
the web admin) empties them again. Check the noise content first:
:doc:`workflow_psd/0000_intro` computes PSDs of the raw data. Several
bands: ``msnoise config add-band`` (:doc:`workflow_000/005_configsets`).

.. _recipe_band:

Parameters in seconds, per band
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The parameters in seconds of the dv/v steps are empty by default and follow
the lower band limit (``mwcs.freqmin`` for MWCS, ``filter.freqmin`` for
stretching, ``wct_dtt_freqmin`` for the wavelet): ``mwcs_wlen``, the widths
(``dtt_width``, ``stretching_width``, ``wct_width``) and the starts for single
stations (``dtt_ac_minlag``, ``stretching_ac_minlag``, ``wct_ac_minlag``) take
the values of the table below, interpolated between its bands; below 0.1 Hz
and above 2 Hz they keep the same number of periods. ``mwcs_step`` =
``mwcs_wlen`` / 6; ``mwcs_whiten_mute`` is half a period. Two floors:
``mwcs_wlen`` ≥ 5 / (``freqmax`` − ``freqmin``) and ``dtt_width`` ≥ 2.5 ×
``mwcs_wlen``. The web admin shows the value in the empty field. A value you
set is kept as it is. The sampling rate, ``ramn_window`` and the starts for
station pairs (``dtt_minlag`` …) do not follow the band.

A long window is worth it when the coda lasts: with a coda that decays by e
in half the width or more, MWCS and stretching scatter 3–8 times less than
with windows of the same number of periods as at 0.1 Hz, the WCT 1–3 times
less (synthetics, 0.5–2, 1–4 and 2–8 Hz). With a coda much shorter than the
window (decay in a tenth of it) MWCS scatters up to 2–3 times more: look at
the CCFs (``msnoise cc plot interferogram``) and set a shorter width then.

The table gives the starting points per band (check them on your CCFs and
with the benchmark notebooks):

.. list-table::
   :header-rows: 1

   * - band (Hz)
     - ``cc_sampling_rate`` / ``preprocess_lowpass`` (Hz)
     - ``mwcs_wlen`` / ``mwcs_step`` (s)
     - ``dtt_``, ``stretching_``, ``wct_ac_minlag`` (s)
     - ``dtt_``, ``stretching_``, ``wct_width`` (s)
     - ``ramn_window`` (s)
   * - 0.02–0.2
     - 5 / 1.5
     - 60 / 10
     - 25
     - 150
     - 12–25
   * - 0.1–1 (defaults)
     - 20 / 8
     - 12 / 2
     - 5
     - 30
     - 2.5–5
   * - 0.5–2
     - 20 / 8
     - 6 / 1
     - 4
     - 30
     - 0.5–1
   * - 1–4
     - 20 / 8
     - 4 / 0.7
     - 2
     - 20
     - 0.25–0.5
   * - 2–8
     - 40 / 15
     - 3 / 0.5
     - 1
     - 15
     - 0.1–0.25

Rules behind the table:

- sampling rate ≥ 2.5 × ``freqmax``, ``preprocess_lowpass`` between
  ``freqmax`` and the Nyquist frequency;
- ``mwcs_wlen`` ≥ 1 period of ``mwcs.freqmin`` (3 is safer), ``mwcs_step``
  ≈ ``mwcs_wlen`` / 6;
- lag window: after the direct wave (``dtt_lag = dynamic`` starts at
  distance / ``dtt_v``; at the default 1 km/s that is already after the
  surface waves, so ``dtt_minlag`` = 0; autocorrelations start at
  ``dtt_ac_minlag``), as long as the coda is above the noise
  (``msnoise cc plot interferogram``), at least 3 periods of ``freqmin`` and
  3 MWCS windows;
- ``ramn_window`` ≈ a quarter of the longest period (Bensen et al., 2007),
  which ``ramn_window = 0`` (auto) uses for each filter band;
- ``maxlag`` ≥ the end of the lag window, ``corr_duration`` ≥ 2 ×
  ``maxlag``.

What follows the band without change: the WCT (grid ``wct_vpo`` per octave, smoothing in
octaves and wavelet scales; only its minimum lag window,
``wct_codacycles``, is in periods),
``dtt_maxerr_cycles``, ``dtt_maxdtt`` / ``stretching_max`` (fractions), the
whitening tapers (fractions of the band) and all error estimates.
``msnoise config check`` flags the parameters that do not fit the band.

2. Pairs and components
-----------------------

The ``filter`` set decides which pair types are computed:
``CC`` (two stations, default Y), ``SC`` (two components of one station,
N) and ``AC`` (autocorrelation, N).

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Network
     - Start with
   * - 5 or more stations
     - ``CC`` with ``components_to_compute = ZZ`` (default). Add
       ``ZE,ZN,…`` for more pairs, ``rotation_components = RR,TT`` for
       radial / transverse (:ref:`step_rotate`).
   * - 1 to 4 stations
     - Also ``SC = Y`` with ``components_to_compute_single_station = EN,ZE,ZN``
       (cross-components of one station) and/or ``AC = Y`` with
       ``ZZ,EE,NN``. Autocorrelations use PCC by default
       (:confval:`cc.cc_type_single_station_AC`); check their spectra first
       (:ref:`step_cc`).
   * - Volcano, few stations close together
     - ``CC`` between all stations, plus ``AC`` / ``SC`` if fewer than about
       five: autocorrelations sample right under each station, but their
       coda follows the local source spectrum (tremor, a peaked microseism)
       more than cross-correlations do; compare both. Worked cases:
       :doc:`notebooks/index` (Case studies).
   * - Very large arrays
     - Limit the pairs with ``max_distance`` and read
       :ref:`large_arrays`.

.. _choose_mov_stack:

3. Time resolution: moving stacks
---------------------------------

``stack.mov_stack`` lists ``(window, step)`` pairs: ``('5D','1D')`` is a
5-day stack every day. A longer window gives a smoother, more reliable
curve but blurs fast changes: start with 1 and 5 days, look at the result,
then adjust. All windows go in one stack set:

.. code-block:: sh

    msnoise config set stack.mov_stack "(('1D','1D'),('7D','1D'),('30D','1D'))"

Shorter than a day: ``('6h','1h')`` with ``cc.corr_duration`` shorter than
the step. ``stack.mov_min_coverage`` drops stacks with too few windows
(0.5: a 30-day stack needs 15 days). ``stack.wienerfilt`` denoises the CCF
image before stacking (:ref:`step_stack`).

4. Reference
------------

By default the reference is the stack of the whole period
(``refstack.ref_begin`` 1970-01-01 to ``ref_end`` 2100-01-01). Choose:

- **a quiet period** (absolute dates) when you look for changes after it,
  e.g. a year before an eruption;
- **a rolling reference** (negative values, e.g. ``ref_begin -30D``,
  ``ref_end -5D``; ``ref_end`` at least one stack window back) when the CCFs
  change too much for one reference. Each measurement is a change against
  the previous days; the curve is rebuilt from them
  (``dvv_reconstruct = Y``, the default;
  :doc:`workflow_dvv/012_rolling_reference`);
- **a second reference** after a large event: a second ``refstack`` set
  (:ref:`recipe_large_earthquake`).

5. Normalisation and whitening
------------------------------

The defaults follow :footcite:t:`Bensen2007`: clip at 3 × RMS before
whitening (:confval:`cc.time_norm_before_whiten`), whiten every
cross-correlation (``whitening = A``, with ``whitening_type = B``: unit
amplitude in the band), then running-absolute-mean
normalisation per band (:confval:`cc.time_norm_after_whiten` = -2). Change
them only with a reason: one-bit (:ref:`recipe_onebit`), no whitening for
rotated components, PSD whitening. :ref:`step_cc` explains each option.

6. dv/v method
--------------

MWCS, stretching and the wavelet method run by default on the same stacks:
:doc:`choose_dvv_method` says which to trust for your data. Each has a lag
window (``*_lag``, ``*_minlag``, ``*_width``): see the table above.

7. Check
--------

``msnoise config check`` before running; after a first run,
:doc:`result_quality` (a checklist for the dv/v curve) and
:doc:`troubleshooting`. To rerun after a change: :ref:`reprocess_data`.

.. footbibliography::
'''
