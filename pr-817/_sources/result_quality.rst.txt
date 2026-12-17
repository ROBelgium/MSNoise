.. _result_quality:

Is my result good?
==================

A dv/v curve always comes out of the workflow. This page lists the checks
that tell a measured change from an artefact, in the order of the
processing: data, CCFs, reference, dv/v of each pair, network dv/v. Each
check names the command or Python call that shows it.

.. admonition:: Run it yourself: example notebooks
   :class: seealso

   - :doc:`/notebooks/nb_methods_statistics`
   - :doc:`/notebooks/nb_dvv_pairs`
   - :doc:`/notebooks/nb_unit_09_rolling_reference`

   All the notebooks: :doc:`/notebooks/index`.

1. The run itself
-----------------

- ``msnoise config check`` before running, and again after a change: it
  flags parameters that work against each other (a band too narrow for the
  MWCS window, a dv/v step without a reference).
- ``msnoise info``: no job left In progress or Failed. A failed job leaves a
  gap that looks like missing data.
- ``msnoise plot data-availability``: a dv/v change that starts with a gap,
  a new station or a channel change is suspect.

2. The CCFs
-----------

- ``msnoise cc plot distance``: the reference CCFs of all pairs against
  distance. The direct waves should line up on a move-out; a pair off the
  move-out has a timing, polarity or coordinate problem.
- ``msnoise cc plot interferogram STA1 STA2``: the moving stacks of one pair
  against time. Stable waveforms in the lag window are what dv/v measures; a
  window dominated by a few bright days (earthquakes, a noisy period) is not
  measuring the medium.
- ``msnoise stats plot-psd``: a change in the noise level or its spectrum
  (seasonal sources, a pump, a new road) can move dv/v without any change in
  the medium.

3. The reference
----------------

Noise in the reference is the same for every moving stack: it does not
scatter the dv/v curve, it shifts it by a constant offset per pair
(:ref:`methods_errors_reference`). With a reference SNR (coda / noise in the
lag window) of 5, the offset is about 0.02 % at 0.1–1 Hz; at 2 it is
0.05–0.07 %.

- Changes between two dates are not affected; the absolute level of one
  pair's curve is.
- A reference taken before a large change (an eruption, an earthquake) may
  no longer resemble the CCFs after it. Then MWCS and stretching return NaN
  rather than a wrong value, and the WCT values scatter: take a second
  reference after the event (:ref:`recipe_large_earthquake`), or a rolling one
  (:doc:`workflow_dvv/012_rolling_reference`).

4. The dv/v of each pair
------------------------

- **Share of days kept.** Each method sets a day to NaN when the current CCF
  does not match the reference well enough (:ref:`methods_tests`). Few days
  kept on a pair means a low SNR in that band and lag window: try longer
  stacks, another band, or a window closer to the direct waves.
- **Error bars against scatter.** In a quiet period the day-to-day scatter
  should be about the size of the error bars (0.8–1.6 on real data,
  :ref:`methods_errors`). Scatter much larger than the errors means a
  change the model does not hold (lag-dependent dv/v, cycle skips).
- **Pairs agree with each other.** Look at the pairs one by one:
  :meth:`~msnoise.results.MSNoiseResult.get_dvv_pair` gives one pair,
  :meth:`~msnoise.results.MSNoiseResult.get_dvv_pairs` all of them or a
  selection by station (:doc:`notebooks/nb_dvv_pairs`). A network change
  shows on most pairs; a change on the pairs of one station only points to
  that station (instrument, site, timing):
  :func:`~msnoise.plots.virtual_source.plot_virtual_sources` shows it on a
  map.
- **Clock errors.** MWCS fits the delay against lag with an intercept: a
  delay that is the same at all lags (intercept ``a`` changes, slope does
  not) is a clock shift, not a velocity change
  (``msnoise cc dtt plot mwcs-dtt-day``).

5. The network dv/v
-------------------

- **Methods agree.** Run two or three methods on the same stacks
  (:ref:`choose_dvv_method`). A change seen by one method only is suspect.
  At 5–10-day stacks MWCS and stretching typically correlate at 0.9 or more.
- **Number of pairs.** The aggregate files hold ``n_pairs`` per day: a jump
  in the curve where the number of pairs changes is the network changing,
  not the medium.
- **Mean, median, weighted mean.** The aggregate step writes them all
  (:doc:`workflow_dvv/009_compute_dvv`). If they disagree, a few pairs drive
  the mean: look at them.
- **Seasonal and environmental signals.** Rain, groundwater, temperature and
  snow change dv/v by up to a few 0.1 %, often with a yearly period. Before
  reading a change as tectonic or volcanic, fit or remove a seasonal term
  (:doc:`notebooks/nb_dvv_pairs`) and compare with the weather.
- **Stack length.** A moving stack of N days smooths the curve and delays a
  sudden change: with the window-end label, a step appears at the event date
  and reaches its full size N days later.

Checklist
---------

- ``config check`` clean, no failed jobs, no data gap at the change.
- CCFs line up on the move-out; the lag window is stable over time.
- Reference SNR at least 5, or the offset per pair accepted.
- Most days kept; errors about the size of the quiet-period scatter.
- The change is on most pairs, with two methods, and with a steady number
  of pairs.
- Seasonal term removed or compared before interpreting.

Then test the change itself: :ref:`tsa_significance` (``compare_periods``
gives the change between two periods with a 95 % interval that accounts for
the day-to-day persistence; ``robust_trend`` fits a step or a recovery).
