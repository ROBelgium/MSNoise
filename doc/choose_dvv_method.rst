.. _choose_dvv_method:

Which dv/v method?
==================

MSNoise measures dv/v in the coda with three methods: stretching, MWCS and
wavelet coherence (WCT). A fourth, spectroscopy df/f
(:ref:`step_spectro`, newer and not compared here), measures it on the
spectrum of the whole CCF. All of them run on the same moving
stacks and reference, so you can run two or three of them and compare: that
costs little next to the cross-correlation. This page says what each method
assumes and where it does well. :ref:`physics` explains the measurement;
:ref:`methods` gives the statistics.

.. admonition:: Run it yourself: example notebooks
   :class: seealso

   - :doc:`/notebooks/nb_unit_05_mwcs`
   - :doc:`/notebooks/nb_unit_06_stretching`
   - :doc:`/notebooks/nb_unit_07_wct`
   - :doc:`/notebooks/nb_unit_08_dvv_methods`

   All the notebooks: :doc:`/notebooks/index`.

The short answer
----------------

- **Start with stretching.** It is the most stable method on real data and
  its error bars are the right size. Use it as the reference that the other
  methods are compared with.
- **Add the WCT** if you need dv/v as a function of frequency (depth), or
  short stacks: it keeps the most days at 1-day stacks.
- **Add MWCS** for the delay against lag time (clock errors, a dv/v that
  depends on lag), or to compare with older studies, most of which used it.
- **Run at least two.** On real data there is no ground truth; agreement
  between methods is the main check (:ref:`result_quality`).

What each method measures
-------------------------

.. list-table::
   :header-rows: 1
   :widths: 16 28 28 28

   * -
     - MWCS
     - Stretching
     - Wavelet coherence (WCT)
   * - Measures
     - delay in each window (phase against frequency), then dt/t = slope of
       delay against lag
     - the stretch of the reference that best matches the current CCF
     - delay per frequency and lag, then dt/t per frequency
   * - Assumes
     - delay grows linearly with lag; enough independent frequencies per
       window
     - the whole lag window is stretched by one factor
     - delay grows linearly with lag at each frequency
   * - Output
     - dt/t over the band; delay per window (clock check: intercept ``a``)
     - dt/t over the band and the correlation coefficient
     - dt/t per frequency and its band average
   * - Rejects a day when
     - window coherence, error or dt/t out of range; phase test
       (:confval:`mwcs_dtt.dtt_pmax`)
     - correlation below :confval:`stretching_dvv.dvv_quality_min`
     - phase-consistency test (:confval:`wavelet_dtt.wct_pmax`)
   * - Cost
     - medium
     - low
     - highest

How they compare
----------------

On a known dv/v (Ridgecrest 2019 stacks stretched by a 0.3 % sine,
:ref:`comparison`), the share of the injected dv/v recovered, 1-day / 5-day
stacks:

=================  =============  ============  ===========
pairs              MWCS           stretching    WCT
=================  =============  ============  ===========
inter-station      0.93 / 0.99    1.00 / 1.00   0.97 / 1.00
autocorrelation    0.98 / 0.99    1.00 / 1.00   0.99 / 0.97
=================  =============  ============  ===========

On real data (same stations, before the M6.4):

- **Days kept at 1-day stacks:** MWCS 34 %, stretching 29 %, WCT 95 %. The
  gates of MWCS and stretching reject days whose CCF is too far from the
  reference; the WCT keeps the frequencies that pass its test.
- **Agreement with stretching (correlation):** MWCS 0.70, WCT 0.69 at 1-day
  stacks; 0.94–0.98 for MWCS at 5–10-day stacks on UnderVolc.
- **Error bars:** reported error / day-to-day scatter 0.90 (stretching),
  0.86 (WCT), 1.59 (MWCS, conservative at 1 day).

Choosing from your data
-----------------------

- **Short stacks (1–2 days), low SNR:** WCT, then stretching. MWCS needs
  several coherent windows per day.
- **Large changes (above about 1 %):** stretching over a wide enough
  :confval:`stretching.stretching_max`, or MWCS. A change that moves the
  coda by more than half a period is ambiguous for a phase method: check that
  :confval:`mwcs_dtt.dtt_maxdtt` and :confval:`wavelet_dtt.wct_maxdtt` cover
  it.
- **Depth dependence:** the WCT (one dt/t per frequency), or several bands
  with any method.
- **A dv/v that changes along the coda**, or a clock error: MWCS, whose
  delay per window shows both (``msnoise cc dtt plot mwcs-dtt-day``).
- **Narrow band or short window:** MWCS needs at least 2.5 independent
  frequencies per window, :math:`(f_{max} - f_{min})\,T` with :math:`T` =
  :confval:`mwcs.mwcs_wlen`; ``msnoise config check`` tells you when the
  band is too narrow.
- **Autocorrelations:** all three, with their single-station defaults (one
  lag side, a window starting after the zero-lag peak).

.. seealso::

   - :doc:`workflow_dvv/0000_intro`: the steps of each method.
   - :doc:`benchmarks`: each step on known inputs.
   - :ref:`result_quality`: how to check the result.
