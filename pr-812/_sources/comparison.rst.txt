.. _comparison:

Comparison with MSNoise 1.x
===========================

The same data were run through three versions of MSNoise:

.. admonition:: Run it yourself: example notebooks
   :class: seealso

   - :doc:`/notebooks/nb_case_three_components`
   - :doc:`/notebooks/nb_case_large_earthquake`
   - :doc:`/notebooks/nb_results_plots`

   All the notebooks: :doc:`/notebooks/index`.

- **1.6.5**: the version most users run today (MWCS and stretching).
- **pre-2.0**: the 1.x code base on its way to 2.0 (branch
  ``pre-alec-version``, January 2025); it adds the wavelet method (WCT).
- **2.0**: this version.

Each version ran in its own Python environment, with the dependency versions
of its release date. Inputs were identical: stations, days, frequency band and
moving stacks. The figures on this page are static: they were made once,
before the 2.0 release, and are not rebuilt with the documentation.

The 2.0 runs used a lag window starting 5 s after distance / velocity, the
default at the time. The default is now 0 s for station pairs
(:confval:`mwcs_dtt.dtt_minlag`); rerun on Ridgecrest, the injection recovery
is the same or better (MWCS, 1-day stacks: +0.03; other methods ±0.01) and the
autocorrelations are unchanged.

.. contents::
   :local:
   :depth: 1

Data sets
---------

**Ridgecrest 2019.**

- 5 stations of the CI network (CLC, WRC2, TOW2, JRC2, SLA), vertical,
  2019-06-20 → 07-20.
- M6.4 on July 4 and M7.1 on July 6; CLC is a few km from the rupture.
- 0.5–2 Hz, 1-day and 5-day moving stacks.
- Reference: June 20 → July 3.

**UnderVolc** (Piton de la Fournaise, network YA, :footcite:t:`Lecocq2014`).

- 8 stations, 28 pairs, 2009-10 → 2011-01.
- 0.2–0.85 Hz: the settings of the 2014 paper.

Accuracy: a known dv/v
----------------------

- **Injection:** each version's own pre-event Ridgecrest stacks were stretched
  by a known dv/v, a 0.3 % sine with a 10-day period.
- **Control:** a second run wrote the same stacks back with no injection.
- **Recovery:** the slope of (injected − control) against the truth; 1 is
  exact.
- **Why a control:** real noise and real changes cancel in the difference, so
  recovery measures the dv/v method alone.

.. figure:: /.static/comparison/rc_injection.png
   :width: 100%

   Recovery of the injected dv/v, each version with its default parameters.
   Left: inter-station pairs. Right: autocorrelations.

.. list-table:: Recovery, 1-day / 5-day stacks
   :header-rows: 1

   * - pairs
     - method
     - 1.6.5
     - pre-2.0
     - 2.0
   * - inter-station
     - MWCS
     - 0.69 / 0.94
     - 0.49 / 0.82
     - **0.93 / 0.99**
   * -
     - stretching
     - 0.99 / 0.99
     - 0.99 / 0.99
     - **1.00 / 1.00**
   * -
     - WCT
     - —
     - 0.80 / 0.38
     - **0.97 / 1.00**
   * - autocorrelation
     - MWCS
     - 0.76 / 0.86
     - −0.21 / 0.69
     - **0.98 / 0.99**
   * -
     - stretching
     - 0.51 / 0.64
     - 0.10 / 0.18
     - **1.00 / 1.00**
   * -
     - WCT
     - —
     - no value
     - **0.99 / 0.97**

- **Parameters are not the cause.** Setting the old versions to the 2.0
  parameter values does not improve them (MWCS, 1 day: 0.50 and 0.48).
- **Quality gates.** 2.0 rejects low-quality 1-day values: it keeps 34 % of
  MWCS and 29 % of stretching pair-days.

  - On the pair-days 2.0 keeps, 1.6.5 MWCS recovers 0.92 and pre-2.0 0.97.
  - The selection therefore explains part of the MWCS gain.

- **Autocorrelations.** Single-station dv/v is now usable with every method.
  The changes behind it:

  - phase cross-correlation;
  - one lag side;
  - no whitening of the autocorrelation;
  - a lag window that starts after the zero-lag peak.

Quality on real data
--------------------

- **No ground truth.** On real data the test is agreement between methods.
  Stretching is the reference here: it is the most stable method in every
  version.
- **Agreement with stretching** (Ridgecrest, before the M6.4): correlation of
  MWCS and WCT dv/v with stretching dv/v of the same version.

  - MWCS, 1 day: 0.40 (1.6.5), 0.15 (pre-2.0), **0.70** (2.0).
  - WCT, 1 day: 0.04 (pre-2.0), **0.69** (2.0).

- **Error bars.** The table gives the reported error divided by the day-to-day
  scatter; a value near 1 means the error bar is the right size.

  .. list-table::
     :header-rows: 1

     * - method
       - 1.6.5
       - pre-2.0
       - 2.0
     * - MWCS
       - 0.85
       - 0.92
       - 1.59
     * - stretching
       - 12
       - 13
       - **0.90**
     * - WCT
       - —
       - 0.05
       - **0.86**

  - Stretching errors in 1.x are the half-width of the correlation peak, not a
    standard deviation.
  - pre-2.0 WCT errors are 20 times too small.
  - 2.0 MWCS errors are conservative at 1 day.

.. figure:: /.static/comparison/rc_quality.png
   :width: 100%

   Left: MWCS and WCT dv/v against stretching dv/v. Right: reported error
   against day-to-day scatter.

After the M7.1: when dv/v cannot be measured
--------------------------------------------

- **The stacks no longer match the reference.** After the M7.1 the daily stacks
  correlate with the pre-event reference at about 0 (0.25–0.5 before):
  aftershocks dominate the wavefield.
- **1.x still reports a value** on 55–100 % of these pair-days: noise of
  ±0.5–1 %, with error bars that do not flag it.
- **2.0 returns NaN** on almost all of them:

  - MWCS and stretching: their quality gates;
  - WCT: the phase-consistency test (:confval:`wavelet_dtt.wct_pmax`).

- **A rolling reference does not help**
  (:mod:`~msnoise.s04_refstack`). Tried with the 10 to 5 and the 3 to 1 days before each
  day: consecutive post-event days do not correlate in this band either.
- **Conclusion:** at these stations and at 0.5–2 Hz, the coseismic change is
  not measurable from 1-day stacks against the pre-event reference. A
  reference taken after the event, or a second one months later, makes the
  recovery measurable: see :ref:`recipe_large_earthquake`.

.. figure:: /.static/comparison/rc_network_1D.png
   :width: 100%

   Network dv/v, 1-day stacks. Shaded: the M6.4 and M7.1. After the M7.1,
   1.x values are noise; 2.0 gives NaN.

UnderVolc: the 2014 result
--------------------------

- **All versions reproduce the 2014 result:** an increase from November 2009
  to July 2010, a decrease before the October 2010 eruption, then recovery.
- **Stretching:** the three versions give the same curve (correlation
  0.96–1.00).
- **MWCS:**

  - 5-day and 10-day stacks: the same curve (0.94–0.98).
  - 1-day stacks: 2.0 agrees with stretching about as well as 1.6.5 (0.84 and
    0.89), and better than pre-2.0 (0.72).

- **WCT:**

  - 2.0 follows stretching (0.83–0.91).
  - pre-2.0 WCT is noise.

- **WCT amplitude.** 2.0 WCT dv/v is 0.6–0.7 times the stretching dv/v.
  A known dv/v injected into these stacks is recovered at 1.01, so this is not
  a bias: WCT averages over frequency and lag differently, which matters if the
  real change depends on frequency or lag.

.. figure:: /.static/comparison/uv_network_5D.png
   :width: 100%

   UnderVolc network dv/v (median over 28 pairs), 5-day stacks. Red: eruptions.

Computing time
--------------

CPU seconds on one core, each version with its own defaults.

.. list-table:: Ridgecrest, 5 stations, 31 days, ZZ + AC, 1-day and 5-day stacks (December 2026)
   :header-rows: 1

   * - step
     - 1.6.5
     - pre-2.0
     - 2.0
   * - preprocessing + CC
     - 178
     - 194
     - **125**
   * - stacks + reference
     - 5
     - 65
     - 7
   * - MWCS + dt/t + dv/v
     - 69
     - 28
     - **17**
   * - stretching + dv/v
     - 110
     - 19
     - **5**
   * - WCT + dt/t + dv/v
     - —
     - 558
     - **53**
   * - total without WCT
     - 362
     - 307
     - **155**

2.0 with :confval:`cc.keep_all` N (daily CCFs only, as 1.x). On the UnderVolc
subset (8 stations, 16 months) the dv/v steps per moving stack took 510 / 183
/ 35 s (MWCS) and 1 211 / 45 / 9 s (stretching) for 1.6.5 / pre-2.0 / 2.0.

.. figure:: /.static/comparison/rc_timing.png
   :width: 70%

   Ridgecrest CPU time per step (run of 8 December 2026).

.. footbibliography::
