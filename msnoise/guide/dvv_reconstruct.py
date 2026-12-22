# Documentation module: the text below is the page "Rolling reference" of the MSNoise
# documentation (rendered by Sphinx automodule). Edit it here.
r'''.. currentmodule:: msnoise.core.dvv_reconstruct

.. _rolling_reference:

Rolling references: from relative measurements to dv/v
------------------------------------------------------

The reference stack can be fixed (``refstack.ref_begin``/``ref_end`` are
dates) or rolling (negative integers, e.g. ``-10``/``-6`` windows, or
negative time spans, e.g. ``-10D``/``-6D``; then the operator below averages
the rows present in each time window, gaps included). The two do not measure the same thing.

.. figure:: /.static/diagrams/reference_fixed_rolling.svg
   :width: 100%
   :alt: Moving stacks as a row of boxes. Fixed reference: the mean of the
         stacks between two dates, compared with every stack. Rolling reference
         -10, -6: the reference of row i is the mean of rows i-10 to i-6.

   Fixed reference: every stack against the same REF. Rolling reference
   (``ref_begin = -10``, ``ref_end = -6``): row :math:`i` against the mean of rows
   :math:`i-10` to :math:`i-6`, a window that moves with the row.

Notation
~~~~~~~~

- :math:`\varepsilon_d`: true dv/v of day (or step window) :math:`d`.
- Moving stack ``(R, s)``: row :math:`i`, labelled at the **end** of its
  window (see :ref:`concepts_time_labels`), holds the windows of
  :math:`(L_i - R, L_i]`. Its dv/v is the mean over that window,
  :math:`x_i = (\mathbf K_R\,\boldsymbol\varepsilon)_i`.
- Fixed reference: :math:`m_i = x_i - \bar x_{ref}`: the dv/v of the moving
  stacks, up to a constant.
- Rolling reference ``(b, e)``, :math:`b \le e \le -1`
  (:func:`~msnoise.core.workflow.compute_rolling_ref`): the reference of row
  :math:`i` is the mean of rows :math:`W_i = \{\max(0, i+b), \dots, i+e\}`.
  Rows count the non-empty moving stacks, not days.

What a rolling reference measures
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For small dv/v the stretch of a mean waveform is the mean of the stretches
(checked at waveform level in the notebook below, error < 0.01 % for 0.3 %
changes), so

.. math::

    m_i = x_i - \frac{1}{|W_i|}\sum_{k\in W_i} x_k
    \qquad\Longleftrightarrow\qquad
    \mathbf m = (\mathbf I - \mathbf K_{ref})\,\mathbf x .

:math:`\mathbf I - \mathbf K_{ref}` has **zero gain at zero frequency** and
behaves like a derivative at low frequency (gain :math:`\approx \omega\,c`,
with :math:`c = -(b+e)/2` the delay, in rows, between the current stack and
the centre of its reference):

- a **trend** :math:`a` per row gives a constant :math:`m = a\,c`;
- a **drop between two flat epochs** gives a pulse lasting
  :math:`R/s + |b|` rows, then :math:`m = 0`: the new level is invisible;
- a **step with exponential recovery** gives a pulse and a damped tail of the
  opposite sign.

The measurement is a *change relative to the recent past*, not dv/v(t).
Plotting it, or averaging it over pairs, as dv/v is a common
misinterpretation.

.. figure:: /.static/benchmarks/unit_09_rolling_measures.png
   :width: 100%
   :alt: Three panels (trend, drop, step and recovery): true daily dv/v,
         fixed-reference dv/v, the rolling-reference measurement and its
         cumulative sum.

   What a rolling reference (``-10``, ``-6``) measures for a trend, a drop
   and a step with recovery (orange), against a fixed reference (blue) with
   ``('5D','1D')`` stacks. The cumulative sum of the measurements (red dashes)
   is wrong here; it is right only for ``-1``, ``-1`` (Benchmark 09).

Inversion
~~~~~~~~~

The inversion is closely related to that of measurements made against
several references, by least squares with a constraint on the constant
(Sens-Schönfelder et al. 2014; Brenguier et al. 2014). The derivation below
is written for the MSNoise rolling reference and checked on synthetic series
in
:doc:`/notebooks/nb_unit_09_rolling_reference` and ``tests/test_dvv_reconstruct.py``.
The regularised least squares is standard (Tikhonov).

:math:`\mathbf I - \mathbf K_{ref}` is lower triangular with a unit diagonal,
so a complete, noise-free series is inverted exactly by forward substitution
(:func:`~msnoise.core.dvv_reconstruct.recursive`):

.. math::

    x_i = m_i + \frac{1}{|W_i|}\sum_{k\in W_i} x_k .

Only for ``ref_begin = ref_end = -1`` (previous window) is this the
cumulative sum :math:`x_i = x_{i-1} + m_i`. In every other case the
cumulative sum is wrong (for the trend above, by the factor :math:`c`).
The recursion integrates every measurement error (a random walk) and breaks
at the first missing value, so the ``*_dvv`` steps solve instead
(:func:`~msnoise.core.dvv_reconstruct.reconstruct`), per pair:

.. math::

    \hat{\mathbf x} = \arg\min_{\mathbf x}
      \bigl\|\mathbf W^{1/2}(\mathbf H\mathbf x - \mathbf m)\bigr\|^2
      + \lambda\,\bar w\,\bigl\|\mathbf D_2\mathbf x\bigr\|^2
    \quad\text{subject to}\quad \mathbf a^T\mathbf x = 0,

- :math:`\mathbf H = \mathbf I - \mathbf K_{ref}`, built on the stack rows,
  with the partial references of the first rows exactly as
  :func:`~msnoise.core.workflow.compute_rolling_ref`; the first
  :math:`|e|` rows have no reference and are unknowns without a
  measurement, as are rows rejected by ``dvv_quality_min`` (they are
  solved for, because later rows were compared with them, but reported as
  NaN);
- :math:`\mathbf W = \mathrm{diag}(1/\sigma_i^2)` (measurement errors),
  :math:`\bar w` the median weight, :math:`\lambda` =
  ``dvv_reconstruct_smooth`` (dimensionless);
- :math:`\mathbf D_2`: second difference (smoothness);
- :math:`\mathbf a`: the anchor, mean of :math:`\mathbf x` over
  ``dvv_reconstruct_anchor`` (a period) or over the whole series = 0. A
  rolling reference cannot see a constant; the anchor chooses it.

**Errors.** The noise is in the stacks. The noise of stack :math:`k` enters
its own measurement and, through the references, those of later rows: the
measurements are not independent. With
:math:`\hat{\mathbf x} = \mathbf N^{-1}\mathbf H^T\mathbf W\,\mathbf m`,

.. math::

    \mathrm{cov}(\hat{\mathbf x}) = \mathbf T\,\mathbf S\,\mathbf R\,\mathbf S\,\mathbf T^T,
    \qquad \mathbf T = \mathbf N^{-1}\mathbf H^T\mathbf W\mathbf H,

:math:`\mathbf R` the correlation of overlapping stacks and
:math:`\mathbf S` their standard deviations, such that each
:math:`\sigma_i` is the error of stack :math:`i` minus its reference. The
result is about the error of one stack, at any distance from the anchor: it
does not grow with the length of the series. On synthetics (-1/-1 to
-30/-6, 1- and 5-day stacks, 120 days) the error is 1.03–1.06 of the
scatter. Taken as independent, the measurements would give a random walk,
5 times too large after 90 days with -1/-1. What does add up is an error that
belongs to one measurement and not to a stack (a cycle skip): see below.

Bad measurements
~~~~~~~~~~~~~~~~

A cycle skip, a glitch or a window with a wrong peak gives one relative
measurement far from the others. In a plain least-squares solution (and in a
cumulative sum) it shifts every later value. With
``dvv_reconstruct_robust=Y`` (default) each anomaly is read both ways: the
measurement is wrong and is left out, or dv/v has a real step there, and the
smoothness is not asked across it. The reading with the lower misfit +
roughness is kept if it gains more than 9 (3 robust standard deviations,
never below the stated errors); the bad measurement must beat the step by
as much. The worker logs the dates of both.

- An earthquake step is kept whole and on its day, even at several hundred
  times the error.
- Six bad measurements in 110–119 rows, some of them close to each other
  (36 random draws, ``-5``/``-1`` to ``-20``/``-10``): all left out.
- It needs several rows per reference (``-10``/``-6``, ``-20D``/``-10D``).
  With the previous window (``-1``/``-1``) one bad measurement and one step are
  the same data: the step is kept.
- With a short reference (``-3``/``-1``, ``-5``/``-1``) a bad measurement below
  about 50 times the error can stay.

Gaps and long series
~~~~~~~~~~~~~~~~~~~~

A gap longer than the reference leaves the dv/v levels on either side
unlinked, and the reconstruction warns. They are then joined by "no change
since the last row before the gap", with the median measurement error (the
curvature penalty alone would extrapolate the slope before the gap). With a
reference of one window only (``-10D``/``-10D``, as James et al. 2017), every
missing row breaks the chain of the row 10 days later. For seasonal or multi-year changes, use a fixed
reference per instrument epoch, and the rolling reference for short-term
changes or to bridge a period where the waveform changes.

.. figure:: /.static/benchmarks/unit_09_reconstruction.png
   :width: 100%
   :alt: Measurements against a rolling reference with noise and a gap, and
         their reconstructions for three values of lambda, against the
         fixed-reference curve, with an error band.

   Reconstruction of noisy measurements (σ = 0.02 %, 4 rejected rows) with
   :math:`\lambda` = 0.01, 3 and 100, against the fixed-reference curve (blue).
   Grey: ±1 error for :math:`\lambda` = 0.01 (Benchmark 09).

Removing the moving stack
~~~~~~~~~~~~~~~~~~~~~~~~~

``dvv_reconstruct=deconvolve`` solves for the dv/v of each step window,
:math:`\mathbf H = (\mathbf I - \mathbf K_{ref})\,\mathbf K_R`. The boxcar
:math:`\mathbf K_R` has spectral zeros at periods :math:`R/k`, so this
relies on the regularisation: sharp changes are recovered better than by the
moving stack, but rounded, unless they are far above the errors (a step is
then recognised, see above). With a fixed reference nothing is reconstructed.

Choosing the reference
~~~~~~~~~~~~~~~~~~~~~~

- ``ref_end`` must not reach into the current stack: with ``(R, s)`` moving
  stacks use ``ref_end <= -R/s`` (``msnoise config check`` warns), otherwise
  the reference contains the current data and the change is damped.
- Changing an existing reference set from fixed to rolling (or the
  offsets): recompute with ``msnoise reset refstack_1 -a -d --clear``. The
  first ``|ref_end|`` rows get no rolling reference, so without ``--clear``
  the old fixed-reference values of those rows stay in the files and are
  taken as measurements.
- Data added or recomputed later (a late station day, a re-run of the
  preprocessing) change the reference of the rows after it. When the stack
  of that day is done, the dv/v rows that use it in their reference are
  queued again (``new-jobs``, or inline with ``hpc=N``): the next
  ``|ref_begin|`` windows of stacks (window offsets count rows, so across
  gaps), or the next ``|ref_begin|`` days (time spans), with one day of
  margin. Their dt/t and dv/v follow. To redo a longer range by hand:
  ``msnoise reset mwcs_1 -a -d -r "day>='2024-03-01'"`` (or the
  stretching/WCT step).
- Every row of the stack must be in the dt/t files, NaN when nothing was
  measured: the reconstruction counts rows. The dv/v steps write them all.
- Long series: anchor on a quiet period, and compare pairs with the same
  anchor (without an anchor period, the network statistics use the period
  common to all pairs).
- The λ of ``dvv_reconstruct_smooth`` is per row: the same value smooths
  over a shorter time with hourly than with daily steps. Slow changes (seasonal, multi-year) are better measured with a
  fixed reference; a rolling reference follows waveform changes that are not
  dv/v (source, instrument) and gives sharper relative measurements.

Outputs
~~~~~~~

With a rolling reference and ``dvv_reconstruct=Y`` (default) or
``deconvolve``, the network statistics are computed on the reconstructed
pair series. The per-pair file keeps the measurements as well
(``dvv_relative``, ``err_relative``), and both files carry the attribute
``dvv_reference`` (``fixed (…)``, ``rolling (…), reconstructed``, …). With
``dvv_reconstruct=N`` the files hold the relative measurements.

Parameters: :confval:`mwcs_dtt_dvv.dvv_reconstruct`, :confval:`mwcs_dtt_dvv.dvv_reconstruct_smooth`,
:confval:`mwcs_dtt_dvv.dvv_reconstruct_anchor`,
:confval:`mwcs_dtt_dvv.dvv_reconstruct_robust` (same in ``stretching_dvv`` and
``wavelet_dtt_dvv``).

.. seealso::

   The notebook *Rolling references* (Example Notebooks): the three scenarios,
   noise and smoothing, deconvolution, and the waveform-level check.

Functions
---------

- :func:`reconstruct`: the inversion used by the ``*_dvv`` steps.
- :func:`recursive`: the exact noise-free inverse.
- :func:`rolling_ref_operator`, :func:`moving_stack_operator`: the operators.
'''
