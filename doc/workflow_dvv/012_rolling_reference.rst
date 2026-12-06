.. include:: ../configs.hrst

.. _rolling_reference:

Rolling references: from relative measurements to dv/v
------------------------------------------------------

The reference stack can be fixed (``refstack.ref_begin``/``ref_end`` are
dates) or rolling (negative integers, e.g. ``-10``/``-6``). The two do not
measure the same thing.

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

Inversion
~~~~~~~~~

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

Errors are the measurement errors propagated through the inverse,
:math:`\mathrm{diag}(\mathbf G\mathbf A^T\mathbf W\mathbf A\mathbf G)^{1/2}`,
:math:`\mathbf G` the regularised inverse. They grow away from the anchor
like a random walk: the slow part of the series is only constrained through
differences. A reference further back (``-10``/``-6`` rather than
``-5``/``-1``) compares stacks further apart and drifts less; the previous
window (``-1``/``-1``) drifts most.

Removing the moving stack
~~~~~~~~~~~~~~~~~~~~~~~~~

``dvv_reconstruct=deconvolve`` solves for the dv/v of each step window,
:math:`\mathbf H = (\mathbf I - \mathbf K_{ref})\,\mathbf K_R`. The boxcar
:math:`\mathbf K_R` has spectral zeros at periods :math:`R/k`, so this
relies on the regularisation: sharp changes are recovered better than by the
moving stack, but rounded. With a fixed reference nothing is reconstructed.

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
- Long series: anchor on a quiet period, and compare pairs with the same
  anchor. Slow changes (seasonal, multi-year) are better measured with a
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

Parameters: |mwcs_dtt_dvv.dvv_reconstruct|, |mwcs_dtt_dvv.dvv_reconstruct_smooth|,
|mwcs_dtt_dvv.dvv_reconstruct_anchor| (same in ``stretching_dvv`` and
``wavelet_dtt_dvv``).

.. seealso::

   The notebook *Rolling references* (Example Notebooks): the three scenarios,
   noise and smoothing, deconvolution, and the waveform-level check.
