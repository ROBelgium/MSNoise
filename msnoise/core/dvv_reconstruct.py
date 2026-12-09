r""".. _rolling_reference:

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

Errors are the measurement errors propagated through the inverse,
:math:`\mathrm{diag}(\mathbf G\mathbf A^T\mathbf W\mathbf A\mathbf G)^{1/2}`,
:math:`\mathbf G` the regularised inverse. They grow away from the anchor
like a random walk: the slow part of the series is only constrained through
differences. A reference further back (``-10``/``-6`` rather than
``-5``/``-1``) compares stacks further apart and drifts less; the previous
window (``-1``/``-1``) drifts most.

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
:confval:`mwcs_dtt_dvv.dvv_reconstruct_anchor` (same in ``stretching_dvv`` and
``wavelet_dtt_dvv``).

.. seealso::

   The notebook *Rolling references* (Example Notebooks): the three scenarios,
   noise and smoothing, deconvolution, and the waveform-level check.

Functions
---------

- :func:`reconstruct` — the inversion used by the ``*_dvv`` steps.
- :func:`recursive` — the exact noise-free inverse.
- :func:`rolling_ref_operator`, :func:`moving_stack_operator` — the operators.
"""
import logging

import numpy as np
import pandas as pd

logger = logging.getLogger("msnoise.dvv_reconstruct")

__all__ = ["rolling_ref_operator", "rolling_span_operator", "moving_stack_operator", "reconstruct",
           "recursive", "n_rows_without_ref", "parse_anchor"]


def n_rows_without_ref(ref_end):
    """Number of leading rows with no rolling reference (never measured).

    :func:`~msnoise.core.workflow.compute_rolling_ref` gives row ``i`` no
    reference when ``i + ref_end < 0``; ``ref_end >= 0`` is read as ``-1``.
    """
    return max(1, -int(ref_end))


def _rows_to_sparse(n_rows, n_cols, rows):
    """CSR matrix from ``rows = [(i, cols, vals), …]``."""
    import scipy.sparse as sp
    if not rows:
        return sp.csr_matrix((n_rows, n_cols))
    ii = np.concatenate([np.full(len(c), i) for i, c, _ in rows])
    jj = np.concatenate([c for _, c, _ in rows])
    vv = np.concatenate([v for _, _, v in rows])
    return sp.csr_matrix((vv, (ii, jj)), shape=(n_rows, n_cols))


def rolling_ref_operator(n, ref_begin, ref_end, dense=True):
    """Matrix ``I - K_ref`` of the rolling reference on ``n`` rows.

    Row ``i`` is ``e_i - mean(e_k, k = max(0, i+b) … i+e)``, the same
    partial windows at the start as
    :func:`~msnoise.core.workflow.compute_rolling_ref`. Rows without a
    reference are all zero.

    :param dense: return a dense array (default) or a sparse CSR matrix.
    :returns: ``(H, has_ref)``: ``(n, n)`` matrix and boolean mask.
    """
    b, e = int(ref_begin), int(ref_end)
    if e >= 0:
        e = -1
    rows = []
    has_ref = np.zeros(n, dtype=bool)
    for i in range(n):
        lo, hi = max(0, i + b), i + e + 1
        if hi <= lo:
            continue
        k = np.arange(lo, hi)
        rows.append((i, np.r_[i, k], np.r_[1.0, np.full(k.size, -1.0 / k.size)]))
        has_ref[i] = True
    H = _rows_to_sparse(n, n, rows)
    return (H.toarray() if dense else H), has_ref


def rolling_span_operator(row_times, present, ref_begin, ref_end, dense=True):
    """``I - K_ref`` for a rolling reference over time spans.

    Row ``i`` is ``e_i - mean(e_k)`` over the earlier rows ``k`` that are
    *present* (hold a stack) with ``t_i + ref_begin <= t_k <= t_i + ref_end``,
    as :func:`~msnoise.core.workflow.compute_rolling_ref` does on the stacks.

    :param row_times: regular ``datetime64`` grid.
    :param present: boolean mask, rows that hold a stack.
    :param ref_begin, ref_end: ``timedelta64`` offsets (negative).
    :param dense: return a dense array (default) or a sparse CSR matrix.
    :returns: ``(H, has_ref)``.
    """
    t = np.asarray(row_times, dtype="datetime64[ns]")
    n = len(t)
    rows = []
    has_ref = np.zeros(n, dtype=bool)
    lo = np.searchsorted(t, t + ref_begin, side="left")
    hi = np.searchsorted(t, t + ref_end, side="right")
    for i in range(n):
        k = np.arange(lo[i], min(hi[i], i))
        k = k[present[k]]
        if not len(k):
            continue
        rows.append((i, np.r_[i, k], np.r_[1.0, np.full(k.size, -1.0 / k.size)]))
        has_ref[i] = True
    H = _rows_to_sparse(n, n, rows)
    return (H.toarray() if dense else H), has_ref


def moving_stack_operator(row_times, grid_times, window, dense=True):
    """Matrix ``K_R``: each row (label = end of its window) is the mean of
    the grid points (step windows, also end-labelled) with
    ``label - window < t <= label``.
    """
    rt = np.asarray(row_times, dtype="datetime64[ns]")
    gt = np.asarray(grid_times, dtype="datetime64[ns]")
    w = np.timedelta64(pd.to_timedelta(window).value, "ns")
    lo = np.searchsorted(gt, rt - w, side="right")
    hi = np.searchsorted(gt, rt, side="right")
    rows = [(i, np.arange(lo[i], hi[i]), np.full(hi[i] - lo[i], 1.0 / (hi[i] - lo[i])))
            for i in range(len(rt)) if hi[i] > lo[i]]
    K = _rows_to_sparse(len(rt), len(gt), rows)
    return K.toarray() if dense else K


def recursive(m, ref_begin, ref_end):
    """Exact recursion ``x_i = m_i + mean(x_k, k in W_i)`` (no noise handling).

    ``I - K_ref`` is lower triangular with a unit diagonal, so a complete,
    noise-free series is inverted by forward substitution: each value is
    the measurement plus the mean of the previous values it was compared
    with. ``b = e = -1`` gives the cumulative sum. The leading rows without a
    reference are set to 0 (the unknown constant). Measurement noise is
    integrated like a random walk and a missing value breaks the chain: use
    :func:`reconstruct` on real data.

    :param m: Measurements of the rows that have a reference, in order (as
        written by the dv/v steps).
    :returns: ``x`` at the same rows.
    """
    m = np.asarray(m, dtype=float)
    lead = n_rows_without_ref(ref_end)
    H, has_ref = rolling_ref_operator(lead + len(m), ref_begin, ref_end)
    x = np.zeros(lead + len(m))
    for i in range(lead, lead + len(m)):
        x[i] = m[i - lead] - H[i, :i] @ x[:i]
    return x[lead:]


def parse_anchor(value):
    """``""`` → ``None``; ``"YYYY-MM-DD,YYYY-MM-DD"`` → two datetime64, the
    end day included in full."""
    v = str(value or "").strip()
    if not v or v.upper() in ("N", "NONE"):
        return None
    parts = [p.strip() for p in v.split(",")]
    if len(parts) != 2:
        raise ValueError(f"dvv_reconstruct_anchor must be 'YYYY-MM-DD,YYYY-MM-DD', "
                         f"got {value!r}")
    a0, a1 = (pd.Timestamp(p) for p in parts)
    if a1 == a1.normalize() and len(parts[1]) <= 10:
        # a date: the whole day (labels 06:00, 12:00… of sub-daily stacks)
        a1 = a1 + pd.Timedelta(days=1) - pd.Timedelta(1, "ns")
    return np.datetime64(a0, "ns"), np.datetime64(a1, "ns")


def _step(times, mov_stack):
    if mov_stack is not None:
        return np.timedelta64(pd.to_timedelta(mov_stack[1]).value, "ns")
    d = np.diff(times)
    return np.median(d) if len(d) else np.timedelta64(1, "D")


def reconstruct(times, m, err, ref_begin, ref_end, smooth=0.01,
                anchor=None, mov_stack=None, deconvolve=False):
    """dv/v series from measurements against a rolling reference.

    :param times: Row labels of the measured series (moving-stack rows in
        order; all rows of the stack after the first ``-ref_end``).
        Rows rejected by quality filtering are kept with ``m = NaN``.
    :param m: Measured dv/v (any unit), NaN = no measurement.
    :param err: Measurement errors (same unit); NaN/0 → median error.
    :param ref_begin, ref_end: Rolling reference offsets: integers (rows)
        or time spans (``"-5D"``…), as ``refstack.ref_begin``/``ref_end``.
    :param smooth: Regularisation λ (dimensionless, see module doc).
    :param anchor: ``None`` (mean of the result over the measured rows = 0)
        or ``(start, end)``: mean over that period = 0.
    :param mov_stack: ``(window, step)``; needed for *deconvolve*.
    :param deconvolve: Also remove the moving stack.
    :returns: ``(x, x_err)`` at *times*; NaN where *m* is NaN.
    """
    times = np.asarray(times, dtype="datetime64[ns]")
    m = np.asarray(m, dtype=float)
    err = np.asarray(err, dtype=float)
    n = len(times)
    nan = np.full(n, np.nan)
    ok = np.isfinite(m)
    if ok.sum() < 2:
        return nan, nan.copy()

    step = _step(times, mov_stack)
    if str(ref_begin).strip().lstrip("-").isdigit():
        # windows: rows of the stack; the leading rows without a reference
        # are not in the files
        lead = n_rows_without_ref(ref_end)
        row_times = np.concatenate([times[0] - step * np.arange(lead, 0, -1), times])
        Hr, has_ref = rolling_ref_operator(lead + n, ref_begin, ref_end, dense=False)
        meas_rows = lead + np.arange(n)
    else:
        # time spans: a regular grid of steps; the reference of a row is the
        # mean of the earlier rows present in its time window, as in
        # compute_rolling_ref (a gap holds no row, so it is not averaged)
        from .workflow import parse_rolling_ref
        _, b, e = parse_rolling_ref(ref_begin, "0D" if str(ref_end).strip() == "0" else ref_end)
        b = np.timedelta64(b.value, "ns")
        e = np.timedelta64(e.value, "ns")
        lead = int(np.ceil(-b / step))
        row_times = np.arange(times[0] - step * lead, times[-1] + step // 2, step)
        meas_rows = np.clip(np.searchsorted(row_times, times - step // 2), 0, len(row_times) - 1)
        present = np.zeros(len(row_times), dtype=bool)
        present[:lead] = True                  # before the first measured row
        present[meas_rows] = True
        Hr, has_ref = rolling_span_operator(row_times, present, b, e, dense=False)
        # a gap longer than |ref_begin| leaves rows whose reference is empty:
        # the series before and after are not compared, their offset is
        # set by the smoothing only
        cut = present & ~has_ref
        cut[:lead + 1] = False
        if cut.any():
            logger.warning("dv/v reconstruction: %d gap(s) longer than the rolling "
                           "reference (%s): the dv/v levels on either side are not "
                           "measured against each other." % (int(cut.sum()), ref_begin))

    if deconvolve:
        if mov_stack is None:
            raise ValueError("deconvolve needs mov_stack")
        window = np.timedelta64(pd.to_timedelta(mov_stack[0]).value, "ns")
        n_back = int(np.ceil(window / step))
        grid = np.arange(row_times[0] - step * (n_back - 1), row_times[-1] + step, step)
        H = (Hr @ moving_stack_operator(row_times, grid, mov_stack[0], dense=False)).tocsr()
        unk_times = grid
    else:
        H = Hr
        unk_times = row_times

    mi = np.flatnonzero(ok)
    mi = mi[has_ref[meas_rows[mi]]]
    rows = meas_rows[mi]
    if len(rows) < 2:
        return nan, nan.copy()
    A = H[rows]
    d = m[mi]
    e = err[mi]
    good_e = np.isfinite(e) & (e > 0)
    # no usable error at all: equal weights, and no error to report (the
    # 1.0 used before was an error in whatever unit dv/v was in)
    no_err = not good_e.any()
    med = np.median(e[good_e]) if good_e.any() else 1.0
    e = np.where(good_e, np.maximum(e, 0.1 * med), med)
    w = 1.0 / e**2
    wbar = 1.0 / med**2

    import scipy.sparse as sp
    import scipy.sparse.linalg as spla
    nu = A.shape[1]
    A = sp.csr_matrix(A)
    D = sp.diags([1.0, -2.0, 1.0], [0, 1, 2], shape=(max(nu - 2, 0), nu))
    M = (A.T @ sp.diags(w) @ A).tocsr()          # A^T W A
    N = M + smooth * wbar * (D.T @ D)
    rhs = A.T @ (w * d)

    # anchor: mean over the anchor period (or the measured rows) = 0
    if anchor is not None:
        sel = (unk_times >= anchor[0]) & (unk_times <= anchor[1])
        if not sel.any():
            logger.warning("dv/v reconstruction: no data in the anchor period "
                        "%s–%s; anchored on the whole series." % anchor)
    else:
        sel = None
    if sel is None or not sel.any():
        sel = np.zeros(nu, dtype=bool)
        meas_t = times[ok]
        sel[np.isin(unk_times, meas_t)] = True
        if not sel.any():
            sel[:] = True
    a = sel / sel.sum()

    # N is banded and singular along the constants only (a rolling
    # reference cannot see a constant): fix the first unknown to 0, solve
    # the banded system by sparse LU, then shift by the constant that puts
    # the anchor mean to 0, x = P x0 with P = I - 1 a^T. (The dense inverse
    # of the bordered system was O(n^3): 14 s for 2000 rows.)
    B = (A.T @ sp.diags(np.sqrt(w))).tocsc()    # A^T W^1/2: M = B B^T
    try:
        lu = spla.splu(N[1:, 1:].tocsc())
    except RuntimeError:
        lu = None
    if lu is not None:
        x0 = np.r_[0.0, lu.solve(np.asarray(rhs)[1:])]
        x = x0 - a @ x0
        # cov(x0) = Y Y^T with Y = N0^-1 B (first row 0); cov(x) = P C P^T:
        # var_i = C_ii - 2 (C a)_i + a^T C a, accumulated by blocks of columns
        diagC = np.zeros(nu)
        Ca = np.zeros(nu)
        for c0 in range(0, B.shape[1], 256):
            Bc = B[1:, c0:c0 + 256].toarray()
            Y = np.vstack([np.zeros((1, Bc.shape[1])), lu.solve(Bc)])
            diagC += np.sum(Y ** 2, axis=1)
            Ca += Y @ (Y.T @ a)
        var = np.clip(diagC - 2 * Ca + a @ Ca, 0, None)
    else:                                       # singular: dense fallback
        Kd = np.zeros((nu + 1, nu + 1))
        Kd[:nu, :nu] = N.toarray()
        Kd[:nu, nu] = a
        Kd[nu, :nu] = a
        G = np.linalg.pinv(Kd)[:nu, :nu]
        x = G @ np.asarray(rhs)
        var = np.clip(np.einsum("ij,jk,ik->i", G, M.toarray(), G), 0, None)
    idx = np.searchsorted(unk_times, times)
    out, out_err = x[idx], np.sqrt(var[idx])
    # rows without a measurement were solved for (they are in the references
    # of later rows) but are not reported: no measurement, no value
    out[~ok] = np.nan
    out_err[~ok] = np.nan
    if no_err:
        out_err[:] = np.nan
    return out, out_err
