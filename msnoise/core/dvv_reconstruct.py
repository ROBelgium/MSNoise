"""dv/v measured against a rolling reference → dv/v time series.

With a rolling reference (``refstack.ref_begin``/``ref_end`` negative), the
reference of moving-stack row ``i`` is the mean of rows ``i+b … i+e``
(:func:`~msnoise.core.workflow.compute_rolling_ref`). For small changes the
stretch of a mean is the mean of the stretches, so each measurement is

.. math::

    m_i = x_i - \\frac{1}{|W_i|}\\sum_{k \\in W_i} x_k,
    \\qquad W_i = \\{\\max(0, i+b), \\dots, i+e\\}

with :math:`x_i` the dv/v of row ``i`` against a fixed reference. In matrix
form :math:`\\mathbf m = (\\mathbf I - \\mathbf K_{ref})\\,\\mathbf x`. The
operator has zero gain at zero frequency: a constant is invisible, slow
changes are damped, and a step is seen as a pulse lasting the length of the
reference window. Only for ``b = e = -1`` is it a first difference
(:math:`\\mathbf x = \\mathrm{cumsum}(\\mathbf m)`).

:func:`reconstruct` inverts it by weighted, regularised least squares

.. math::

    \\hat{\\mathbf x} = \\arg\\min_{\\mathbf x}
      \\|\\mathbf W^{1/2}(\\mathbf H\\mathbf x - \\mathbf m)\\|^2
      + \\lambda\\,\\bar w\\,\\|\\mathbf D_2\\mathbf x\\|^2
    \\quad\\text{s.t.}\\quad \\mathbf a^T\\mathbf x = 0

with :math:`\\mathbf W = \\mathrm{diag}(1/\\sigma_i^2)`,
:math:`\\bar w` the median weight (so :math:`\\lambda` is dimensionless),
:math:`\\mathbf D_2` the second difference and :math:`\\mathbf a` the anchor
(mean of the result over a period = 0). Errors are the propagated
measurement errors, :math:`\mathrm{diag}(\mathbf G\mathbf A^T\mathbf W
\mathbf A\mathbf G)^{1/2}` with :math:`\mathbf G` the regularised inverse
(they do not include the smoothing bias).

``deconvolve=True`` also removes the moving stack (window ``R``, step ``s``):
the unknowns are then the dv/v of each step window, and
:math:`\\mathbf H = (\\mathbf I - \\mathbf K_{ref})\\,\\mathbf K_R`, with
:math:`\\mathbf K_R` the mean of the step windows in each stack. This is
ill-posed (the boxcar has spectral zeros at periods ``R/k``) and relies on the
regularisation.
"""
import logging

import numpy as np
import pandas as pd

logger = logging.getLogger("msnoise.dvv_reconstruct")

__all__ = ["rolling_ref_operator", "moving_stack_operator", "reconstruct",
           "recursive", "n_rows_without_ref", "parse_anchor"]


def n_rows_without_ref(ref_end):
    """Number of leading rows with no rolling reference (never measured).

    :func:`~msnoise.core.workflow.compute_rolling_ref` gives row ``i`` no
    reference when ``i + ref_end < 0``; ``ref_end >= 0`` is read as ``-1``.
    """
    return max(1, -int(ref_end))


def rolling_ref_operator(n, ref_begin, ref_end):
    """Matrix ``I - K_ref`` of the rolling reference on ``n`` rows.

    Row ``i`` is ``e_i - mean(e_k, k = max(0, i+b) … i+e)``, the same
    partial windows at the start as
    :func:`~msnoise.core.workflow.compute_rolling_ref`. Rows without a
    reference are all zero.

    :returns: ``(H, has_ref)``: dense ``(n, n)`` array and boolean mask.
    """
    b, e = int(ref_begin), int(ref_end)
    if e >= 0:
        e = -1
    H = np.eye(n)
    has_ref = np.zeros(n, dtype=bool)
    for i in range(n):
        lo, hi = max(0, i + b), i + e + 1
        if hi <= lo:
            H[i, i] = 0.0
            continue
        H[i, lo:hi] -= 1.0 / (hi - lo)
        has_ref[i] = True
    return H, has_ref


def moving_stack_operator(row_times, grid_times, window):
    """Matrix ``K_R``: each row (label = end of its window) is the mean of
    the grid points (step windows, also end-labelled) with
    ``label - window < t <= label``.
    """
    rt = np.asarray(row_times, dtype="datetime64[ns]")
    gt = np.asarray(grid_times, dtype="datetime64[ns]")
    w = np.timedelta64(pd.to_timedelta(window).value, "ns")
    K = np.zeros((len(rt), len(gt)))
    for i, L in enumerate(rt):
        sel = (gt > L - w) & (gt <= L)
        if sel.any():
            K[i, sel] = 1.0 / sel.sum()
    return K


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
    """``""`` → ``None``; ``"YYYY-MM-DD,YYYY-MM-DD"`` → two datetime64."""
    v = str(value or "").strip()
    if not v or v.upper() in ("N", "NONE"):
        return None
    parts = [p.strip() for p in v.split(",")]
    if len(parts) != 2:
        raise ValueError(f"dvv_reconstruct_anchor must be 'YYYY-MM-DD,YYYY-MM-DD', "
                         f"got {value!r}")
    return tuple(np.datetime64(pd.Timestamp(p), "ns") for p in parts)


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
    :param ref_begin, ref_end: Rolling reference offsets (rows).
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

    # rows of the stack: leading rows without a reference are not in the files
    lead = n_rows_without_ref(ref_end)
    step = _step(times, mov_stack)
    row_times = np.concatenate([times[0] - step * np.arange(lead, 0, -1), times])
    Hr, has_ref = rolling_ref_operator(lead + n, ref_begin, ref_end)

    if deconvolve:
        if mov_stack is None:
            raise ValueError("deconvolve needs mov_stack")
        window = np.timedelta64(pd.to_timedelta(mov_stack[0]).value, "ns")
        n_back = int(np.ceil(window / step))
        grid = np.arange(row_times[0] - step * (n_back - 1), row_times[-1] + step, step)
        H = Hr @ moving_stack_operator(row_times, grid, mov_stack[0])
        unk_times = grid
    else:
        H = Hr
        unk_times = row_times

    rows = lead + np.flatnonzero(ok)
    rows = rows[has_ref[rows]]
    if len(rows) < 2:
        return nan, nan.copy()
    A = H[rows]
    d = m[rows - lead]
    e = err[rows - lead]
    good_e = np.isfinite(e) & (e > 0)
    med = np.median(e[good_e]) if good_e.any() else 1.0
    e = np.where(good_e, np.maximum(e, 0.1 * med), med)
    w = 1.0 / e**2
    wbar = 1.0 / med**2

    nu = A.shape[1]
    D = np.diff(np.eye(nu), 2, axis=0)
    N = A.T @ (w[:, None] * A) + smooth * wbar * (D.T @ D)
    rhs = A.T @ (w * d)

    # anchor: mean over the anchor period (or the measured rows) = 0
    if anchor is not None:
        sel = (unk_times >= anchor[0]) & (unk_times <= anchor[1])
        if not sel.any():
            logger.info("dv/v reconstruction: no data in the anchor period "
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

    K = np.zeros((nu + 1, nu + 1))
    K[:nu, :nu] = N
    K[:nu, nu] = a
    K[nu, :nu] = a
    try:
        Kinv = np.linalg.inv(K)
    except np.linalg.LinAlgError:
        Kinv = np.linalg.pinv(K)
    G = Kinv[:nu, :nu]
    x = G @ rhs
    # noise propagation: x = G A^T W m → cov = G (A^T W A) G
    var = np.clip(np.einsum("ij,jk,ik->i", G, A.T @ (w[:, None] * A), G), 0, None)
    idx = np.searchsorted(unk_times, times)
    out, out_err = x[idx], np.sqrt(var[idx])
    # rows without a measurement were solved for (they are in the references
    # of later rows) but are not reported: no measurement, no value
    out[~ok] = np.nan
    out_err[~ok] = np.nan
    return out, out_err
