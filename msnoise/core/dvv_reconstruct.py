"""Reconstruct dv/v series from rolling-reference measurements (guide: :ref:`rolling_reference`)."""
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
    """Matrix ``K_R`` of a moving stack.

    Each row (label = end of its window) is the mean of the grid points (step
    windows, also end-labelled) with ``label - window < t <= label``.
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
    """Parse a reference anchor.

    ``""`` → ``None``; ``"YYYY-MM-DD,YYYY-MM-DD"`` → two datetime64, the end
    day included in full.
    """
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
                anchor=None, mov_stack=None, deconvolve=False, robust=True,
                huber_k=3.0):
    """dv/v series from measurements against a rolling reference.

    :param times: Row labels of the measured series (moving-stack rows in
        order; all rows of the stack after the first ``-ref_end``).
        Rows rejected by quality filtering are kept with ``m = NaN``.
    :param m: Measured dv/v (any unit), NaN = no measurement.
    :param err: Measurement errors (same unit); NaN/0 → median error.
    :param ref_begin, ref_end: Rolling reference offsets: integers (rows)
        or time spans (``"-5D"``…), as ``refstack.ref_begin``/``ref_end``.
    :param smooth: Regularisation λ > 0 (dimensionless, see module doc).
    :param anchor: ``None`` (mean of the result over the measured rows = 0)
        or ``(start, end)``: mean over that period = 0.
    :param mov_stack: ``(window, step)``; needed for *deconvolve*.
    :param deconvolve: Also remove the moving stack.
    :param robust: Down-weight measurements that disagree with the others
        (Huber weights, iteratively reweighted least squares). A cycle skip
        or a bad window then no longer shifts every later value, as it does
        in a plain least-squares (or cumulative) solution.
    :param huber_k: Huber threshold, in robust standard deviations of the
        normalised residuals ``(m - H x) / err``.
    :returns: ``(x, x_err)`` at *times*; NaN where *m* is NaN.
    """
    if not (np.isfinite(smooth) and smooth > 0):
        raise ValueError(f"dvv_reconstruct_smooth must be > 0 (got {smooth}): without "
                         "regularisation the system is singular whenever a row is "
                         "missing or the reference is a time span")
    times = np.asarray(times, dtype="datetime64[ns]")
    m = np.asarray(m, dtype=float)
    err = np.asarray(err, dtype=float)
    n = len(times)
    nan = np.full(n, np.nan)
    ok = np.isfinite(m)
    if ok.sum() < 2:
        return nan, nan.copy()

    from .workflow import parse_rolling_ref
    rows = str(ref_begin).strip().lstrip("-").replace(".", "", 1).isdigit()
    kind, b, e = parse_rolling_ref(
        ref_begin, "0D" if not rows and str(ref_end).strip() == "0" else ref_end)
    step = _step(times, mov_stack)
    links = []
    if kind == "rows":
        ref_begin, ref_end = b, e
        # windows: rows of the stack; the leading rows without a reference
        # are not in the files
        lead = n_rows_without_ref(ref_end)
        row_times = np.concatenate([times[0] - step * np.arange(lead, 0, -1), times])
        Hr, has_ref = rolling_ref_operator(lead + n, ref_begin, ref_end, dense=False)
        meas_rows = lead + np.arange(n)
        # a run of missing rows longer than the reference window leaves the
        # levels on either side unlinked (only the smoothing joins them)
        span = -int(ref_begin) if int(ref_begin) < 0 else 1
        okr = np.flatnonzero(ok)
        jumps = np.flatnonzero(np.diff(okr) > span)
        # (row after the gap, last row before it), in stack rows
        links = [(meas_rows[okr[k + 1]], meas_rows[okr[k]]) for k in jumps]
        n_cut = len(links)
        if n_cut:
            logger.warning("dv/v reconstruction: %d gap(s) of %d or more missing rows "
                           "(the rolling reference): the dv/v levels on either side "
                           "are not measured against each other." % (n_cut, span))
    else:
        # time spans: a regular grid of steps; the reference of a row is the
        # mean of the earlier rows present in its time window, as in
        # compute_rolling_ref (a gap holds no row, so it is not averaged)
        b = np.timedelta64(b.value, "ns")
        e = np.timedelta64(e.value, "ns")
        # earlier rows that no measurement shows: only those the first reference
        # needed (its window was partial, as in compute_rolling_ref)
        lead = max(1, int(np.ceil(-e / step)))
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
        pres = np.flatnonzero(present)
        links = []
        for i in np.flatnonzero(cut):
            k = np.searchsorted(pres, i) - 1
            if k >= 0:
                links.append((i, pres[k]))
        if cut.any():
            logger.warning("dv/v reconstruction: %d gap(s) longer than the rolling "
                           "reference (%s): the dv/v levels on either side are not "
                           "measured against each other." % (int(cut.sum()), ref_begin))

    if deconvolve:
        if mov_stack is None:
            raise ValueError("deconvolve needs mov_stack")
        logger.warning("dv/v reconstruction with deconvolve: the errors do not include "
                       "the smoothing bias of the regularisation (a sharp step comes back "
                       "smaller and spread out, with small errors).")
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
    DtD = smooth * wbar * (D.T @ D)
    if links and not deconvolve:
        # across a gap that breaks the chain of references, assume no change
        # since the last row before it, with the median measurement error:
        # without it the levels are set by the curvature penalty alone, which
        # extrapolates slopes across the gap
        li = np.array(links)
        L = sp.csr_matrix((np.r_[np.ones(len(li)), -np.ones(len(li))],
                           (np.r_[np.arange(len(li)), np.arange(len(li))],
                            np.r_[li[:, 0], li[:, 1]])), shape=(len(li), nu))
        DtD = DtD + wbar * (L.T @ L)

    def _normal(wt):
        M_ = (A.T @ sp.diags(wt) @ A).tocsr()   # A^T W A
        return M_, M_ + DtD, A.T @ (wt * d)

    M, N, rhs = _normal(w)
    if robust and len(d) > 5:
        # IRLS with Huber weights on (d - A x)/e. A x does not depend on the
        # constant (rows of A sum to zero), so x0 with x0[0] = 0 is enough.
        w0, hub = w.copy(), np.ones(len(d))
        for _ in range(20):
            try:
                x_it = np.r_[0.0, spla.spsolve(N[1:, 1:].tocsc(), np.asarray(rhs)[1:])]
            except Exception:
                break
            z = (d - A @ x_it) * np.sqrt(w0)
            # robust scale, never below the stated errors (noise-free data
            # would otherwise flag everything)
            scale = max(1.0, 1.4826 * np.median(np.abs(z - np.median(z))))
            if not np.isfinite(scale):
                break
            u = np.abs(z) / scale
            new = np.where(u <= huber_k, 1.0, huber_k / np.maximum(u, 1e-12))
            # gross outliers (cycle skips, > 3 k robust sigma) get no weight:
            # a Huber weight k/u still lets a 100-sigma step pull the series
            new[u > 3 * huber_k] = 0.0
            done = np.max(np.abs(new - hub)) < 1e-3
            hub = new
            M, N, rhs = _normal(w0 * hub)
            if done:
                break
        n_down = int(np.sum(hub < 0.5))
        if n_down:
            logger.info("dv/v reconstruction: %d of %d measurements down-weighted "
                        "(more than %.0f robust sigma from the others)."
                        % (n_down, len(d), 2 * huber_k))
        w = w0 * hub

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
            # one right-hand side per call: a 2-D one crashed the process
            # (uncatchable C++ exception) with scipy 1.17 on Windows
            Yc = np.empty_like(Bc)
            for j in range(Bc.shape[1]):
                Yc[:, j] = lu.solve(Bc[:, j])
            Y = np.vstack([np.zeros((1, Bc.shape[1])), Yc])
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
