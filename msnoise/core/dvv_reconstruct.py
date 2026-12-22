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


def _overlap_operator(row_times, step, mov_stack):
    """``K`` with ``K K^T`` = noise correlation of the stacks (shared windows).

    Row = stack, columns = step windows, unit norm. Stacks that do not overlap
    (or *mov_stack* unknown): identity.
    """
    import scipy.sparse as sp
    n = len(row_times)
    n_back = 1
    if mov_stack is not None:
        n_back = max(1, int(round(pd.to_timedelta(mov_stack[0]).value
                                  / step.astype("timedelta64[ns]").astype(np.int64))))
    if n_back == 1:
        return sp.identity(n, format="csr")
    grid = np.arange(row_times[0] - step * (n_back - 1), row_times[-1] + step, step)
    K = moving_stack_operator(row_times, grid, mov_stack[0], dense=False)
    norm = np.sqrt(np.asarray(K.power(2).sum(axis=1)).ravel())
    return sp.diags(1 / np.where(norm > 0, norm, 1.0)) @ K


def _noise_product(coeff, cur, ref):
    """Share of the variance of a measurement due to noise times noise.

    Signal power 1, noise power a in a stack; in units of a, the reference has
    v and shares r with the stack. The delay error has a part linear in the
    noises, a (1 + v - 2 r), and one from their product, a² (v - r²). The
    linear part comes back in later measurements and cancels; the product does
    not, and adds up along the series. The correlation coefficient gives a:
    ``1/coeff² = (1 + a) (1 + a v) / (1 + a r)²``.

    :param cur, ref: sparse matrices, noise of the stack and of the reference of
        each measurement (rows) in the step windows (columns).
    :returns: ``(share, factor)``; factor: sum of the correlations of the
        product with those of the other measurements (1 if no overlap).
    """
    v = np.asarray(ref.power(2).sum(axis=1)).ravel()
    r = np.asarray(cur.multiply(ref).sum(axis=1)).ravel()
    q = 1.0 / np.clip(coeff, 0.05, 1.0) ** 2 - 1.0
    A, B = v - r ** 2 * (1 + q), 1 + v - 2 * r * (1 + q)
    with np.errstate(divide="ignore", invalid="ignore"):
        a = 2 * q / (B + np.sqrt(np.maximum(B ** 2 + 4 * A * q, 0.0)))
        product = a ** 2 * np.maximum(v - r ** 2, 0.0)
        share = product / (product + a * (1 + v - 2 * r))
    cov = (cur @ cur.T).multiply(ref @ ref.T) - (cur @ ref.T).multiply(ref @ cur.T)
    factor = np.asarray(cov.sum(axis=1)).ravel() / np.maximum(cov.diagonal(), 1e-12)
    ok = np.isfinite(share) & (a > 0)
    return np.where(ok, share, 0.0), np.maximum(np.median(factor), 0.0)


def _mad(v):
    return 1.4826 * np.median(np.abs(v - np.median(v))) if len(v) else 0.0


def _change_shapes(n):
    """Second differences, from row q - 2 on, that see a change at row q.

    ``step`` and ``pulse``: a change of the stacks themselves. ``ramp`` and
    ``box``: a step and a one-row change of dv/v, through stacks of *n* rows.
    """
    shape = {"step": np.array([1.0, -1.0]), "pulse": np.array([1.0, -2.0, 1.0])}
    if n > 1:
        ramp, box = np.zeros(n + 1), np.zeros(n + 2)
        ramp[[0, n]] = 1.0, -1.0
        np.add.at(box, [0, 1, n, n + 1], [1.0, -1.0, -1.0, 1.0])
        shape.update(ramp=ramp, box=box)
    return shape


def _read_anomalies(A, d, w, D, lam, links, rough, rows, k, outs=True, n_stack=1):
    """Bad measurements, real steps and real one-row changes of a reconstruction.

    The least squares minimise ``|W^1/2 (d - A x)|^2 + lam |D x|^2``: the misfit
    and the roughness. A large residual has three readings, each one more
    unknown of the same least squares:

    - ``out``: measurement *i* is wrong by any amount;
    - ``step``: dv/v changes by any amount from row *q* on;
    - ``pulse``: dv/v differs at row *q* only (a longer transient: two steps);
    - ``ramp``, ``box``: the same two through a moving stack of *n_stack* rows.

    A reading is worth ``k^2`` of the cost, a bad measurement twice that: the data
    are kept unless the other measurements contradict them. The best one, or pair
    of the same kind, around the largest residual is added until none is
    worth it. This is done twice, with all the readings and with ``out`` alone
    (one bad measurement disturbs the reading of the next); the lower total wins.

    For this choice *lam* is scaled so that the roughness has a spread of 1, as
    the misfit has: a weak penalty would let x follow any bad measurement.

    :param links: rows that tie the two sides of a gap.
    :param rough: spread of ``D x`` that the stated errors give (lower bound).
    :param rows: unknown at the date of each measurement.
    :param outs: look for bad measurements. Where more than a quarter of 20 rows
        hold an anomaly they cannot be told from real changes: kept there.
    :param n_stack: length of the moving stack, in rows.
    :returns: ``(outliers, changes)``: measurements, ``(kind, row)``.
    """
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla
    nd, nu = A.shape
    nD = D.shape[0]
    y = np.r_[np.sqrt(w) * d, np.zeros(nD + links.shape[0])]
    WA = sp.diags(np.sqrt(w)) @ A

    def solver(lam):
        # first unknown fixed to 0: a constant is not seen
        G = sp.vstack([WA, np.sqrt(lam) * D, links]).tocsc()[:, 1:]
        lu = spla.splu((G.T @ G).tocsc())
        return lambda v: v - G @ lu.solve(G.T @ v)
    try:
        s = max(_mad(solver(lam)(y)[nd:nd + nD]), np.sqrt(lam) * rough)
        residual = solver(lam / s ** 2)
    except RuntimeError:                            # singular
        return [], []
    r_all = residual(y)
    meas_of = {int(q): i for i, q in enumerate(rows)}
    shape = _change_shapes(n_stack)
    columns = {}

    def column(kind, q):
        """What the least squares leave of the column of a reading."""
        if (kind, q) not in columns:
            if len(columns) > 300:                  # memory: 2 n values each
                columns.clear()
            c = np.zeros(len(y))
            if kind == "out":
                c[meas_of[q]] = 1.0
            else:
                j = q - 2 + np.arange(len(shape[kind]))
                ok = (j >= 0) & (j < nD)
                c[nd + j[ok]] = shape[kind][ok]
            c = residual(c)
            columns[kind, q] = c / max(np.linalg.norm(c), 1e-9)
        return columns[kind, q]

    def best(names, off, r, need):
        """``(gain, names)`` of the best reading or pair: gain in cost, less its price.

        *off*: takes off the part that the readings found so far explain."""
        V = off(np.array([column(*a) for a in names]).T)
        out = np.array([a[0] == "out" for a in names])
        price = need * (1.0 + out)
        g, C = V.T @ r, V.T @ V
        v2 = np.diag(C)
        ok = v2 > 1e-6                              # else: already explained
        v2 = np.where(ok, v2, 1.0)
        one = np.where(ok, g ** 2 / v2, 0.0) - price
        det = np.outer(v2, v2) - C ** 2             # 2 x 2 normal equations
        ok2 = np.outer(ok, ok) & (det > 1e-6 * np.outer(v2, v2)) & (out[:, None] == out)
        two = np.outer(g ** 2, v2) + np.outer(v2, g ** 2) - 2 * np.outer(g, g) * C
        two = np.where(ok2, two / np.where(ok2, det, 1.0) - np.add.outer(price, price), -np.inf)
        i, (a, b) = int(np.argmax(one)), np.unravel_index(np.argmax(two), two.shape)
        return (one[i], [names[i]]) if one[i] >= two[a, b] else (two[a, b], [names[a], names[b]])

    def around(q0, kinds, found):
        # a ramp or a box starts up to a stack before the kink that shows it
        before = {"ramp": n_stack + 4, "box": n_stack + 4}
        return [(kind, q) for kind in kinds
                for q in range(max(1, q0 - before.get(kind, 5)), min(nu, q0 + 6))
                if (kind, q) not in found and (kind != "out" or q in meas_of)]

    def explain(kinds):
        found, r, tried = [], r_all, set()
        X = np.zeros((len(y), 8), order="F")        # orthonormal, what is found so far

        def off(v):
            Xn = X[:, :len(found)]
            return v - Xn @ (Xn.T @ v)
        while len(found) < max(1, nd // 5):
            z, u = r[:nd], r[nd:nd + nD]
            need = (k * max(1.0, _mad(z), _mad(u))) ** 2       # never below the stated errors
            local = np.zeros(nu)
            np.add.at(local, rows, z ** 2)
            local[1:-1] += u ** 2
            for q in tried:
                local[max(0, q - 1):q + 2] = 0.0
            q0 = int(np.argmax(local))
            if local[q0] < need / 10:
                break
            names = around(q0, kinds, found)
            gain, new = best(names, off, r, need) if names else (0.0, [])
            if gain <= 0:
                tried.add(q0)
                continue
            for a in new:
                v = off(off(column(*a)))
                v = v / np.linalg.norm(v)
                if len(found) == X.shape[1]:
                    X = np.concatenate([X, np.zeros_like(X)], axis=1)
                X[:, len(found)] = v
                found.append(a)
                r = r - v * (v @ r)
        return found, r @ r, need
    runs = [explain(tuple(shape) + (("out",) if outs else ()))]
    if outs and runs[0][0]:
        runs.append(explain(("out",)))
    need = min(run[2] for run in runs)
    found = min(runs, key=lambda run: run[1] + need * sum(1 + (a[0] == "out") for a in run[0]))[0]
    at = np.array([q for _, q in found])
    found = [a for a in found if a[0] != "out" or np.sum(np.abs(at - a[1]) <= 10) <= 5]
    # each bad measurement again, now that the other anomalies are known
    for a in [a for a in found if a[0] == "out"]:
        others = [b for b in found if b != a]
        X = np.linalg.qr(np.array([column(*b) for b in others]).T)[0] if others \
            else np.zeros((len(y), 0))

        def off(v):
            return v - X @ (X.T @ v)
        r = off(r_all)
        gain, new = best(around(a[1], tuple(shape), others), off, r, need)
        if gain >= best([a], off, r, need)[0]:
            found = others + new
    return (sorted(meas_of[q] for kind, q in found if kind == "out"),
            sorted((a for a in found if a[0] != "out"), key=lambda a: a[1]))


def reconstruct(times, m, err, ref_begin, ref_end, smooth=0.01,
                anchor=None, mov_stack=None, deconvolve=False, robust=True,
                outlier_k=3.0, coeff=None):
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
    :param robust: Leave out single bad measurements (a cycle skip, a bad
        window), which shift every later value. Each anomaly is read as a bad
        measurement, a real step or a real short change of dv/v, and a measurement
        is left out only when the others contradict it (:func:`_read_anomalies`).
    :param outlier_k: evidence needed, in robust standard deviations.
    :param coeff: correlation coefficient of each measurement (stretching),
        for the part of the errors that belongs to one measurement alone
        (:func:`_noise_product`); ``None``: that part is left out.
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
    L = sp.csr_matrix((0, nu))
    if links and not deconvolve:
        # across a gap that breaks the chain of references, assume no change
        # since the last row before it, with the median measurement error:
        # without it the levels are set by the curvature penalty alone, which
        # extrapolates slopes across the gap
        li = np.array(links)
        L = sp.csr_matrix((np.r_[np.ones(len(li)), -np.ones(len(li))],
                           (np.r_[np.arange(len(li)), np.arange(len(li))],
                            np.r_[li[:, 0], li[:, 1]])), shape=(len(li), nu))

    # noise lives in the stacks: a stack enters its own measurement and the
    # references of later ones, so the measurements are not independent.
    # S: standard deviations of the stacks, K K^T: correlation of overlapping ones
    if deconvolve:
        K = sp.identity(nu, format="csr")           # unknowns: independent steps
    else:
        K = _overlap_operator(row_times, step, mov_stack)
    noise = (A @ K).power(2).sum(axis=1)            # variance of m for unit stacks
    alone = np.zeros(len(rows))                     # variance share of one measurement
    if coeff is not None and not deconvolve:
        own = sp.csr_matrix((np.ones(len(rows)), (np.arange(len(rows)), rows)), shape=A.shape)
        c = np.asarray(coeff, dtype=float)[mi]
        alone, factor = _noise_product(np.where(np.isfinite(c), c, 1.0),
                                       (own @ K).tocsr(), ((own - A) @ K).tocsr())
    sd = e * np.sqrt((1 - alone) / np.maximum(np.asarray(noise).ravel(), 1e-12))
    sig = np.full(nu, np.median(sd))
    if not deconvolve:
        sig[rows] = sd
    SK = sp.diags(sig) @ K

    pen = np.full(D.shape[0], smooth * wbar)
    if robust and len(d) > 5 and nu > 4:
        rough = np.sqrt(np.median(np.asarray((D @ SK).power(2).sum(axis=1))))
        unk = rows + nu - len(row_times)
        # a reference inside the stack contradicts nothing: no bad measurement
        n_stack = 1
        if mov_stack is not None and not deconvolve:
            n_stack = max(1, int(round(pd.to_timedelta(mov_stack[0]) / pd.to_timedelta(step))))
        out, changes = _read_anomalies(A, d, w, D, smooth * wbar, np.sqrt(wbar) * L,
                                       rough, unk, outlier_k, lead >= n_stack, n_stack)
        if out:
            logger.warning("dv/v reconstruction: %d of %d measurements left out, they "
                           "contradict the others: %s." % (
                               len(out), len(d),
                               ", ".join(str(times[mi[i]])[:16] for i in out[:20])))
        if changes:
            logger.info("dv/v reconstruction: sharp changes of dv/v kept, not smoothed: %s."
                        % ", ".join(str(unk_times[q])[:16] for _, q in changes[:20]))
        w[out] = 0.0
        for kind, q in changes:                     # almost no penalty there
            j = q - 2 + np.flatnonzero(_change_shapes(n_stack)[kind])
            pen[j[(j >= 0) & (j < len(pen))]] = 1e-3 * smooth * wbar
    DtD = D.T @ sp.diags(pen) @ D + wbar * (L.T @ L)
    M = (A.T @ sp.diags(w) @ A).tocsr()             # A^T W A
    N, rhs = M + DtD, A.T @ (w * d)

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
    # x_hat = N^-1 A^T W A (x + noise): cov = N^-1 M S R S M N^-1, R = K K^T
    B = M @ SK
    if alone.any():
        B = sp.hstack([B, A.T @ sp.diags(w * e * np.sqrt(alone * factor))])
    B = B.tocsc()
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
            Yc = np.zeros_like(Bc)
            for j in np.flatnonzero(np.any(Bc, axis=0)):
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
        var = np.sum((G @ B.toarray()) ** 2, axis=1)
    idx = np.searchsorted(unk_times, times)
    out, out_err = x[idx], np.sqrt(var[idx])
    # rows without a measurement were solved for (they are in the references
    # of later rows) but are not reported: no measurement, no value
    out[~ok] = np.nan
    out_err[~ok] = np.nan
    if no_err:
        out_err[:] = np.nan
    elif robust and (np.any(w == 0) or np.any(pen < smooth * wbar)):
        # what was left out may have tied a level to the others
        plain = reconstruct(times, m, err, ref_begin, ref_end, smooth, anchor, mov_stack,
                            deconvolve, False, outlier_k, coeff)
        if not np.nanmax(out_err) <= 3 * np.nanmax(plain[1]):
            logger.warning("dv/v reconstruction: too many anomalies to tell bad measurements "
                           "from real changes, all the data are kept.")
            return plain
    return out, out_err
