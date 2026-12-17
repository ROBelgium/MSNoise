"""Tracking a peak of a time × axis table.

H/V against frequency, power against azimuth, a spectrum against period…

:func:`track_peak` finds, at each time, the local maxima of the curve inside a
*band* of the axis and picks one per time so that the track is continuous: a
Viterbi path that maximises the sum of the peak contrasts minus a penalty on
the steps, ``penalty·(d/max_jump)²`` (``2·penalty`` beyond *max_jump*, flagged
``jump``). Without *max_jump*, the highest local maximum at each time.

Distances on the axis are linear, in octaves (``log=True``, frequencies), or
wrapped (``period``: azimuths 360°, axes 180°; the band may cross 0, e.g.
``(330, 30)``). The peak position and amplitude are refined by a parabola
through the maximum and its two neighbours (on ln amplitude for positive
curves). Smooth or test the track with :mod:`msnoise.core.tsa` (positions on a
linear axis) or :mod:`msnoise.core.tsa_circular` (angles:
:func:`~msnoise.core.tsa_circular.circ_rolling`,
:func:`~msnoise.core.tsa_circular.unwrap`); the mean of 330° and 30° is 0°.
"""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd

__all__ = ["local_maxima", "track_peak"]

_BLOCK = 4096           # rows per block in track_peak


def _table(data, dim):
    """Split *data* into (times, axis, 2-D values).

    From a DataArray (time first, *dim*) or a DataFrame (index times, columns
    axis).
    """
    if isinstance(data, pd.DataFrame):
        return pd.DatetimeIndex(data.index), np.asarray(data.columns, float), data.to_numpy(float)
    if dim is None:
        dim = data.dims[-1]
    other = [d for d in data.dims if d != dim]
    if len(other) != 1:
        raise ValueError(f"track_peak needs 2-D data (time, {dim}), got dims {data.dims}")
    da = data.transpose(other[0], dim)
    return (pd.DatetimeIndex(da[other[0]].values), np.asarray(da[dim].values, float),
            np.asarray(da.values, float))


def _in_band(x, band, period):
    lo, hi = band
    if period:
        if hi - lo >= period:
            return np.ones(len(x), bool)
        x, lo, hi = x % period, lo % period, hi % period
        return (x >= lo) & (x <= hi) if lo <= hi else (x >= lo) | (x <= hi)
    return (x >= lo) & (x <= hi)


def _coord(x, log):
    if log:
        if np.any(x <= 0):
            raise ValueError("log=True needs an axis > 0")
        return np.log2(x)
    return x


def _dist(a, b, period):
    d = np.subtract.outer(a, b)
    return np.abs((d + period / 2) % period - period / 2) if period else np.abs(d)


def _vertex(u, v):
    """Vertex of the parabolas through 3 points each: *u*, *v* ``(m, 3)``, *u* not evenly spaced.

    Returns ``(uc, vc)``: the middle point where the parabola is not concave;
    the vertex is kept between the outer points.
    """
    u0, u1, u2 = u.T
    v0, v1, v2 = v.T
    with np.errstate(divide="ignore", invalid="ignore"):
        den = (u0 - u1) * (u0 - u2) * (u1 - u2)
        a = (u2 * (v1 - v0) + u1 * (v0 - v2) + u0 * (v2 - v1)) / den
        b = (u2 ** 2 * (v0 - v1) + u1 ** 2 * (v2 - v0) + u0 ** 2 * (v1 - v2)) / den
        c = v1 - a * u1 ** 2 - b * u1
        uc = np.clip(-b / (2 * a), np.minimum(u0, u2), np.maximum(u0, u2))
        vc = a * uc ** 2 + b * uc + c
    concave = a < 0
    return np.where(concave, uc, u1), np.where(concave, vc, v1)


def _maxima(A, x, inb, period, log):
    """Local maxima of every row of *A* (rows × axis) where *inb*.

    ``(rows, idx, positions, amplitudes)``, flat arrays in row order.
    """
    A = np.asarray(A, float)
    n = A.shape[1]
    if period and n > 1:      # wrap only an axis that covers the whole period
        step = np.median(np.diff(x))
        if not np.isclose((x[-1] - x[0] + step) % period, 0, atol=0.01 * period) and \
                not np.isclose(x[-1] - x[0] + step, period, rtol=0.01):
            period = None
    if period:
        prev, nxt = np.roll(A, 1, axis=1), np.roll(A, -1, axis=1)
    else:
        pad = np.full((len(A), 1), np.nan)
        prev, nxt = np.hstack([pad, A[:, :-1]]), np.hstack([A[:, 1:], pad])
    with np.errstate(invalid="ignore"):
        is_max = (A >= prev) & (A > nxt) & inb[None, :]
    is_max &= np.isfinite(A) & np.isfinite(prev) & np.isfinite(nxt)
    rows, idx = np.nonzero(is_max)
    u = _coord(x, log)
    j = np.stack([(idx - 1) % n, idx, (idx + 1) % n], axis=1)       # (m, 3) neighbours
    uu = u[j]
    if period:                                                       # unwrap around the max
        uu = u[idx][:, None] + ((uu - u[idx][:, None] + period / 2) % period - period / 2)
    vv = A[rows[:, None], j]
    finite = np.where(np.isfinite(A), A, np.inf)
    positive = (finite.min(axis=1) > 0)[rows]                        # log fit on > 0 curves
    with np.errstate(divide="ignore", invalid="ignore"):
        vv = np.where(positive[:, None], np.log(vv), vv)
    uc, vc = _vertex(uu, vv)
    # flat tops of ≥ 3 samples: the centre of the plateau (the parabola through
    # its last sample and two neighbours is half a sample off); 2-sample ties
    # are already centred by the parabola
    for m in np.flatnonzero(vv[:, 0] == vv[:, 1]):
        r, k = rows[m], idx[m]
        run = 0
        while run < n - 1:
            j = k - run - 1
            if j < 0 and not period:
                break
            if A[r, j % n] != A[r, k]:
                break
            run += 1
        if run >= 2:
            uc[m], vc[m] = uu[m, 1] - run / 2 * (uu[m, 1] - uu[m, 0]), vv[m, 1]
    if period:
        uc = uc % period
    pos = 2 ** uc if log else uc
    amp = np.where(positive, np.exp(vc), vc)
    return rows, idx, pos, amp


def local_maxima(y, x, band=None, period=None, log=False):
    """Local maxima of the curve *y*(*x*) inside *band* (all the axis if None).

    ``(positions, amplitudes, indices)``, refined by a parabola through the
    maximum and its two neighbours (on ln *y* for positive curves; in log2 *x*
    if *log*). A maximum needs a lower neighbour on each side (the axis wraps
    if *period*); NaN samples are never maxima.
    """
    x = np.asarray(x, float)
    inb = np.ones(len(x), bool) if band is None else _in_band(x, band, period)
    _, idx, pos, amp = _maxima(np.atleast_2d(y), x, inb, period, log)
    return pos, amp, idx


def _contrast(A, inb, rows, amp):
    """Contrast of each maximum against its row.

    ln(amp / median) for positive curves, else (amp − median) / (1.4826 MAD).
    """
    B = np.where(inb[None, :] & np.isfinite(A), A, np.nan)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)               # all-NaN rows
        med = np.nanmedian(B, axis=1)
        mad = 1.4826 * np.nanmedian(np.abs(B - med[:, None]), axis=1)
        positive = np.nanmin(np.where(np.isnan(B), np.inf, B), axis=1) > 0
    m, s, pz = med[rows], mad[rows], positive[rows] & (amp > 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(pz, np.log(amp / m), (amp - m) / np.where(s > 0, s, 1.0))


def track_peak(data, band, dim=None, period=None, log=False, max_jump=None, penalty=1.0):
    """Track a peak of *data* (time × axis) inside *band* = ``(lo, hi)``.

    Circular axes: the band may cross 0, ``(0, 360)`` is the whole circle.

    :param data: DataArray (time, *dim*), e.g. from
        :meth:`~msnoise.results.MSNoiseResult.get_hvsr`, or DataFrame
        (index times, columns axis values).
    :param dim: axis dimension of a DataArray (default: the last).
    :param period: axis period (360: azimuths, 180: axes) or None (linear).
    :param log: distances in octaves (frequency axis > 0).
    :param max_jump: step scale and limit (axis units, octaves if *log*);
        None: the highest local maximum at each time, no continuity.
    :param penalty: weight of the step cost against the contrast (nats for
        positive curves: ``penalty=1`` trades a step of *max_jump* for a peak
        e (2.7) times more prominent). Beyond *max_jump* the cost is constant
        (2 × *penalty*, so real jumps can be followed): a persistently
        stronger peak further away can capture the track (31 % of the days in
        a synthetic test with ``penalty=1``, 7 % with 3, 3 % with 10; the
        ``jump`` column marks the switches). Raise *penalty* when a stronger
        neighbour is present.

    Example: ``track_peak(r.get_hvsr("OV.CRPO.--"), (1.7, 2.4), log=True,
    max_jump=0.05)``.

    :returns: DataFrame indexed by time: ``peak`` (position), ``amp``
        (amplitude), ``contrast`` (ln(amp / band median), or amp − band
        median in robust standard deviations for curves with values ≤ 0),
        ``jump`` (step > *max_jump*), ``n_maxima`` (local maxima in band).
        Times without a maximum in band: NaN.
    """
    times, x, A = _table(data, dim)
    lo, hi = band
    if not period and lo >= hi:
        raise ValueError(f"band must be (lo, hi) with lo < hi, got {band}")
    if max_jump is not None and not max_jump > 0:
        raise ValueError("max_jump must be > 0")
    inb = _in_band(x, band, period)
    if not inb.any():
        raise ValueError(f"band {band} contains no axis value ({x.min():g}–{x.max():g})")
    cand = []
    for start in range(0, len(A), _BLOCK):          # blocks of rows: bounded memory
        blk = np.asarray(A[start:start + _BLOCK], float)
        rows, _, pos, amp = _maxima(blk, x, inb, period, log)
        con = _contrast(blk, inb, rows, amp)
        cuts = np.searchsorted(rows, np.arange(1, len(blk)))       # rows are sorted
        for p_, a_, c_ in zip(np.split(pos, cuts), np.split(amp, cuts), np.split(con, cuts)):
            cand.append((p_, a_, c_) if len(p_) else None)

    n = len(times)
    pick = np.full(n, -1)
    jump = np.zeros(n, bool)
    valid = [i for i in range(n) if cand[i] is not None]
    if max_jump is None or not valid:
        for i in valid:
            pick[i] = int(np.argmax(cand[i][2]))
    else:
        score = cand[valid[0]][2].astype(float)
        back = {}
        for a, b in zip(valid[:-1], valid[1:]):
            pa, pb = cand[a][0], cand[b][0]
            d = _dist(_coord(pb, log), _coord(pa, log), period) / max_jump
            cost = penalty * np.where(d <= 1, d ** 2, 2.0)
            tot = score[None, :] - cost
            back[b] = np.argmax(tot, axis=1)
            score = tot[np.arange(len(pb)), back[b]] + cand[b][2]
        k = int(np.argmax(score))
        pick[valid[-1]] = k
        for j in range(len(valid) - 1, 0, -1):
            b, a = valid[j], valid[j - 1]
            pick[a] = back[b][pick[b]]
            d = _dist(_coord(cand[b][0][pick[b]], log), _coord(cand[a][0][pick[a]], log),
                      period)
            jump[b] = d > max_jump
    peak = np.full(n, np.nan)
    amp_out = np.full(n, np.nan)
    con_out = np.full(n, np.nan)
    n_max = np.zeros(n, int)
    for i in valid:                    # plain arrays: filling a DataFrame row by row is slow
        p_i, a_i, c_i = cand[i]
        peak[i], amp_out[i], con_out[i] = p_i[pick[i]], a_i[pick[i]], c_i[pick[i]]
        n_max[i] = len(p_i)
    out = pd.DataFrame({"peak": peak, "amp": amp_out, "contrast": con_out, "jump": jump,
                        "n_maxima": n_max}, index=times)
    out.index.name = "times"
    return out
