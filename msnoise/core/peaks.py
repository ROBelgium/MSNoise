"""Tracking a peak of a time × axis table (H/V against frequency, power against
azimuth, a spectrum against period…).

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

import numpy as np
import pandas as pd

__all__ = ["local_maxima", "track_peak"]


def _table(data, dim):
    """(times, axis, 2-D values) of a DataArray (time first, *dim*) or a
    DataFrame (index times, columns axis)."""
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
    """Vertex of the parabola through 3 points (u, v), u not evenly spaced."""
    (u0, u1, u2), (v0, v1, v2) = u, v
    den = (u0 - u1) * (u0 - u2) * (u1 - u2)
    a = (u2 * (v1 - v0) + u1 * (v0 - v2) + u0 * (v2 - v1)) / den
    b = (u2 ** 2 * (v0 - v1) + u1 ** 2 * (v2 - v0) + u0 ** 2 * (v1 - v2)) / den
    if not a < 0:
        return u1, v1
    c = v1 - a * u1 ** 2 - b * u1
    uc = min(max(-b / (2 * a), min(u0, u2)), max(u0, u2))
    return uc, a * uc ** 2 + b * uc + c


def local_maxima(y, x, band=None, period=None, log=False):
    """Local maxima of the curve *y*(*x*) inside *band* (all the axis if None):
    ``(positions, amplitudes, indices)``, refined by a parabola. A maximum
    needs a lower neighbour on each side (the axis wraps if *period*); NaN
    samples are never maxima."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    n = len(y)
    idx = np.arange(n)
    if period:
        prev, nxt = np.roll(y, 1), np.roll(y, -1)
    else:
        prev, nxt = np.r_[np.nan, y[:-1]], np.r_[y[1:], np.nan]
    with np.errstate(invalid="ignore"):
        is_max = (y >= prev) & (y > nxt)
    if band is not None:
        is_max &= _in_band(x, band, period)
    is_max &= np.isfinite(y) & np.isfinite(prev) & np.isfinite(nxt)
    pos_ = []
    amp_ = []
    u = _coord(x, log)
    positive = bool(np.all(y[np.isfinite(y)] > 0))
    for i in idx[is_max]:
        j = [(i - 1) % n, i, (i + 1) % n]
        uu = u[j]
        if period:
            uu = np.array([u[i] + ((u[j[0]] - u[i] + period / 2) % period - period / 2), u[i],
                           u[i] + ((u[j[2]] - u[i] + period / 2) % period - period / 2)])
        vv = np.log(y[j]) if positive else y[j]
        uc, vc = _vertex(uu, vv)
        if period:
            uc %= period
        pos_.append(2 ** uc if log else uc)
        amp_.append(np.exp(vc) if positive else vc)
    return np.array(pos_, float), np.array(amp_, float), idx[is_max]


def track_peak(data, band, dim=None, period=None, log=False, max_jump=None, penalty=1.0):
    """Track a peak of *data* (time × axis) inside *band* = ``(lo, hi)``
    (circular: may cross 0, ``(0, 360)`` is the whole circle).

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
        e (2.7) times more prominent).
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
    for y in A:
        pos, amp, _ = local_maxima(y, x, band, period, log)
        yb = y[inb & np.isfinite(y)]
        if len(pos) == 0 or len(yb) == 0:
            cand.append(None)
            continue
        if np.all(yb > 0) and np.all(amp > 0):
            con = np.log(amp / np.median(yb))
        else:
            mad = 1.4826 * np.median(np.abs(yb - np.median(yb)))
            con = (amp - np.median(yb)) / (mad if mad > 0 else 1.0)
        cand.append((pos, amp, con))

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
    out = pd.DataFrame({"peak": np.nan, "amp": np.nan, "contrast": np.nan, "jump": jump,
                        "n_maxima": 0}, index=times)
    out.index.name = "times"
    for i in valid:
        pos, amp, con = cand[i]
        k = pick[i]
        out.iloc[i, :3] = pos[k], amp[k], con[k]
        out.iloc[i, 4] = len(pos)
    return out
