"""Amplitude of single-station data: band envelopes and amplitude distributions.

Pure NumPy/SciPy functions used by :mod:`msnoise.s22_amplitude_compute`:
envelopes ``|hilbert(bandpass(x))|`` aggregated in blocks (RSAM, SSAM, DSAR,
SARA), percentile intervals per window and the noise classes of Groos &
Ritter (2009, Table 5).

Blocks ``[t, t + dt)`` on a grid from 00:00 UTC, labelled by their start, are
NaN unless they lie in one segment, :func:`edge_seconds` away from its ends
(taper and filter transients lower the amplitude there).
"""
import numpy as np
from scipy.fft import next_fast_len
from scipy.signal import butter, hilbert, sosfiltfilt

#: percentiles of the intervals I68, I95.45, I99.73 (Groos & Ritter 2009, Table 4)
PERCENTILES = (0.135, 2.275, 16.0, 84.0, 97.725, 99.865)

#: variables of the distribution output, in order
STAT_VARS = ("I68", "I95", "I99", "I100", "sigma2", "sigma3", "pf",
             "P84STD", "SI68", "SI95")

#: noise classes: -1 no data, 0 unclassified (no step of Table 5 matches)
CLASS_NAMES = {
    -1: "no data", 0: "unclassified",
    1: "NC1 Gaussian", 2: "NC2 small deviations",
    3: "NC3 positive kurtosis (moderate)", 4: "NC4 positive kurtosis (transients)",
    5: "NC5 negative kurtosis / multimodal", 6: "NC6 asymmetric",
    10: "NC10 zero trace", 11: "NC11 mainly zero", 12: "NC12 extreme values / clipping",
    13: "NC13 artefacts",
}

#: amplitude thresholds of Table 5 (nm/s), converted to m/s, used in m/s only
#: amplitude thresholds of NC10 (I68), NC11 (I68), NC12 (I100), nm/s: Groos &
#: Ritter (2009) Table 5, chosen for their instruments in Bucharest ("has to
#: be chosen carefully"); at the low-noise model I68 is 0.2–1.3 nm/s above
#: 1 Hz, below the NC11 threshold: set ``amp_nc_amplitudes`` for quiet sites
NC_AMPLITUDES = (1e-5, 3.0, 1e6)


def taper_seconds(bands):
    """Taper length (s): the longest of 10 s and two periods of the lowest band edge."""
    fmin = min(float(b[0]) for b in bands)
    return max(10.0, 2.0 / fmin)


def edge_seconds(bands):
    """Seconds lost at each end of a segment: taper + filter transient (2/fmin)."""
    fmin = min(float(b[0]) for b in bands)
    return taper_seconds(bands) + 2.0 / fmin


def prepare(data, fs, taper_s):
    """Linear detrend and a cosine taper of *taper_s* seconds at both ends (copy)."""
    from scipy.signal import detrend
    x = detrend(np.asarray(data, dtype=np.float64), type="linear")
    n = x.size
    m = min(int(round(taper_s * fs)), n // 2)
    if m > 0:
        w = 0.5 * (1 - np.cos(np.pi * np.arange(m) / m))
        x[:m] *= w
        x[n - m:] *= w[::-1]
    return x


def bandpass(x, fs, fmin, fmax, order=2):
    """Zero-phase Butterworth band-pass (``sosfiltfilt``); fmax ≤ 0.999·Nyquist."""
    fmax = min(float(fmax), 0.999 * fs / 2)
    sos = butter(int(order), [float(fmin), fmax], btype="band", fs=fs, output="sos")
    return sosfiltfilt(sos, x)


def envelope(x):
    """``|analytic signal|`` of *x* (FFT length ``next_fast_len``)."""
    n = x.size
    return np.abs(hilbert(x, N=next_fast_len(n))[:n])


def _blocks(t0, fs, n, day_start, dt, nblocks, edge):
    """Valid blocks of one segment: ``[(k, i0, i1)]`` sample ranges.

    *t0*: segment start (s, same origin as *day_start*), *n* samples.
    """
    seg_end = t0 + n / fs                       # end of the last sample period
    lo, hi = t0 + edge, seg_end - edge
    k0 = max(0, int(np.ceil((lo - day_start) / dt - 1e-9)))
    k1 = min(nblocks, int(np.floor((hi - day_start) / dt + 1e-9)))  # exclusive
    out = []
    for k in range(k0, k1):
        a = day_start + k * dt
        i0 = int(np.ceil((a - t0) * fs - 1e-6))
        i1 = int(np.ceil((a + dt - t0) * fs - 1e-6))
        if 0 <= i0 < i1 <= n:
            out.append((k, i0, i1))
    return out


def _aggregate(y, blocks, how):
    """Aggregate *y* over sample ranges *blocks*; ``(ks, values)``."""
    if not blocks:
        return np.array([], int), np.array([])
    ks = np.array([b[0] for b in blocks])
    i0 = np.array([b[1] for b in blocks])
    ln = np.array([b[2] - b[1] for b in blocks])
    if how in ("mean", "max") and np.all(i0[1:] == i0[:-1] + ln[:-1]):
        seg = y[i0[0]:i0[-1] + ln[-1]]
        starts = i0 - i0[0]
        if how == "mean":
            vals = np.add.reduceat(seg, starts) / ln
        else:
            vals = np.maximum.reduceat(seg, starts)
        return ks, vals
    if np.all(ln == ln[0]) and np.all(i0[1:] == i0[:-1] + ln[0]):
        arr = y[i0[0]:i0[0] + ln[0] * len(ks)].reshape(len(ks), ln[0])
        fn = {"mean": np.mean, "median": np.median, "max": np.max}[how]
        return ks, fn(arr, axis=1)
    fn = {"mean": np.mean, "median": np.median, "max": np.max}[how]
    return ks, np.array([fn(y[a:b]) for _, a, b in blocks])


def integrate_spectral(x, fs):
    """Time integral of the (detrended, tapered) trace *x*.

    X(f) / (2πi f), mean removed, then a linear detrend.

    Exact at every frequency. A cumulative sum (rectangle rule) overestimates
    by θ / sin θ, θ = π f / fs (+2 % at 12 Hz for 100 Hz data, +27 % at 15 Hz
    for 40 Hz data); the trapezoid rule of the published DSAR codes
    (``cumtrapz``, ObsPy ``integrate``) underestimates by θ cot θ (−4.5 % at
    12 Hz / 100 Hz, −18 % at 15 Hz / 50 Hz), which lowers the high band of
    DSAR more than the low one: absolute DSAR values differ from those codes
    by these factors (relative changes in time do not).
    """
    from scipy.fft import irfft, next_fast_len, rfft, rfftfreq
    from scipy.signal import detrend
    n = len(x)
    m = next_fast_len(2 * n)                 # zero-padded: no wrap-around
    X = rfft(np.asarray(x, float), m)
    f = rfftfreq(m, 1.0 / fs)
    X[0] = 0.0
    X[1:] /= 2j * np.pi * f[1:]
    return detrend(irfft(X, m)[:n], type="linear")


def envelope_day(segments, day_start, bands, rate=1.0, agg="mean", order=2,
                 integrate=False):
    """Band envelopes of one channel-day on the block grid.

    :param segments: ``[(t0, fs, data)]``: start (s, same origin as
        *day_start*), sampling rate, samples (raw, one contiguous segment each).
    :param integrate: integrate (velocity to displacement) before filtering,
        in the frequency domain (exact, :func:`integrate_spectral`).
    :returns: ``(nbands, nblocks)`` float array, NaN where no valid block.
    """
    if agg not in ("mean", "median", "max"):
        raise ValueError(f"envelope agg must be mean, median or max, not {agg!r}")
    dt = 1.0 / float(rate)
    nblocks = int(round(86400.0 / dt))
    out = np.full((len(bands), nblocks), np.nan)
    edge, taper_s = edge_seconds(bands), taper_seconds(bands)
    for t0, fs, data in segments:
        blocks = _blocks(t0, fs, len(data), day_start, dt, nblocks, edge)
        if not blocks:
            continue
        x = prepare(data, fs, taper_s)
        if integrate:
            x = integrate_spectral(x, fs)
        for ib, (f1, f2) in enumerate(bands):
            if f1 >= 0.999 * fs / 2:
                continue
            y = envelope(bandpass(x, fs, f1, f2, order))
            ks, vals = _aggregate(y, blocks, agg)
            out[ib, ks] = vals
    return out


def window_stats(w):
    """Distribution statistics of the windows *w* ``(nwin, nsamples)``.

    :returns: dict of :data:`STAT_VARS` → ``(nwin,)`` arrays.
    """
    w = np.atleast_2d(np.asarray(w, dtype=np.float64))
    p = np.percentile(w, PERCENTILES, axis=1)
    p0135, p2275, p16, p84, p97725, p99865 = p
    i68, i95, i99 = p84 - p16, p97725 - p2275, p99865 - p0135
    i100 = w.max(axis=1) - w.min(axis=1)
    std = w.std(axis=1, ddof=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        r = {
            "I68": i68, "I95": i95, "I99": i99, "I100": i100,
            "sigma2": i95 / i68, "sigma3": i99 / i68, "pf": i99 / i95,
            "P84STD": p84 / std,
            "SI68": np.abs(p84 / p16), "SI95": np.abs(p97725 / p2275),
        }
    for k, v in r.items():
        r[k] = np.where(np.isfinite(v), v, np.nan)
    return r


def classify(s, units="counts", amplitudes=NC_AMPLITUDES):
    """Noise class per window, decision tree of Groos & Ritter (2009), Table 5.

    First matching step wins. Steps 1, 2 and 8 (*amplitudes*: NC10 I68,
    NC11 I68, NC12 I100 thresholds in nm/s) only apply when *units* is
    ``"m/s"``; a window with I68 = 0 is NC10 in any unit. Windows with NaN
    ``I68`` are ``-1``.

    :param s: dict from :func:`window_stats`.
    :returns: int8 array.
    """
    i68 = s["I68"]
    s2, s3, pf, p84s = s["sigma2"], s["sigma3"], s["pf"], s["P84STD"]
    a68, a95 = np.abs(1 - s["SI68"]), np.abs(1 - s["SI95"])
    sym = (a68 <= 0.03) & (a95 <= 0.047)
    vel = units == "m/s"
    nc10, nc11, nc12 = (float(a) * 1e-9 for a in amplitudes)
    steps = [(i68 == 0, 10)]
    if vel:
        steps += [(i68 < nc10, 10), (i68 < nc11, 11)]
    steps += [(s2 <= 0, 13), (s3 <= 0, 13), (pf <= 0, 13), (s2 > 40, 12), (s3 > 60, 12)]
    if vel:
        steps += [(s["I100"] > nc12, 12)]
    steps += [
        ((np.abs(s2 - 2) <= 0.05) & (np.abs(s3 - 3) <= 0.15) & (np.abs(p84s - 1) <= 0.01)
         & (a68 <= 0.015) & (a95 <= 0.015), 1),
        ((np.abs(pf - 1.5) <= 0.1) & (np.abs(p84s - 1) <= 0.06) & sym, 2),
        ((pf > 1.5) & (pf <= 2) & sym, 3),
        ((pf > 2) & sym, 4),
        ((pf < 1.4) & sym, 5),
        ((a68 > 0.03) | (a95 > 0.047), 6),
    ]
    cls = np.zeros(i68.shape, np.int8)
    todo = np.isfinite(i68)
    cls[~todo] = -1
    for cond, c in steps:
        hit = todo & cond
        cls[hit] = c
        todo &= ~hit
    return cls


def distribution_day(segments, day_start, bands, window=600.0, order=2, units="counts",
                     amplitudes=NC_AMPLITUDES):
    """Distribution statistics and classes of one channel-day.

    :returns: ``(stats, classes)``: dict of :data:`STAT_VARS` →
        ``(nbands, nwin)`` float arrays (NaN without a complete window) and
        ``(nbands, nwin)`` int8 classes.
    """
    window = float(window)
    nwin = int(np.floor(86400.0 / window + 1e-9))
    stats = {k: np.full((len(bands), nwin), np.nan) for k in STAT_VARS}
    edge, taper_s = edge_seconds(bands), taper_seconds(bands)
    for t0, fs, data in segments:
        blocks = _blocks(t0, fs, len(data), day_start, window, nwin, edge)
        if not blocks:
            continue
        x = prepare(data, fs, taper_s)
        for ib, (f1, f2) in enumerate(bands):
            if f1 >= 0.999 * fs / 2:
                continue
            y = bandpass(x, fs, f1, f2, order)
            m = min(b[2] - b[1] for b in blocks)   # equal lengths (± 1 sample)
            w = np.stack([y[a:a + m] for _, a, _b in blocks])
            r = window_stats(w)
            ks = [b[0] for b in blocks]
            for k in STAT_VARS:
                stats[k][ib, ks] = r[k]
    classes = np.stack([classify({k: v[ib] for k, v in stats.items()}, units, amplitudes)
                        for ib in range(len(bands))]) if bands else np.zeros((0, nwin), np.int8)
    return stats, classes


def parse_bands(value, name="bands"):
    """``[(fmin, fmax), ...]`` from a config value; raises ValueError."""
    import ast
    v = ast.literal_eval(str(value)) if not isinstance(value, (list, tuple)) else value
    if v and not isinstance(v[0], (list, tuple)):
        v = [v]
    out = []
    for b in v:
        f1, f2 = float(b[0]), float(b[1])
        if not 0 < f1 < f2:
            raise ValueError(f"{name}: band ({f1:g}, {f2:g}) needs 0 < fmin < fmax.")
        out.append((f1, f2))
    if not out:
        raise ValueError(f"{name}: no band.")
    return out


def band_labels(bands):
    """``['1-5', '4.5-8', ...]`` labels of *bands*."""
    return [f"{a:g}-{b:g}" for a, b in bands]
