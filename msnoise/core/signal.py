"""Signal processing: stacking, whitening, WCT, PSD RMS."""

__all__ = [
    "check_and_phase_shift",
    "compute_wct_dtt",
    "wct_independent_frequencies",
    "find_segments_times",
    "getCoherence",
    "getGaps",
    "get_preprocessed_stream",
    "get_wavelet_type",
    "get_wct_avgcoh",
    "get_window",
    "nextpow2",
    "odd_window",
    "preload_instrument_responses",
    "prepare_abs_positive_fft",
    "psd_df_rms",
    "psd_top_frequency",
    "psd_rms",
    "save_preprocessed_streams",
    "smoothCFS",
    "stack",
    "validate_stack_data",
    "wiener2d",
    "wiener_filt",
    "winsorizing",
    "xwt",
    "apply_wct",
    "wct_frequencies",
    "ppsd_max_period",
    "prepare_ref_wct",
    "whiten_ccf",
    "ramn_seconds",
]

import copy
import glob
import logging
import math
import os

import numpy as np
import pandas as pd

from .config import get_config

logger = logging.getLogger(__name__)


def validate_stack_data(dataset, stack_type="reference"):
    """Validates stack data before processing.

    Parameters:
        dataset: xarray Dataset to validate
        stack_type: Type of stack ("reference" or "moving") for error messages
    Returns:
        (is_valid, message) tuple
    """
    if dataset is None or not dataset.data_vars:
        return False, f"No data found for {stack_type} stack"

    if not hasattr(dataset, 'CCF'):
        return False, f"Missing CCF data in {stack_type} stack"

    data = dataset.CCF
    if data.size == 0:
        return False, f"Empty dataset in {stack_type} stack"

    # Use xarray .isnull() so this works on both numpy and dask-backed arrays.
    # data.values on a dask array would load the entire dataset into RAM.
    nan_count = int(data.isnull().sum().values)
    total_points = data.size

    if nan_count == total_points:
        return False, f"{stack_type.capitalize()} stack contains only NaN values"

    if nan_count > 0:
        percent_nan = (nan_count / total_points) * 100
        return True, f"Warning: {stack_type.capitalize()} stack contains {percent_nan:.1f}% NaN values"

    return True, "OK"



def nextpow2(x):
    """Exponent of the next power of 2 of `x` (MATLAB ``nextpow2``).

    :param x: any non-zero value
    :returns: ``p`` with ``2**p >= abs(x)``, e.g. ``nextpow2(100) == 7.0``
    :raises ValueError: for ``x == 0``
    """
    if np.any(np.asarray(x) == 0):
        raise ValueError("nextpow2(0) is undefined")
    return np.ceil(np.log2(np.abs(x)))



def whiten_ccf(data, taxis, fs, freqmin, freqmax, smooth=0.1, mute=None):
    """Whiten CCFs (rows) before a dv/v measurement.

    Divide by the amplitude spectrum smoothed over ``smooth * (freqmax -
    freqmin)`` Hz, band-limit with cosine edges of the same width. Zero phase:
    delays and dilations are kept (:ref:`whitening_dvv`).

    :param taxis: lags (s), zero in the middle.
    :param fs: sampling rate (Hz).
    :param mute: single-station CCFs: mute ``|lag| < mute`` s first (cosine
        ramp) so the zero-lag peak neither sets the spectrum nor rings into
        the lag window; keep it at or before the lag window. ``None``: whole
        trace. Rows with NaN are returned unchanged.
    """
    x = np.array(data, dtype=float, copy=True)
    one = x.ndim == 1
    x = np.atleast_2d(x)
    good = np.isfinite(x).all(axis=1)
    if not good.any():
        return x[0] if one else x
    t = np.asarray(taxis, dtype=float)
    if mute:
        ramp = min(float(mute), 2.0 / float(freqmin))
        w = np.clip((np.abs(t) - (float(mute) - ramp)) / ramp, 0.0, 1.0)
        x[good] *= 0.5 - 0.5 * np.cos(np.pi * w)
    n = x.shape[1]
    f = np.fft.rfftfreq(n, 1.0 / fs)
    width = float(smooth) * (float(freqmax) - float(freqmin))
    # band with cosine edges of `width`, outside the band
    lo, hi = float(freqmin), float(freqmax)
    edge = np.clip(np.minimum((f - lo + width) / width,
                              (hi + width - f) / width), 0.0, 1.0)
    band = 0.5 - 0.5 * np.cos(np.pi * edge)
    X = np.fft.rfft(x[good], axis=1)
    nbin = max(1, int(round(width / (f[1] - f[0]))))
    from scipy.ndimage import uniform_filter1d
    amp = uniform_filter1d(np.abs(X), nbin, axis=1, mode="nearest")
    floor = 1e-12 * amp.max(axis=1, keepdims=True)
    # an all-zero trace stays zero (no 0/0)
    den = np.maximum(amp, floor)
    W = np.divide(X * band, den, out=np.zeros_like(X), where=den > 0)
    x[good] = np.fft.irfft(W, n, axis=1)
    return x[0] if one else x


def linear_trend(x):
    """Least-squares line of *x* in closed form.

    ``(slope, offset, k)`` with ``k = arange(n) - (n - 1) / 2`` (centred sample
    index) and the line ``slope * k + offset``. O(n), one index array
    (``scipy.signal.detrend`` and ``np.polyfit`` solve a least-squares system:
    0.1-0.25 s per day).
    """
    n = x.size
    k = np.arange(n, dtype=float)
    k -= (n - 1) / 2.0
    offset = float(x.mean())
    slope = float(np.dot(k, x)) / (n * (n ** 2 - 1) / 12.0) if n > 1 else 0.0
    return slope, offset, k


def detrend_linear(data):
    """*data* (float64) minus its least-squares line.

    In place when *data* is already a float64 array (:func:`linear_trend`).
    """
    x = np.asarray(data, dtype=float)
    slope, offset, k = linear_trend(x)
    k *= slope
    k += offset
    x -= k
    return x


def welch_psd_linear(x, NFFT, Fs, window, noverlap):
    """One-sided Welch PSD with a linear detrend of each segment, scaled by frequency.

    ``matplotlib.mlab.psd(x, NFFT, Fs, detrend_linear, window, noverlap,
    sides="onesided", scale_by_freq=True)`` (what ObsPy's PPSD calls), with all
    the segments at once (closed-form detrend, one rfft) instead of a detrend
    per segment and a full complex FFT. Same values to rounding.

    :returns: ``(Pxx, freqs)``.
    """
    x = np.asarray(x, dtype=float)
    if len(x) < NFFT:
        x = np.concatenate([x, np.zeros(NFFT - len(x))])
    w = window(np.ones(NFFT, x.dtype)) if callable(window) else np.asarray(window, float)
    seg = np.lib.stride_tricks.sliding_window_view(x, NFFT)[::NFFT - noverlap]
    tc = np.arange(NFFT) - (NFFT - 1) / 2.0
    slope = (seg @ tc) / np.dot(tc, tc)
    seg = seg - seg.mean(axis=1, keepdims=True)            # new array
    seg -= slope[:, None] * tc[None, :]
    seg *= w
    X = np.fft.rfft(seg, axis=1)
    del seg
    P = X.real ** 2 + X.imag ** 2
    del X
    P = P.mean(axis=0)
    P[1:-1 if NFFT % 2 == 0 else None] *= 2.0
    P /= Fs
    P /= (w ** 2).sum()
    return P, np.fft.rfftfreq(NFFT, 1.0 / Fs)


def check_and_phase_shift(trace, pad_seconds=10.0):
    """Shift a trace by a fraction of a sample, in place.

    So its samples fall on whole multiples of ``delta`` (before merging and
    decimating).

    Phase rotation in the frequency domain; the linear trend is removed
    and put back (offsets between chunks kept) and the ends are extended
    by odd reflection (*pad_seconds*, at most the trace length) instead
    of tapered, so the joins between chunks keep their amplitude.
    """
    import scipy.fft as sf
    from scipy.fft import next_fast_len

    # offset from the grid of whole multiples of delta since the epoch, in
    # ns: microsecond % delta is wrong when delta does not divide 1 s
    # (12.5 Hz: 0.08 s) and loses sub-microsecond precision
    delta_ns = int(round(trace.stats.delta * 1e9))
    off_ns = trace.stats.starttime.ns % delta_ns
    if off_ns == 0 or delta_ns - off_ns <= 1:
        return trace
    dt = off_ns * 1e-9
    if dt == 0.:
        return trace
    # shift towards the nearest sample: at most half a sample
    dt = -dt if dt <= trace.stats.delta / 2. else trace.stats.delta - dt
    logger.debug("correcting time by %.6fs" % dt)

    x = np.asarray(trace.data, dtype=float)
    npts = x.size
    if npts < 2:
        trace.stats.starttime += dt
        return trace
    # least-squares line in closed form (k centred on the middle sample)
    slope, offset, k = linear_trend(x)
    resid = x - (slope * k + offset)
    pad = int(min(npts - 1, max(1, round(pad_seconds * trace.stats.sampling_rate))))
    # odd extension: value and slope continuous at both ends (an even
    # mirror leaves a slope kink that rings over a few samples)
    xp = np.concatenate((2 * resid[0] - resid[pad:0:-1], resid,
                         2 * resid[-1] - resid[-2:-pad - 2:-1]))
    n = next_fast_len(xp.size)
    spec = sf.rfft(xp, n=n)
    freqs = sf.rfftfreq(n, d=trace.stats.delta)
    freqs *= 2. * np.pi * dt
    spec *= np.exp(1j * freqs)
    del freqs
    shifted = sf.irfft(spec, n=n)[pad:pad + npts]
    del spec
    # x(t + dt): the trend moves by dt / delta samples
    k += dt / trace.stats.delta
    k *= slope
    k += offset
    shifted += k
    trace.data = shifted
    trace.stats.starttime += dt
    return trace



def getGaps(stream, min_gap=None, max_gap=None):
    """Gaps and overlaps between consecutive traces of the same id.

    Like :meth:`obspy.core.stream.Stream.get_gaps`, without printing.

    :returns: list of ``[i, i+1, net, sta, loc, cha, t_end, t_start_next,
        duration, n_samples]`` (``i``: trace index in the sorted stream;
        negative duration for overlaps), filtered by ``min_gap`` /
        ``max_gap`` (seconds) when given. The stream order is restored.
    """
    # Create shallow copy of the traces to be able to sort them later on.
    copied_traces = copy.copy(stream.traces)
    stream.sort()
    gap_list = []
    for _i in range(len(stream.traces) - 1):
        # skip traces with different network, station, location or channel
        if stream.traces[_i].id != stream.traces[_i + 1].id:
            continue
        # different sampling rates should always result in a gap or overlap
        if stream.traces[_i].stats.delta == stream.traces[_i + 1].stats.delta:
            flag = True
        else:
            flag = False
        stats = stream.traces[_i].stats
        stime = stats['endtime']
        etime = stream.traces[_i + 1].stats['starttime']
        delta = etime.timestamp - stime.timestamp
        # Check that any overlap is not larger than the trace coverage
        if delta < 0:
            temp = stream.traces[_i + 1].stats['endtime'].timestamp - \
                etime.timestamp
            if (delta * -1) > temp:
                delta = -1 * temp
        # Check gap/overlap criteria
        if min_gap and delta < min_gap:
            continue
        if max_gap and delta > max_gap:
            continue
        # Number of missing samples
        nsamples = int(round(math.fabs(delta) * stats['sampling_rate']))
        # skip if is equal to delta (1 / sampling rate)
        if flag and nsamples == 1:
            continue
        elif delta > 0:
            nsamples -= 1
        else:
            nsamples += 1
        gap_list.append([_i, _i+1,
                        stats['network'], stats['station'],
                        stats['location'], stats['channel'],
                        stime, etime, delta, nsamples])
    # Set the original traces to not alter the stream object.
    stream.traces = copied_traces
    del copied_traces
    return gap_list



def ramn_seconds(params, fmin):
    """Half-length (s) of the RAMN window.

    ``cc.ramn_window``, or with 0 (auto) a quarter of the longest period of the
    band, ``1 / (4 fmin)`` (a full window of half that period,
    :footcite:t:`Bensen2007`).
    """
    w = float(params.cc.ramn_window or 0)
    if w > 0:
        return w
    if not fmin or float(fmin) <= 0:
        raise ValueError("ramn_window = 0 (auto) needs a band with freqmin > 0")
    return 0.25 / float(fmin)


def _ramn(trace, params, eqfilt=True, half_s=None):
    """Running absolute mean normalisation (:footcite:t:`Bensen2007`).

    Divide by the running mean of ``|trace|`` over *half_s* s on each side
    (default ``cc.ramn_window``; with ``ramn_window = 0`` (auto) *half_s*
    is required, see :func:`ramn_seconds`; ``half_s=0``: one-bit). With
    ``cc.ramn_eqfilt = "fmin,fmax"`` (and *eqfilt*: the broadband stage) the
    mean is taken on a zero-phase band-passed copy (earthquake band) and
    applied to the raw trace. Shrunk windows at the edges; near-zero means are
    left as they are.
    """
    import scipy.signal
    fs = float(params.cc.cc_sampling_rate)
    if half_s is None:
        half_s = float(params.cc.ramn_window or 0)
        if half_s <= 0:
            # 0 is "auto" (depends on the band), not a one-sample window
            raise ValueError("ramn_window = 0 (auto): pass half_s="
                             "ramn_seconds(params, freqmin)")
    half_win = int(round(float(half_s) * fs))
    src = trace
    eqfilt = params.cc.ramn_eqfilt if eqfilt else ""
    if eqfilt.count(",") == 1:
        fmin, fmax = (float(v) for v in eqfilt.split(","))
        if 0.0 < fmin < fmax < 0.5 * fs:
            sos = scipy.signal.butter(4, [fmin, fmax], btype="band", fs=fs,
                                      output="sos")
            # zero-phase: the weights must stay aligned with the event
            # (a causal filter delayed them by ~ one period)
            src = scipy.signal.sosfiltfilt(sos, trace, axis=-1)
    absx = np.abs(src)
    n = absx.shape[-1]
    if half_win < 1:
        r = absx  # one-sample window: normalise by |d| itself (one-bit)
    else:
        # O(n) running mean via cumulative sum (all rows at once); edges
        # shrink the window. Slices, not fancy indexing: no index copies
        h = min(half_win, n - 1)
        c = np.zeros(absx.shape[:-1] + (n + 1,))
        np.cumsum(absx, axis=-1, out=c[..., 1:])
        r = np.empty(absx.shape)
        w = 2 * h + 1
        if n >= w:
            np.subtract(c[..., w:], c[..., :n + 1 - w], out=r[..., h:n - h])
            r[..., h:n - h] /= w
        # edges: i < h (window [0, i+h]) and i >= n-h (window [i-h, n))
        i = np.arange(min(h, n))
        r[..., i] = c[..., np.minimum(i + h + 1, n)] / np.minimum(i + h + 1, n)
        j = np.arange(max(n - h, h), n)
        r[..., j] = (c[..., n:n + 1] - c[..., j - h]) / (n - j + h)
        del c
    # zero guard relative to the trace level (per row): an absolute 1e-12
    # left quiet stretches of response-corrected data (m/s, ~1e-9)
    # unnormalised. Rows whose smallest mean is above 1e-6 of their largest
    # cannot hold a value below 1e-6 of their median: no median needed.
    r2 = r.reshape(-1, n)
    rmin, rmax = r2.min(axis=1), r2.max(axis=1)
    for k in np.where(~((rmin > 0) & (rmin >= 1e-6 * rmax)))[0]:
        row = r2[k]
        pos = row > 0
        floor = 1e-6 * np.median(row[pos]) if pos.any() else 1.0
        row[row < floor] = 1.0
    return trace / r


def day_windows(stream, day, corr_duration, overlap, dt, with_start=False):
    """Windows of the CC step.

    ``corr_duration`` s (exactly ``corr_duration / dt`` samples), every
    ``corr_duration · (1 - overlap)`` s from 00:00 of *day*, the last one
    ending before the next midnight.

    :meth:`obspy.core.stream.Stream.slide` starts at the first sample: a day
    whose data start at 03:17 (or at 00:00:00.05) had every window and
    label shifted. Windows without data are skipped.

    :param with_start: yield ``(t0, window)``, *t0* the start of the window
        on the grid (the data may start later in it).
    """
    from obspy import UTCDateTime
    day0 = UTCDateTime(str(day))
    step = corr_duration * (1 - overlap)
    n = int(np.floor((86400.0 - corr_duration) / step + 1e-9)) + 1
    for k in range(n):
        t0 = day0 + k * step
        w = stream.slice(t0, t0 + corr_duration - dt, nearest_sample=False)
        if len(w):
            yield (t0, w) if with_start else w


def winsorizing(data, mode, params=None, input="timeseries", nfft=0,
                eqfilt=True, ramn_s=None, npts=None):
    """Clip or normalise each row in time.

    Clip or normalise each row in time (``cc.time_norm_before_whiten``,
    ``cc.time_norm_after_whiten``): *mode* > 0 clip at *mode* × RMS, -1
    one-bit, -2 RAMN (:func:`_ramn`, needs *params*; ``cc.ramn_eqfilt`` with
    *eqfilt*, the broadband stage; *ramn_s*: half-window in s, see
    :func:`ramn_seconds`), 0 none. ``input="fft"``: *data* are FFTs (``nfft``,
    or the ``rfft`` half), processed in the time domain and transformed back;
    *npts*: samples of the trace before zero-padding (the clip RMS is taken
    on them, not diluted by the padding).
    """
    mode = float(mode or 0)
    if mode == 0:
        return data
    import scipy.fft as sf
    input1D = False
    if len(data.shape) == 1:
        data = data.reshape(-1, data.shape[0])
        input1D = True
    if input == "fft":
        # np.real(), not .astype(float): casting a complex array to float
        # discards the imaginary part behind a ComplexWarning.  The input is
        # Hermitian (whiten2 enforces it) so the imaginary part is numerical
        # noise, but the intent should be explicit.
        half = data.shape[1] == nfft // 2 + 1 and nfft > data.shape[1]
        data = (sf.irfft(data, n=nfft, axis=1) if half
                else np.real(sf.ifftn(data, [nfft, ], axes=[1, ])))
    # all rows at once
    if mode == -1:
        np.sign(data, out=data)
    elif mode == -2:
        data = _ramn(data, params, eqfilt=eqfilt, half_s=ramn_s)
    else:
        # RMS of the trace, not of its zero-padding (fft input, *npts*)
        ref = data[:, :npts] if (input == "fft" and npts) else data
        rms = ref.std(axis=1, keepdims=True) * mode
        np.clip(data, -rms, rms, out=data)
    if input == "fft":
        data = (sf.rfft(data, n=nfft, axis=1) if half
                else sf.fftn(data, [nfft, ], axes=[1, ]))
    if input1D:
        data = data[0]
    return data



def get_window(window="boxcar", half_win=3):
    """Sum-normalised complex ``boxcar`` or ``hanning`` window.

    ``2*half_win + 1`` samples (MWCS smoothing).
    """
    import scipy.signal
    window_len = 2 * half_win + 1
    if window == "boxcar":
        w = scipy.signal.windows.boxcar(window_len).astype("complex")
    else:
        w = scipy.signal.windows.hann(window_len).astype("complex")
    return w / w.sum()



def getCoherence(dcs, ds1, ds2):
    """Coherence ``|X| / (A1 A2)`` of two spectra.

    :param dcs: smoothed cross-spectrum magnitude ``|X|`` (1-D, length *n*).
    :param ds1: amplitude spectrum of signal 1: the square root of its
        smoothed power spectrum (not the power spectrum itself).
    :param ds2: amplitude spectrum of signal 2, likewise.
    :returns: complex array of length *n* (0 where an amplitude is 0),
        clipped to ``|coh| <= 1``.
    """
    n = len(dcs)
    coh = np.zeros(n).astype("complex")
    valids = np.argwhere(np.logical_and(np.abs(ds1) > 0, np.abs(ds2) > 0))
    coh[valids] = dcs[valids] / (ds1[valids] * ds2[valids])
    big = np.abs(coh) > 1.0
    coh[big] /= np.abs(coh[big])
    return coh



def prepare_abs_positive_fft(line, sampling_rate):
    """Return the positive-frequency part of the absolute FFT of *line*.

    :param line: 1-D signal array.
    :param sampling_rate: Sampling rate in Hz.
    :returns: ``(freq, val)`` - positive-frequency vector and absolute FFT values.
    """
    val = np.fft.fft(line)
    val = np.abs(val)
    freq = np.fft.fftfreq(len(line), 1.0 / sampling_rate)
    idx = np.where(freq >= 0)
    return freq[idx], val[idx]



_SMOOTH_CACHE = {}
_PSI_CACHE = {}


def smoothCFS(cfs, scales, dt, ns, nt):
    """Smooth CWT coefficients in time and scale.

    MATLAB ``wcoherence`` ``smoothCFS`` (:footcite:t:`TorrenceWebster1999`,
    :footcite:t:`Grinsted2004`).

    Time: Gaussian of sd ``sqrt(2·nt)·s`` (Torrence & Webster: ``nt = 0.5``).
    Scale: boxcar of *ns* rows of the log grid (a fixed width in octaves),
    reflected edges; *ns* ≤ 1: none.

    :param cfs: ``(n_scales, n_times)``.
    :param dt: sampling interval (s).
    """
    import scipy.fft as sf
    N = cfs.shape[1]
    # zero padding beyond 4 standard deviations of the widest Gaussian: the
    # FFT convolution must not wrap one end of the lag axis onto the other
    # (it mixed +maxlag into -maxlag, where the delays have opposite signs)
    sig_max = np.sqrt(2.0 * float(nt)) * float(np.max(scales)) / dt
    npad = sf.next_fast_len(int(N + 4 * sig_max) + 1, real=True)
    cplx = np.iscomplexobj(cfs)
    # the Gaussian filter only depends on the grid: cached (one per
    # reference, reused for every current trace)
    key = (np.asarray(scales, float).tobytes(), float(dt), float(nt), npad, cplx)
    F = _SMOOTH_CACHE.get(key)
    if F is None:
        if len(_SMOOTH_CACHE) > 8:
            _SMOOTH_CACHE.clear()
        normscales = (np.asarray(scales, float) / dt).reshape(-1, 1)
        omega = 2 * np.pi * (sf.fftfreq(npad) if cplx else sf.rfftfreq(npad))
        F = _SMOOTH_CACHE[key] = np.exp(-nt * normscales ** 2 * omega[None, :] ** 2)
    # all rows at once; a real input (the powers) takes the real FFT
    if cplx:
        cfs = sf.ifft(F * sf.fft(cfs, npad, axis=1), axis=1)[:, :N]
    else:
        cfs = sf.irfft(F * sf.rfft(cfs, npad, axis=1), npad, axis=1)[:, :N]
    # scale smoothing: boxcar of *ns* rows (fractional widths allowed: the
    # end rows get partial weights), edges reflected so the first and last
    # frequencies are not damped
    w = float(ns)
    if w > 1:
        from scipy.ndimage import convolve1d
        half = w / 2.0
        k = np.arange(-int(np.ceil(half)), int(np.ceil(half)) + 1)
        ker = np.clip(half + 0.5 - np.abs(k), 0.0, 1.0)
        ker /= ker.sum()
        if np.iscomplexobj(cfs):
            # real and imaginary parts as interleaved float columns: one pass
            cfs = convolve1d(np.ascontiguousarray(cfs).view(np.float64), ker,
                             axis=0, mode="reflect").view(np.complex128)
        else:
            cfs = convolve1d(cfs, ker, axis=0, mode="reflect")
    return cfs




# Wavelet classes and CWT
# Self-contained implementation of the mother wavelets and CWT used by the
# WCT pipeline (s08_compute_wct).  Algorithm: :footcite:t:`TorrenceCompo1998`,
# Tables 1–2.

class _Morlet:
    """Morlet wavelet (:footcite:t:`TorrenceCompo1998`, Table 1, row 1).

    :param f0: Central angular frequency. Default 6.
    """
    name = "Morlet"

    def __init__(self, f0=6):
        self.f0 = float(f0)
        self.dofmin = 2
        if f0 == 6:
            self.cdelta, self.gamma, self.deltaj0 = 0.776, 2.32, 0.60
        else:
            self.cdelta = self.gamma = self.deltaj0 = -1

    def psi_ft(self, f):
        """Fourier transform of the Morlet wavelet."""
        return np.pi ** -0.25 * np.exp(-0.5 * (f - self.f0) ** 2)

    def flambda(self):
        """Fourier wavelength (T&C eq. 1)."""
        return (4 * np.pi) / (self.f0 + np.sqrt(2 + self.f0 ** 2))

    def coi(self):
        """e-Folding time (T&C Table 1)."""
        return 1.0 / np.sqrt(2)


class _Paul:
    """Paul wavelet of order *m* (:footcite:t:`TorrenceCompo1998`, Table 1, row 2)."""
    name = "Paul"

    def __init__(self, m=4):
        self.m = int(m)
        self.dofmin = 2
        if m == 4:
            self.cdelta, self.gamma, self.deltaj0 = 1.132, 1.17, 1.50
        else:
            self.cdelta = self.gamma = self.deltaj0 = -1

    def psi_ft(self, f):
        m = self.m
        norm = 2 ** m / np.sqrt(m * np.prod(np.arange(2, 2 * m, dtype=float)))
        return norm * f ** m * np.exp(-f) * (f > 0)

    def flambda(self):
        return 4 * np.pi / (2 * self.m + 1)

    def coi(self):
        return np.sqrt(2)


class _DOG:
    """Derivative-of-Gaussian wavelet of order *m* (:footcite:t:`TorrenceCompo1998`, Table 1, row 3)."""
    name = "DOG"

    def __init__(self, m=2):
        from scipy.special import gamma as _gamma
        self.m = int(m)
        self.dofmin = 1
        self._norm = 1.0 / np.sqrt(_gamma(m + 0.5))
        if m == 2:
            self.cdelta, self.gamma, self.deltaj0 = 3.541, 1.43, 1.40
        elif m == 6:
            self.cdelta, self.gamma, self.deltaj0 = 1.966, 1.37, 0.97
        else:
            self.cdelta = self.gamma = self.deltaj0 = -1

    def psi_ft(self, f):
        return -(1j ** self.m) * self._norm * f ** self.m * np.exp(-0.5 * f ** 2)

    def flambda(self):
        return 2 * np.pi / np.sqrt(self.m + 0.5)

    def coi(self):
        return 1.0 / np.sqrt(2)


class _MexicanHat(_DOG):
    """Mexican hat wavelet (DOG with m=2)."""
    name = "MexicanHat"

    def __init__(self):
        super().__init__(m=2)


def _cwt(signal, dt, dj=1 / 12, s0=-1, J=-1, wavelet=None, freqs=None):
    """Continuous wavelet transform (:footcite:t:`TorrenceCompo1998`).

    Uses FFT-domain convolution for efficiency.

    :param signal: 1-D input array.
    :param dt: Sampling interval (seconds).
    :param dj: Scale spacing. Default 1/12.
    :param s0: Smallest scale. Default ``2*dt / wavelet.flambda()``.
    :param J: Number of scales minus one. Default derived from signal length.
    :param wavelet: Mother wavelet instance. Defaults to ``_Morlet(6)``.
    :param freqs: Optional custom frequency array (Hz); overrides dj/s0/J.
    :returns: ``(W, sj, freqs, coi, signal_ft, ftfreqs)``
    """
    if wavelet is None:
        wavelet = _Morlet()
    n0 = len(signal)
    if freqs is not None:
        sj = 1.0 / (wavelet.flambda() * np.asarray(freqs))
    else:
        if s0 == -1:
            s0 = 2 * dt / wavelet.flambda()
        if J == -1:
            J = int(np.round(np.log2(n0 * dt / s0) / dj))
        sj = s0 * 2 ** (np.arange(0, J + 1) * dj)
        freqs = 1.0 / (wavelet.flambda() * sj)
    N = int(2 ** np.ceil(np.log2(n0)))
    signal_ft = np.fft.fft(signal, n=N)
    ftfreqs = 2 * np.pi * np.fft.fftfreq(N, dt)
    sj_col = sj[:, np.newaxis]
    # the wavelet spectra only depend on the grid: cached (reference and
    # every current trace share it)
    key = (type(wavelet).__name__, tuple(sorted(vars(wavelet).items())),
           sj.tobytes(), N, float(dt))
    psi_ft_bar = _PSI_CACHE.get(key)
    if psi_ft_bar is None:
        if len(_PSI_CACHE) > 8:
            _PSI_CACHE.clear()
        psi_ft_bar = _PSI_CACHE[key] = ((sj_col * ftfreqs[1] * N) ** 0.5
                                        * np.conj(wavelet.psi_ft(sj_col * ftfreqs)))
    W = np.fft.ifft(signal_ft * psi_ft_bar, axis=1)
    sel = ~np.isnan(W).all(axis=1)
    sj, freqs, W = sj[sel], freqs[sel], W[sel, :n0]
    coi = (wavelet.flambda() * wavelet.coi() * dt
           * (n0 / 2 - np.abs(np.arange(n0) - (n0 - 1) / 2)))
    ft_out = signal_ft[1: N // 2] / N ** 0.5
    ftfreqs_out = ftfreqs[1: N // 2] / (2 * np.pi)
    return W, sj, freqs, coi, ft_out, ftfreqs_out

def get_wavelet_type(wavelet_type):
    """Return an internal wavelet object for the given type/parameter pair.

    :param wavelet_type: Tuple ``(name, param)`` or ``(name,)``.
        Supported names: ``"Morlet"``, ``"Paul"``, ``"DOG"``, ``"MexicanHat"``.
    :returns: Corresponding wavelet instance (_Morlet, _Paul, _DOG, _MexicanHat).
    """
    defaults = {"Morlet": 6, "Paul": 4, "DOG": 2, "MexicanHat": 2}
    name = wavelet_type[0]
    if name not in defaults:
        raise ValueError(f"Unknown wavelet type: {name!r}")
    param = float(wavelet_type[1]) if len(wavelet_type) == 2 else defaults[name]
    if name == "Morlet":
        if param != 6:
            logger.warning(
                "get_wavelet_type: Torrence & Compo only tabulate cdelta, "
                "gamma and deltaj0 for Morlet f0=6; they are set to -1 for "
                "f0=%s.", param)
        return _Morlet(param)
    if name == "Paul":
        return _Paul(int(param))
    if name == "DOG":
        return _DOG(int(param))
    if name == "MexicanHat":
        if len(wavelet_type) == 2 and int(param) != 2:
            logger.warning(
                "get_wavelet_type: MexicanHat is DOG with m=2; the requested "
                "parameter %s is ignored. Use ('DOG', %s) instead.",
                wavelet_type[1], wavelet_type[1])
        return _MexicanHat()



def wct_frequencies(freqmin, freqmax, vpo=8):
    """WCT frequency grid.

    *vpo* frequencies per octave, log-spaced from *freqmax* down to *freqmin*
    (both included), as MATLAB ``wcoherence`` and :footcite:t:`Mao2020`.

    The grid only samples a continuous transform: the number of independent
    frequencies of a band is set by the wavelet and the scale smoothing
    (:func:`wct_independent_frequencies`), not
    by *vpo*; 8–12 voices per octave are enough. On a log grid, a plain mean
    over frequency gives every octave the same weight.
    """
    fmin, fmax = float(freqmin), float(freqmax)
    n = max(2, int(round(np.log2(fmax / fmin) * float(vpo))) + 1)
    return np.geomspace(fmax, fmin, num=n)


import scipy.fft as _sfft


def prepare_ref_wct(trace_ref, fs, ns=0.6, nt=0.25, vpo=8,
                    freqmin=0.1, freqmax=8.0, mother=None):
    """CWT and smoothed power of the reference, computed once.

    Passed to :func:`apply_wct` for each current trace.

    :param ns: scale smoothing (octaves, ``wct_ns_octaves``).
    :param nt: time smoothing (Gaussian sd ``sqrt(2·nt)`` × scale).
    :param vpo: voices per octave.
    :param mother: wavelet from :func:`get_wavelet_type` (default Morlet 6).
    """
    if mother is None:
        mother = _Morlet(6)
    nx = np.size(trace_ref)
    x_ref = np.transpose(trace_ref)
    dt = 1.0 / fs
    dj = 1.0 / vpo
    s0 = 2 * dt
    freqlim = wct_frequencies(freqmin, freqmax, vpo)
    cwt_ref, scales, freqs, coi, _, _ = _cwt(
        x_ref, dt, dj, s0, -1, mother, freqs=freqlim)
    scales_col = np.array([[kk] for kk in scales])
    invscales = np.kron(np.ones((1, nx)), 1.0 / scales_col)
    power_ref = invscales * abs(cwt_ref) ** 2
    rows = float(ns) * float(vpo)          # scale smoothing in grid rows
    cfs1 = smoothCFS(power_ref, scales_col, dt, rows, nt)
    # Calibration of the delay: the WCT of the reference against itself
    # stretched by eps0 (a dv/v of 0.01 %). phase / (2 pi f) is not the
    # delay at lag t: at the band edges the signal under the wavelet is not
    # at the wavelet frequency (2-8 Hz: 0.85 of the delay at 8 Hz, 1.16 at
    # 2 Hz), and the wavelet and the time smoothing weight the lags by the
    # power, which decays along the coda (0.1 Hz: 8 % low). kappa = true /
    # measured delay for that stretch (smoothed along the lags, below).
    eps0 = 1e-4
    t_ref = (np.arange(nx) - (nx - 1) / 2.0) * dt
    # x(t (1 + eps0)) to first order, with the exact (Fourier) derivative:
    # a linear interpolation would delay high frequencies too little
    nf2 = _sfft.next_fast_len(2 * nx)
    dxdt = _sfft.irfft(2j * np.pi * _sfft.rfftfreq(nf2, dt) * _sfft.rfft(x_ref, nf2), nf2)[:nx]
    x_st = x_ref + eps0 * t_ref * dxdt
    cwt_st, _, _, _, _, _ = _cwt(x_st, dt, dj, s0, -1, mother, freqs=freqlim)
    cr = smoothCFS(invscales * cwt_ref * np.conj(cwt_st), scales_col, dt, rows, nt)
    meas = np.angle(cr) / (2 * np.pi * np.asarray(freqs, float)[:, None])
    # sign convention of WXdt for a stretch: the one the measurement takes
    true = eps0 * t_ref[None, :]
    if np.nansum(meas * true) < 0:
        true = -true
    # a least-squares ratio over a long stretch of lags (Gaussian, sigma 10
    # periods), power weighted: a factor per sample also follows the
    # details of the reference, which a noisy current trace does not share
    # (real 1-day stacks: twice the scatter); one factor for all lags misses
    # the change along the coda
    from scipy.ndimage import gaussian_filter1d
    period = 1.0 / np.asarray(freqs, float)[:, None]
    w = np.where((np.abs(t_ref)[None, :] > period) & np.isfinite(meas), cfs1, 0.0)
    num = w * true * true
    den = w * np.nan_to_num(meas) * true
    for i in range(num.shape[0]):
        sig = 10.0 * period[i, 0] / dt
        num[i] = gaussian_filter1d(num[i], sig, mode="constant")
        den[i] = gaussian_filter1d(den[i], sig, mode="constant")
    with np.errstate(invalid="ignore", divide="ignore"):
        kappa = num / den
    kappa = np.where(np.isfinite(kappa) & (kappa > 0.5) & (kappa < 2.0), kappa, 1.0)
    # the effective lag of each sample (no smoothing): the delay of a dv/v
    # at that sample, per unit dv/v. Its departure from t / kappa follows the
    # reference (instantaneous frequency): a misfit proportional to dv/v,
    # the same for every current trace, that the dt/t errors leave out
    # (compute_wct_dtt, lagmap)  # noqa: ERA001
    sgn = 1.0 if np.nansum(meas * t_ref[None, :]) >= 0 else -1.0
    lagmap = np.where(np.isfinite(meas), meas / (sgn * eps0), t_ref[None, :] / kappa)
    return (cwt_ref, cfs1, scales_col, freqs, coi, invscales, dt, freqlim,
            mother, rows, nt, kappa, lagmap)


def wct_kappa(ref_wct_data):
    """Calibration :math:`\\kappa(f, t)` of a prepared reference.

    From :func:`prepare_ref_wct`, ``(n_freqs, n_lags)``: the delay of a dv/v
    measured at lag :math:`t` is that of the effective lag :math:`t / \\kappa`.
    Pass it to :func:`compute_wct_dtt` (``kappa=``).
    """
    return ref_wct_data[11]


def wct_lagmap(ref_wct_data):
    """Effective lag of each sample of a prepared reference.

    Effective lag of each sample of a prepared reference
    (:func:`prepare_ref_wct`), ``(n_freqs, n_lags)``, in s: the delay that a
    dv/v of 1 gives at that sample (measured on the reference stretched by
    1e-4, no smoothing along the lags). It departs from :math:`t/\\kappa` with
    the reference (its instantaneous frequency): a misfit proportional to dv/v,
    the same for every current trace. Pass it to :func:`compute_wct_dtt`
    (``lagmap=``) so that the dt/t errors leave it out.
    """
    return ref_wct_data[12]


def apply_wct(ref_wct_data, trace_current):
    """WCT of one current trace against :func:`prepare_ref_wct`.

    (:footcite:t:`Grinsted2004`). ``WXdt = phase / 2πf``
    (:footcite:t:`Mao2020`), known modulo ``1/f``: the delay at the effective
    lag ``t / kappa`` (:func:`wct_kappa`).

    :returns: ``(WXamp, WXspec, WXangle, Wcoh, WXdt, freqs, coi)``.
    """
    (cwt_ref, cfs1, scales_col, freqs, coi, invscales, dt, freqlim,
     mother, rows, nt, kappa, _lagmap) = ref_wct_data
    trace_current = np.asarray(trace_current, dtype=float)
    nonfinite = not np.isfinite(trace_current).all()
    if nonfinite:          # no measurement: NaN coherence and delays below
        trace_current = np.where(np.isfinite(trace_current), trace_current, 0.0)
    x_cur = np.transpose(trace_current)
    # ``freqs=freqlim`` overrides dj/s0/J inside _cwt, so they are unused here.
    # The mother wavelet MUST be the same one used for the reference: the
    # scales are derived as 1/(mother.flambda()*f), so a mismatch would make
    # cwt_ref and cwt_cur live on different scale grids.
    cwt_cur, _, _, _, _, _ = _cwt(
        x_cur, dt, 1.0 / 12, -1, -1, mother, freqs=freqlim)
    # Recompute invscales for current length (same as ref if length unchanged)
    inv_cur = 1.0 / scales_col                     # broadcast over times
    power_cur = inv_cur * abs(cwt_cur) ** 2
    crossCFS_raw = cwt_ref * np.conj(cwt_cur)
    WXamp = abs(crossCFS_raw)
    cross_spectrum = (inv_cur * crossCFS_raw).astype(complex, copy=False)
    cfs2 = smoothCFS(power_cur, scales_col, dt, rows, nt)
    crossCFS = smoothCFS(cross_spectrum, scales_col, dt, rows, nt)
    valid_mask = (cfs1 > 0) & (cfs2 > 0)
    WXspec = np.full_like(crossCFS, np.nan, dtype=complex)
    Wcoh   = np.full(crossCFS.shape, np.nan)
    WXspec[valid_mask] = crossCFS[valid_mask] / (
        np.sqrt(cfs1[valid_mask]) * np.sqrt(cfs2[valid_mask]))
    Wcoh[valid_mask] = (abs(crossCFS[valid_mask]) ** 2
                        / (cfs1[valid_mask] * cfs2[valid_mask]))
    WXangle = np.angle(WXspec)
    Wcoh = np.clip(Wcoh, 0.0, 1.0)
    pp2 = 2 * np.pi * np.asarray(freqs, float)[:, None]
    WXdt = WXangle / pp2
    if nonfinite:
        Wcoh = np.full_like(Wcoh, np.nan)
        WXdt = np.full_like(WXdt, np.nan)
    return WXamp, WXspec, WXangle, Wcoh, WXdt, freqs, coi


_REF_WCT_CACHE: dict = {}
_REF_WCT_CACHE_SIZE = 4


def _cached_ref_wct(trace_ref, fs, ns, nt, vpo, freqmin, freqmax, wavelet_type):
    """Memoised :func:`prepare_ref_wct` for the last few references.

    :func:`apply_wct` does not modify the prepared data.
    """
    import hashlib
    ref = np.ascontiguousarray(trace_ref, dtype=float)
    key = (hashlib.sha1(ref.tobytes()).hexdigest(), ref.shape, float(fs), float(ns),
           float(nt), int(vpo), float(freqmin), float(freqmax), repr(wavelet_type))
    data = _REF_WCT_CACHE.pop(key, None)
    if data is None:
        data = prepare_ref_wct(ref, fs, ns, nt, vpo, freqmin, freqmax,
                               get_wavelet_type(wavelet_type))
    _REF_WCT_CACHE[key] = data                      # most recent last
    while len(_REF_WCT_CACHE) > _REF_WCT_CACHE_SIZE:
        _REF_WCT_CACHE.pop(next(iter(_REF_WCT_CACHE)))
    return data


def xwt(trace_ref, trace_current, fs, ns=0.6, nt=0.25, vpo=8,
        freqmin=0.1, freqmax=8.0, wavelet_type=("Morlet", 6.), return_kappa=False,
        return_lagmap=False):
    """Wavelet coherence transform of two traces.

    :footcite:t:`Grinsted2004`; delays: :footcite:t:`Mao2020`.
    :func:`prepare_ref_wct` + :func:`apply_wct` (call
    those in loops over a fixed reference). The last few prepared references
    are kept (keyed by the reference samples and the parameters): calling
    :func:`xwt` in a loop over current traces with the same reference does not
    prepare it again (the step itself calls :func:`prepare_ref_wct` once per
    pair).

    :param ns: scale smoothing (octaves).
    :param nt: time smoothing (Gaussian sd ``sqrt(2·nt)`` × scale).
    :param vpo: voices per octave.
    :param wavelet_type: ``(name, param)`` for :func:`get_wavelet_type`.
    :param return_kappa, return_lagmap: also return :func:`wct_kappa`,
        then :func:`wct_lagmap`.
    :returns: ``(WXamp, WXspec, WXangle, Wcoh, WXdt, freqs, coi)``.
    """
    ref_data = _cached_ref_wct(trace_ref, fs, ns, nt, vpo, freqmin, freqmax, wavelet_type)
    out = apply_wct(ref_data, trace_current)
    if return_kappa:
        out = out + (wct_kappa(ref_data),)
    if return_lagmap:
        out = out + (wct_lagmap(ref_data),)
    return out



def _wct_lag_index(tvec, lag_min, lag_max, sides="both"):
    """Indices of *tvec* in the coda window ``lag_min <= |t| <= lag_max``.

    :param sides: ``"both"`` (default), ``"left"`` (negative lags only) or
        ``"right"`` (positive lags only).
    """
    left = (tvec >= -lag_max) & (tvec <= -lag_min)
    right = (tvec >= lag_min) & (tvec <= lag_max)
    if sides == "left":
        sel = left
    elif sides == "right":
        sel = right
    else:
        sel = left | right
    return np.where(sel)[0]


#: Decorrelation time of the WCT delays, in periods, for ``nt = 0``:
#: ``tau = WCT_TAU_PERIODS * sqrt(1 + 4 nt) / f`` (Morlet, ω0 = 6). Monte
#: Carlo over 0.1–8 Hz, 30-s windows (5–240 periods), 6 synthetic references, with the
#: degrees-of-freedom correction of :func:`_wct_err_inflation`; 3.3 before,
#: without it (short windows: the residuals then underestimate the scatter,
#: which a longer tau made up for).
WCT_TAU_PERIODS = 2.7


def _wct_err_inflation(f, nt, fs, n):
    """Factor of the regression error of *n* WCT delays at *f*.

    Factor of the regression error of *n* samples of WCT delays at *f*
    (sampling rate *fs*): :math:`\\sqrt{\\min(k, n)\\,N/(N-1)}`, :math:`k =
    \\tau f_s` samples per independent one, :math:`N = n/k` independent samples
    (at least 1.5). The first term: correlated samples; the second: the
    residuals of :math:`N` independent samples underestimate their scatter by
    :math:`(N-1)/N` (a window of a few periods at low frequency).
    """
    k = WCT_TAU_PERIODS * np.sqrt(1.0 + 4.0 * float(nt)) / f * fs
    N = max(n / k, 1.5)
    return float(np.sqrt(min(k, n) * N / (N - 1.0)))

#: One independent frequency per this width in ln(f) for the band average of
#: WCT dt/t (Morlet, ω0 = 6; same calibration).
WCT_LNF_INDEPENDENT = 0.46

_WCT_NULL_CACHE = {}


def _wct_null_rho(freqs, ns_rows, nt, fs, f1, f2):
    """Null model of the smoothed WCT cross-spectrum.

    Null model of the smoothed WCT cross-spectrum for a current trace of noise
    independent of the reference (Morlet 6, time and scale smoothing as
    :func:`smoothCFS`): derived, no fitted constant (:doc:`/methods_tests`).

    :returns: ``(rho, K, c1, c2)``: correlation at rows *f1*, *f2* for lag
        differences ``k / fs``, ``k = -K..K`` (``None`` below 0.01), and
        the expected coherence of each row.
    """
    key = (np.asarray(freqs, float).tobytes(), float(ns_rows), float(nt), float(fs))
    c = _WCT_NULL_CACHE.get(key)
    if c is None:
        if len(_WCT_NULL_CACHE) > 16:
            _WCT_NULL_CACHE.clear()
        R = len(freqs)
        sc = 1.0 / (_Morlet(6).flambda() * np.asarray(freqs, float))
        B = np.eye(R)
        if ns_rows > 1:
            from scipy.ndimage import convolve1d
            half = ns_rows / 2.0
            k = np.arange(-int(np.ceil(half)), int(np.ceil(half)) + 1)
            ker = np.clip(half + 0.5 - np.abs(k), 0.0, 1.0)
            B = convolve1d(B, ker / ker.sum(), axis=0, mode="reflect")
        A = sc[:, None] ** 2 + sc[None, :] ** 2
        amp = 2.0 / A * np.exp(-36.0 * (sc[:, None] - sc[None, :]) ** 2 / A) \
            / np.sqrt(1.0 + 4.0 * nt)
        V = A * (0.5 + 2.0 * nt)
        var = np.einsum("ra,ab,rb->r", B, amp, B)
        coh = var / (B @ (1.0 / sc)) ** 2
        c = _WCT_NULL_CACHE[key] = dict(B=B, amp=amp, V=V, var=var, coh=coh, pairs={})
    pk = (f1, f2)
    if pk not in c["pairs"]:
        B, amp, V = c["B"], c["amp"], c["V"]
        ia, ib = np.nonzero(B[f1])[0], np.nonzero(B[f2])[0]
        co = (B[f1, ia][:, None] * B[f2, ib][None, :] * amp[np.ix_(ia, ib)]).ravel()
        vv = V[np.ix_(ia, ib)].ravel()
        K = int(np.ceil(4.0 * np.sqrt(vv.max()) * fs))
        d = np.arange(-K, K + 1) / fs
        rho = (np.exp(-d[:, None] ** 2 / (2 * vv[None, :])) @ co) \
            / np.sqrt(c["var"][f1] * c["var"][f2])
        c["pairs"][pk] = (rho if rho.max() > 0.01 else None, K)
    return c["pairs"][pk] + (c["coh"][f1], c["coh"][f2])


def _wct_phase_pvalue(fits, maxdtt, freqs, ns=0.6, nt=0.25, fs=1.0):
    """p-value of the WCT phase test of one time step.

    The probability that a current trace independent of the reference agrees as
    well with one dt/t in ``±maxdtt``. Score projected on the coherency, null
    from :func:`_wct_null_rho`, Rice formula, no fitted constant
    (:doc:`/methods_tests`).

    :param fits: ``(t, delay, coh, row, idx)`` per frequency fitted.
    """
    import math
    if not fits:
        return np.nan
    freqs = np.asarray(freqs, float)
    tmax = max(np.max(np.abs(t)) for t, *_ in fits)
    fr = [freqs[r] for *_, r, _ in fits]
    fmin, fmax = min(fr), max(fr)
    M = maxdtt or 0.5 / (fmin * tmax)
    vpo = 1.0 / np.log2(freqs[0] / freqs[1]) if freqs.size > 1 else 1.0
    terms, af = [], []
    for t, y, coh, r, idx in fits:
        c0 = _wct_null_rho(freqs, ns * vpo, nt, fs, r, r)[2]
        R = np.sqrt(np.clip(np.nan_to_num(coh), 0.0, 1.0))
        om = 2 * np.pi * freqs[r]
        # a_f: frequencies more coherent than noise count more; ~1 on noise
        a_f = float(np.mean(R ** 2)) / c0
        terms.append((om * y, om * t, a_f * R / np.sqrt(len(R) * c0), r, np.asarray(idx)))
        af.append(a_f)

    # Z(m) = Re sum_j k_j exp(i (py_j - m pt_j)), all frequencies at once
    PT = np.concatenate([pt for _, pt, _, _, _ in terms])
    A = np.concatenate([k * np.exp(1j * py) for py, _, k, _, _ in terms])

    def score(m):
        return (np.exp(-1j * np.outer(m, PT)) @ A).real

    def score_grid(m0, dm, ng):
        # regular grid: exp(-i m_g pt) = exp(-i m_0 pt) * D**g (one complex
        # product per point instead of a cos)
        e = A * np.exp(-1j * m0 * PT)
        D = np.exp(-1j * dm * PT)
        z = np.empty(ng)
        z[0] = e.sum().real
        for g in range(1, ng):
            e *= D
            z[g] = e.sum().real
        return z

    # grid (16 steps per wrap at fmax), then a finer one around its maximum
    step = 1.0 / (16 * fmax * tmax)
    grid = np.arange(-M, M + step / 2, step)
    m0 = grid[np.argmax(score_grid(grid[0], step, grid.size))]
    fine = m0 + np.linspace(-step, step, 9)
    zf = score_grid(fine[0], step / 4, 9)
    out = (fine < -M) | (fine > M)
    if out.any():       # clipped to the edge of the range, as before
        fine = np.clip(fine, -M, M)
        zf[out] = score(fine[out])
    m_hat, Zmax = fine[np.argmax(zf)], float(zf.max())

    # null variance of Z and Z' at m_hat, by FFT over the lags
    lo = min(int(idx.min()) for *_, idx in terms)
    hi = max(int(idx.max()) for *_, idx in terms)
    n = hi - lo + 1
    Kmax = max(_wct_null_rho(freqs, ns * vpo, nt, fs, r, r)[1] for *_, r, _ in terms)
    nfft = _sfft.next_fast_len(n + Kmax + 1)
    a = np.zeros((len(terms), 2, n), complex)
    for i, ((py, pt, k, r, idx), a_f) in enumerate(zip(terms, af)):
        ph = a_f * np.exp(1j * m_hat * pt) / np.sqrt(len(k))   # k sqrt(E0 R^2) / R
        a[i, 0, idx - lo] = ph
        a[i, 1, idx - lo] = pt * ph
    spec = _sfft.fft(a, nfft, axis=2)
    del a
    var = np.zeros(2)
    for i in range(len(terms)):
        js, rk = [], []
        for j in range(i, len(terms)):
            rho, K, _, _ = _wct_null_rho(freqs, ns * vpo, nt, fs, terms[i][3], terms[j][3])
            if rho is not None:
                js.append(j)
                rk.append((rho, K))
        if not js:
            continue
        # one inverse FFT for all the pairs (i, j >= i)
        xs = _sfft.ifft(spec[i][None] * np.conj(spec[js]), axis=2)
        for j, (rho, K), x in zip(js, rk, xs):
            xd = np.concatenate([x[:, nfft - K:], x[:, :K + 1]], axis=1)
            var += (1.0 if i == j else 2.0) * 0.5 * np.real(xd @ rho)
    if not var[0] > 0:
        return np.nan
    u = Zmax / np.sqrt(var[0])
    lam2 = max(var[1], 0.0) / var[0]
    p = 0.5 * math.erfc(u / math.sqrt(2)) \
        + 2 * M / (2 * np.pi) * np.sqrt(lam2) * math.exp(-u * u / 2)
    return float(min(p, 1.0))


def wct_independent_frequencies(fmin, fmax, ns=0.0):
    """Number of independent frequencies of a Morlet WCT.

    Morlet ω0 = 6, between *fmin* and *fmax* (at least 1):
    :math:`\\ln(f_{max}/f_{min}) / \\Delta`, :math:`\\Delta = \\sqrt{0.46^2 +
    (n_s \\ln 2)^2}`.

    0.46 is the correlation length of the wavelet in :math:`\\ln f`; the
    scale smoothing over *ns* octaves (``wct_ns_octaves``) widens it. With
    0.46 alone, the band errors were 0.8–0.9 of the scatter at
    ``ns = 0.6`` and 0.8 at 1 octave (synthetics, 0.1–2 Hz); with
    :math:`\\Delta`, 1.0–1.1.
    """
    lnf = np.hypot(WCT_LNF_INDEPENDENT, float(ns or 0.0) * np.log(2.0))
    with np.errstate(divide="ignore", invalid="ignore"):
        n = np.log(np.asarray(fmax, float) / np.asarray(fmin, float)) / lnf
    return np.maximum(np.nan_to_num(n, nan=1.0), 1.0)


def _wct_fit_slope(t, y, w, fit="huber", huber_iter=10, u=None):
    """Slope through the origin of *y* against *t*, weights *w* (1/σ).

    Least squares or Huber IRLS; returns ``(slope, standard error)``. *u*: lags
    of the error residuals :math:`y - m u` (default *t*).
    """
    from .compute import _huber_factor, _huber_se
    w2 = (w ** 2)[None, :]
    tt, yy = t, y[None, :]
    valid = np.ones_like(w2, dtype=bool)
    n = np.array([y.size])
    S = np.sum(w2 * tt ** 2)
    if S <= 0:
        return np.nan, np.nan
    m = np.sum(w2 * tt * yy) / S
    if fit == "huber":
        sw = np.sqrt(w2)
        for _ in range(huber_iter):
            ra = np.abs(sw[0] * (y - m * t))
            if np.isfinite(ra).all():
                # one row, all finite: _huber_factor without the 2-D
                # NaN-median machinery (same values)
                sc = 1.4826 * np.median(ra)
                if not (np.isfinite(sc) and sc > 0):
                    sc = np.inf
                h = np.minimum(1.0, np.divide(1.345 * sc, ra, out=np.ones_like(ra),
                                              where=ra > 0))[None, :]
            else:
                h = _huber_factor(sw * (yy - m * tt), valid)
            Sh = np.sum(w2 * h * tt ** 2)
            if Sh <= 0:
                break
            m_new = np.sum(w2 * h * tt * yy) / Sh
            done = abs(m_new - m) <= 1e-9
            m = m_new
            if done:                          # converged (dt/t to 1e-9)
                break
        # sandwich error, at least the least-squares one at the Huber slope
        # (the sandwich alone was ~0.7x the scatter at SNR 1)
        r = yy - m * (tt if u is None else u)
        em = max(_huber_se(w2, tt, r, valid, n, intercept=False)[0][0],
                 np.sqrt(np.sum(w2 * r ** 2) / max(y.size - 1, 1) / S))
    elif fit == "ls":
        chi2 = np.sum(w2 * (yy - m * (tt if u is None else u)) ** 2)
        em = np.sqrt(chi2 / max(y.size - 1, 1) / S)
    else:
        raise ValueError(f"compute_wct_dtt: fit must be 'phasor', 'huber' or 'ls', not {fit!r}")
    return float(m), float(em)


def _wct_fit_phasor(t, y, w, f, maxdtt=0.02, m_start=0.0, infl=1.0, z_jump=1.0,
                    coh=None, newton_iter=8, u=None):
    r"""Slope of the delays *y* against *t* at frequency *f* on the phase circle.

    Maximum of :math:`\sum w^2 \cos 2\pi f (y - m t)` over ``|m| <= maxdtt``
    (:ref:`methods_phasor`). The global maximum replaces the one nearest
    *m_start* only if higher by *z_jump* noise sd. NaN at the search edge or
    when the residual phases agree worse than *coh* says (an alias). *u*: lags
    of the error residuals (default *t*).

    :returns: ``(slope, sandwich standard error)``.
    """
    k2 = w ** 2
    om = 2 * np.pi * f
    tmax = np.max(np.abs(t))
    if not maxdtt:
        maxdtt = 0.5 / (f * tmax)            # one wrap over the window

    def J(m):
        return np.cos(om * (y[None, :] - np.atleast_1d(m)[:, None] * t[None, :])) @ k2

    def J_grid(m0, dm, ng):
        # J on a regular grid: Re sum k2 exp(i om (y - m t)), one complex
        # product per point and step instead of a cos
        e = k2 * np.exp(1j * om * (y - m0 * t))
        D = np.exp(-1j * om * dm * t)
        z = np.empty(ng)
        z[0] = e.sum().real
        for g in range(1, ng):
            e *= D
            z[g] = e.sum().real
        return z

    def newton(m):
        for _ in range(newton_iter):
            r = om * (y - m * t)
            g1 = np.sum(k2 * np.sin(r) * om * t)          # dJ/dm
            g2 = -np.sum(k2 * np.cos(r) * (om * t) ** 2)  # d2J/dm2
            if g2 >= 0:
                break
            dm = -g1 / g2
            m = float(np.clip(m + dm, -maxdtt, maxdtt))
            if abs(dm) < 1e-9:
                break
        return m

    m_loc = newton(float(np.clip(m_start if np.isfinite(m_start) else 0.0,
                                 -maxdtt, maxdtt)))
    step = 1.0 / (8 * f * tmax)
    grid = np.arange(-maxdtt, maxdtt + step / 2, step)
    m_g = newton(float(grid[np.argmax(J_grid(grid[0], step, grid.size))]))
    j_loc, j_g = J(m_loc)[0], J(m_g)[0]
    # difference of two sums, each with noise sd sqrt(sum w^4 / 2) * infl
    m = m_g if j_g - j_loc > z_jump * infl * np.sqrt(np.sum(k2 ** 2)) else m_loc
    if abs(m) > maxdtt - min(step, 0.1 * maxdtt):
        # on the bound of the search: beyond maxdtt, or no maximum inside
        return np.nan, np.nan
    if coh is not None:
        # the residual phases must agree as well as the coherence says: a
        # dv/v beyond maxdtt leaves an alias maximum inside the range whose
        # residuals drift across the window (mean cosine far below sqrt(R²))
        r_fit = J(m)[0] / np.sum(k2)
        r_exp = np.sum(k2 * np.sqrt(np.clip(coh, 0, 1))) / np.sum(k2)
        if r_fit < 0.5 * r_exp:
            return np.nan, np.nan
    r = om * (y - m * t)
    H = np.sum(k2 * np.cos(r) * (om * t) ** 2)
    if H <= 0:
        return float(m), np.nan
    if u is not None:
        r = om * (y - m * u)
    # sandwich: scatter of the score over the curvature
    em = np.sqrt(np.sum((k2 * np.sin(r) * om * t) ** 2) * y.size
                 / max(y.size - 1, 1)) / H
    return float(m), float(em)


def _wct_octave_groups(rows, freqs):
    """Frequency rows of each octave of the fitted band (at least one group;
    a last part shorter than half an octave joins the one before)."""
    rows = sorted(rows, key=lambda i: freqs[i])
    x = np.log2([freqs[i] / freqs[rows[0]] for i in rows])
    n = max(1, int(np.floor(x[-1] + 0.5)))
    k = np.minimum((x * n / max(x[-1], 1e-9)).astype(int), n - 1)
    return [{r for r, j in zip(rows, k) if j == g} for g in range(n)]


def compute_wct_dtt(freqs, tvec, WXamp, Wcoh, delta_t, lag_min=5, coda_cycles=20,
                    mincoh=0.5, maxdtt=0.02, min_nonzero=0.25, freqmin=0.1,
                    freqmax=2.0, sides="both", nt=0.25, fit="phasor", width=0.0,
                    kappa=None, lagmap=None, pmax=0.05, ns=0.6):
    """dt/t and error per frequency from one WCT time step (:footcite:t:`Mao2020`).

    Fit of the delays against lag, with the phase-consistency test. Method,
    weights, errors and tests: :mod:`msnoise.s09_compute_wct_dtt`,
    :ref:`methods_phasor`, :doc:`/methods_errors`, :doc:`/methods_tests`.

    :param WXamp, Wcoh, delta_t: ``(freqs, lags)`` amplitude, coherence, delay.
    :param lag_min: start of the lag window (s); each frequency starts one
        period later.
    :param coda_cycles, width: lag window: at least *coda_cycles* periods,
        *width* s (0: *coda_cycles* periods).
    :param kappa: :func:`wct_kappa`, the delays are fitted against ``t/kappa``.
    :param lagmap: :func:`wct_lagmap`, lags of the error residuals.
    :param maxdtt: largest ``|dt/t|``: search range of the phasor fit,
        rejection for the straight-line fits.
    :param fit: ``"auto"`` (phasor where a delay in *maxdtt* can wrap, Huber
        elsewhere), ``"phasor"``, ``"huber"`` or ``"ls"``.
    :param pmax: largest p-value of the phase test; 0 or ``None``: no test.
    :param nt, ns: time and scale smoothing of the WCT, for the errors and the test.
    :returns: ``(dt/t, err, weights)`` per frequency: **dt/t**, not dv/v
        (``dv/v = -dt/t``).
    """

    inx = np.where((freqs >= freqmin) & (freqs <= freqmax))
    _tv = np.asarray(tvec, dtype=float)
    fs_t = 1.0 / abs(_tv[1] - _tv[0]) if _tv.size > 1 else 1.0
    # NaN, not 0: a frequency that is skipped must not pull the band
    # average of dt/t towards zero
    dvv = np.full(len(inx[0]), np.nan)
    err = np.full(len(inx[0]), np.nan)

    # Never mutate the caller's array: s09 hands in a WXdt read straight from
    # a NetCDF, and s08 reuses its in-memory copy for get_wct_avgcoh.
    delta_t = np.array(delta_t, dtype=float, copy=True)

    # Amplitude weighting, log-scaled and min-max normalised to [0, 1]:
    # invariant to the amplitude unit (a
    # rescale shifts every log by the same constant) and always increasing
    # in amplitude.
    with np.errstate(divide="ignore", invalid="ignore"):
        log_amp = np.log(np.abs(WXamp))
    finite = np.isfinite(log_amp)
    log_amp = np.where(finite, log_amp, np.nan)
    lo, hi = ((np.nanmin(log_amp), np.nanmax(log_amp)) if finite.any()
              else (np.nan, np.nan))
    if np.isfinite(lo) and np.isfinite(hi) and hi > lo:
        wf = (log_amp - lo) / (hi - lo)
    else:
        wf = np.ones_like(log_amp)
    wf = np.nan_to_num(wf, nan=0.0, posinf=0.0, neginf=0.0)
    # coherence weight sqrt(R²/(1-R²)) (see Weights above)
    with np.errstate(invalid="ignore", divide="ignore"):
        _c = np.clip(np.nan_to_num(np.real(np.asarray(Wcoh, dtype=complex)), nan=0.0), 0.0, 0.99)
    wf = wf * np.sqrt(_c / (1.0 - _c))
    # |delta_t|, not delta_t: the one-sided test let arbitrarily large
    # NEGATIVE delays through with full weight while rejecting positive ones,
    # biasing dt/t (and hence dv/v) towards one sign.
    with np.errstate(invalid="ignore"):          # NaN coherence/delay: rejected
        reject = ~(Wcoh >= mincoh)
        # effective lag of each point (t / kappa): the lag at which the
        # delay of a dv/v is measured (see apply_wct)
        teff = np.broadcast_to(np.asarray(tvec, float)[None, :], delta_t.shape)
        if kappa is not None:
            teff = teff / np.where(np.isfinite(kappa) & (kappa > 0), kappa, 1.0)
        if maxdtt and fit not in ("phasor", "auto"):
            # |dt/t| per point; the lag axis is the last one of delta_t
            reject = reject | ~(np.abs(delta_t) <= maxdtt * np.abs(teff))
    wf[np.where(reject)] = 0

    problematic_freqs = []
    fits = []          # inputs of the phase-consistency test
    for ii, ifreq in enumerate(inx[0]):
        period = 1.0 / freqs[ifreq]
        # one period after lag_min: the wavelet (about one period long)
        # stays in the coda, away from zero lag and the direct wave
        f_lag_min = lag_min + period
        lag_max = f_lag_min + max(period * coda_cycles, width or 0.0)
        tindex = _wct_lag_index(tvec, f_lag_min, lag_max, sides)
        # len(tindex), not len(tvec): the coda window can be empty (or nearly
        # so) when lag_min exceeds the lag axis — with dynamic lag and a long
        # interstation distance, for instance — and the nzc_perc division
        # below then raised ZeroDivisionError.
        if len(tindex) > 2:
            if not np.any(delta_t[ifreq]):
                continue
            delta_t[ifreq][tindex] = np.nan_to_num(delta_t[ifreq][tindex])
            w = wf[ifreq]
            nzc_perc = np.count_nonzero(w[tindex] > 0) / len(tindex)
            # fit on weighted samples only: zero-weight samples would count
            # as degrees of freedom and shrink em
            sel = tindex[w[tindex] > 0]
            if nzc_perc >= min_nonzero and len(sel) > 2:
                tt_, yy_ = teff[ifreq][sel], delta_t[ifreq][sel]
                # error residuals against the lag of each sample (lagmap):
                # the misfit of t/kappa, proportional to dv/v and the same
                # for every trace, is not scatter
                uu_ = None
                if lagmap is not None:
                    uu_ = np.asarray(lagmap[ifreq], float)[sel]
                    uu_ = np.where(np.isfinite(uu_), uu_, tt_)
                # auto: the phase fit only where a delay within maxdtt can
                # wrap (|dt| > half a period), Huber elsewhere
                fit_f = fit
                if fit == "phasor" and not maxdtt:
                    fit_f = "huber"     # no search range: straight line
                if fit == "auto":
                    fit_f = ("phasor" if maxdtt and
                             maxdtt * np.max(np.abs(tt_)) * freqs[ifreq] >= 0.5
                             else "huber")
                # points within maxdtt (the straight-line fits use only these)
                ok_ = (np.abs(yy_) <= maxdtt * np.abs(tt_)) if maxdtt \
                    else np.ones(tt_.size, dtype=bool)
                if fit_f == "phasor":
                    # start: the Huber fit of the points that do not wrap
                    m0 = (_wct_fit_slope(tt_[ok_], yy_[ok_], w[sel][ok_], "huber")[0]
                          if np.count_nonzero(ok_) > 2 else 0.0)
                    tau = WCT_TAU_PERIODS * np.sqrt(1.0 + 4.0 * float(nt)) / freqs[ifreq]
                    m, em = _wct_fit_phasor(tt_, yy_, w[sel], freqs[ifreq], maxdtt,
                                            m_start=m0,
                                            infl=np.sqrt(min(tau * fs_t, float(len(sel)))),
                                            coh=np.real(np.asarray(Wcoh[ifreq]))[sel], u=uu_)
                elif np.count_nonzero(ok_) > 2:
                    m, em = _wct_fit_slope(tt_[ok_], yy_[ok_], w[sel][ok_], fit_f,
                                           u=None if uu_ is None else uu_[ok_])
                else:
                    m, em = np.nan, np.nan
                if not np.isfinite(em):
                    problematic_freqs.append(freqs[ifreq])
                # correlated samples: n fitted, n / (tau fs) independent
                infl = _wct_err_inflation(freqs[ifreq], nt, fs_t, float(len(sel)))
                dvv[ii], err[ii] = m, em * infl
                fits.append((tt_, yy_, np.real(np.asarray(Wcoh[ifreq]))[sel], ifreq, sel))
            else:
                dvv[ii], err[ii] = np.nan, np.nan
        else:
            dvv[ii], err[ii] = np.nan, np.nan
    if problematic_freqs:
        # expected (phasor fit on the search bound or an alias, too few points
        # within maxdtt): the frequency is NaN; not worth a warning per trace
        logger.debug(
            f"dt/t NaN at {len(problematic_freqs)} frequencies "
            f"({min(problematic_freqs):.2f}-{max(problematic_freqs):.2f} Hz): fit on the "
            f"search bound, an alias or too few points (maxdtt={maxdtt}, "
            f"min_nonzero={min_nonzero}, mincoh={mincoh})"
        )
    if pmax and fits:
        p = _wct_phase_pvalue(fits, maxdtt, freqs, ns, nt, fs_t)
        if not p <= pmax:
            logger.debug(f"WCT phases not consistent with one dt/t "
                         f"(p = {p:.2g} > {pmax}): decorrelated, NaN")
            dvv[:] = np.nan
            err[:] = np.nan
        else:
            # one coherent part is enough for the whole band to pass: each
            # octave is tested on its own
            fr = np.asarray(freqs, float)[inx[0]]
            row = {int(i): k for k, i in enumerate(inx[0])}
            for part in _wct_octave_groups([f[3] for f in fits], freqs):
                sub = [f for f in fits if f[3] in part]
                # part empty: nothing was fitted there (wct_mincoh), already NaN
                if part and len(part) < len(fits) and not _wct_phase_pvalue(
                        sub, maxdtt, freqs, ns, nt, fs_t) <= pmax:
                    out = [row[int(i)] for i in part]
                    logger.debug(f"WCT: no coherent dt/t at {fr[out].min():.2f}-"
                                 f"{fr[out].max():.2f} Hz: NaN")
                    dvv[out] = np.nan
                    err[out] = np.nan
    return dvv, err, wf



def get_wct_avgcoh(freqs, tvec, wcoh, freqmin, freqmax, lag_min=5, coda_cycles=20,
                   sides="both", width=0.0):
    """Calculate average wavelet coherence over a frequency range and coda window.

    :param freqs: Frequency array.
    :param tvec: Time axis.
    :param wcoh: Wavelet coherence array (freqs × taxis).
    :param freqmin: Lower frequency bound.
    :param freqmax: Upper frequency bound.
    :param lag_min: Minimum coda lag in seconds.
    :param coda_cycles: Minimum length of the lag window, in periods.
    :param width: Length of the lag window in seconds (see
        :func:`compute_wct_dtt`).
    :returns: Average coherence per frequency bin within [freqmin, freqmax].
    """
    inx = np.where((freqs >= freqmin) & (freqs <= freqmax))
    coh = np.zeros(inx[0].shape)
    for ii, ifreq in enumerate(inx[0]):
        period = 1.0 / freqs[ifreq]
        # one period after lag_min: the wavelet (about one period long)
        # stays in the coda, away from zero lag and the direct wave
        f_lag_min = lag_min + period
        lag_max = f_lag_min + max(period * coda_cycles, width or 0.0)
        tindex = _wct_lag_index(tvec, f_lag_min, lag_max, sides)
        if len(tindex) > 2:   # was len(tvec) — see compute_wct_dtt
            if not np.any(wcoh[ifreq]) or wcoh[ifreq][tindex].size == 0:
                coh[ii] = np.nan
                continue
            vals = np.abs(wcoh[ifreq][tindex])
            coh[ii] = np.nanmean(vals) if np.isfinite(vals).any() else np.nan
        else:
            coh[ii] = np.nan
    return coh



def preload_instrument_responses(session, return_format="dataframe"):
    """Read every inventory file of ``response_path`` (anything ObsPy reads).

    :param return_format: ``"dataframe"`` (one row per channel: seed id,
        dates, poles and zeros) or ``"inventory"``.
    """
    from obspy.core.inventory import Inventory
    from obspy import read_inventory, UTCDateTime
    logger.debug('Preloading instrument response')
    files = glob.glob(os.path.join(get_config(session, 'response_path'), "*"))
    channels = []
    all_inv = Inventory()
    for file in files:
        logger.debug("Processing %s" % file)
        try:
            inv = read_inventory(file)

            if return_format == "inventory":
                all_inv += inv
                continue

            for net in inv.networks:
                for sta in net.stations:
                    for cha in sta.channels:
                        seed_id = "%s.%s.%s.%s" % (net.code, sta.code,
                                                   cha.location_code,
                                                   cha.code)
                        pzdict = {}
                        try:
                            resp = inv.get_response(seed_id, cha.start_date + 10)
                            polezerostage = resp.get_paz()
                        except Exception as e:  # noqa: BLE001 (logged)
                            logger.warning(
                                'Failed to get PAZ for SEED ID "%s", this '
                                'SEED ID will have an empty dictionary '
                                'for Poles and Zeros '
                                'information (Error message: %s).' % (
                                    seed_id, str(e)))
                        else:
                            totalsensitivity = resp.instrument_sensitivity
                            pzdict['poles'] = polezerostage.poles
                            pzdict['zeros'] = polezerostage.zeros
                            pzdict['gain'] = polezerostage.normalization_factor
                            pzdict['sensitivity'] = totalsensitivity.value
                        lat = cha.latitude
                        lon = cha.longitude
                        elevation = cha.elevation
                        if lat is None or lon is None or elevation is None:
                            lat = sta.latitude
                            lon = sta.longitude
                            elevation = sta.elevation
                        if lat is None or lon is None or elevation is None:
                            logger.error(
                                'Failed to look up coordinates for SEED '
                                'ID: %s' % seed_id)
                        channels.append([seed_id, cha.start_date,
                                         cha.end_date or UTCDateTime(),
                                         pzdict, lat, lon, elevation])

        except Exception as e:  # noqa: BLE001 (logged)
            logger.error('Failed to process file %s: %s' % (file, str(e)))


    logger.debug('Finished Loading instrument responses')
    if return_format == "inventory":
        return all_inv

    if return_format == "dataframe":
        return pd.DataFrame(channels, columns=["channel_id", "start_date",
                                                   "end_date", "paz",
                                                   "latitude", "longitude", "elevation"],)







def save_preprocessed_streams(stream, output_dir, step_name, goal_day):
    """Write one file per station.

    ``<output_dir>/<step_name>/_output/<goal_day>/<NET.STA.LOC>.mseed`` (no
    shared file between workers). Returns the paths.
    """
    from obspy import Stream as _Stream
    day_dir = os.path.join(output_dir, step_name, "_output", goal_day)
    os.makedirs(day_dir, exist_ok=True)

    # Group traces by NET.STA.LOC
    by_station = {}
    for tr in stream:
        sid = f"{tr.stats.network}.{tr.stats.station}.{tr.stats.location}"
        by_station.setdefault(sid, _Stream())
        tr.data = tr.data.astype(np.float32)
        by_station[sid].append(tr)

    saved = []
    for sid, st in by_station.items():
        output_path = os.path.join(day_dir, f"{sid}.mseed")
        tmp = f"{output_path}.{os.getpid()}.tmp"
        st.write(tmp, format="MSEED")
        os.replace(tmp, output_path)   # a killed worker leaves no truncated file
        saved.append(output_path)

    return saved


def get_preprocessed_stream(output_dir, step_name, goal_day, stations):
    """Read preprocessed files of *stations* into one Stream.

    Files of :func:`save_preprocessed_streams`, *stations* ``"NET.STA.LOC"``;
    missing stations are skipped.
    """
    from obspy import Stream as _Stream, read as _read
    day_dir = os.path.join(output_dir, step_name, "_output", goal_day)
    merged = _Stream()
    for sid in stations:
        fpath = os.path.join(day_dir, f"{sid}.mseed")
        if os.path.isfile(fpath):
            merged += _read(fpath)
        else:
            import logging as _log
            _log.getLogger("msnoise.signal").debug(
                f"Preprocessed file not found: {fpath}"
            )
    return merged


# PSD computation helpers

def ppsd_max_period(ppsd_length, sampling_rate, smoothing_octaves):
    r"""Longest period at which ObsPy's PPSD smoothing interval holds an FFT bin.

    :math:`(2^{w/2} - 2^{-w/2})\,T_{seg}` (*w* = smoothing octaves,
    :math:`T_{seg}` the segment length); beyond it the PSD is NaN. Defaults
    (3600 s, 1/8 octave): ~70 s at 20 Hz.
    """
    from obspy.signal.util import prev_pow_2
    nfft = prev_pow_2(ppsd_length * sampling_rate / 4.0)
    t_seg = nfft / float(sampling_rate)
    w = float(smoothing_octaves)
    return (2 ** (w / 2) - 2 ** (-w / 2)) * t_seg


def psd_rms(s, f):
    """Compute RMS from a power spectrum array and frequency array.

    :param s: Power spectral density values (1-D array).
    :param f: Frequency values (1-D array, same length as *s*).
    :returns: Float - square-root of the integrated power.
    """
    return np.sqrt(np.trapezoid(s, f))


def _band_label(v):
    """Format a band edge, preferring the historical one-decimal form.

    Returns ``"%.1f" % v`` when that is exact (so existing band names such as
    ``"1.0-20.0"`` are unchanged) and a lossless ``"%g"`` otherwise.
    """
    one_dp = f"{v:.1f}"
    return one_dp if float(one_dp) == float(v) else f"{v:g}"


#: Highest usable frequency of a PSD, as a share of the Nyquist frequency.
#: Above, the anti-alias filter of the digitizer has removed the signal, and
#: dividing by its response turns the rounding noise into ground motion
#: (hundreds of times the true RMS at quiet 20 Hz stations).
PSD_NYQUIST_SHARE = 0.8


def psd_top_frequency(d):
    """Highest frequency (Hz) of the PSD Dataset *d* to integrate."""
    top = 1.0 / float(d.periods.min())
    fs = d.attrs.get("sampling_rate")
    return min(top, PSD_NYQUIST_SHARE * float(fs) / 2) if fs else top


def psd_df_rms(d, freqs, output="VEL"):
    """Compute per-frequency-band RMS from PSD data.

    :param d: :class:`xarray.Dataset` with a ``PSD`` variable and dims
        ``(times, periods)``, as returned by :func:`~msnoise.core.io.xr_load_psd`.
    :param freqs: List of ``(fmin, fmax)`` tuples defining frequency bands.
        A band is integrated up to :data:`PSD_NYQUIST_SHARE` of the Nyquist
        frequency of the raw data (its label is kept), a band entirely above
        it is left out.
    :param output: Physical unit - ``"VEL"`` (default), ``"ACC"``, or ``"DISP"``.
    :returns: :class:`xarray.Dataset` with one ``RMS`` variable and dims
        ``(times, bands)``, ready for :func:`~msnoise.core.io.xr_save_rms`.
    """
    import xarray as xr_mod
    da = d.PSD.load()  # materialise — we need numpy ops
    # PSDs in counts (psd_response counts/auto): no physical unit, so no
    # integration to velocity or displacement; the RMS is in counts
    counts = psd_unit(d) == "counts"
    if counts:
        output = "COUNTS"
    periods = da.coords["periods"].values.astype(float)
    times   = da.coords["times"].values

    f_top = psd_top_frequency(d)
    order = np.argsort(1.0 / periods)              # ascending frequencies
    f_all = 1.0 / periods[order]
    p_all = 10.0 ** (da.values[:, order] / 10.0)   # (times, n_freq)
    rms_bands = {}
    for fmin, fmax in freqs:
        f1, f2 = max(fmin, f_all[0]), min(fmax, f_top)
        if f1 >= f2:
            continue
        # ObsPy's PPSD reports an acceleration PSD **per unit frequency**
        # against a PERIOD axis.  Both the omega factor and the integration
        # variable must therefore be frequencies:
        #     rms^2 = int S(f) df,   S_vel = S_acc / (2*pi*f)^2
        # The previous code passed ``periods`` in as ``f``, so it used
        # omega = 2*pi*T instead of 2*pi/T and integrated dT instead of df.
        # the band edges are interpolated between two bins
        fq = np.r_[f1, f_all[(f_all > f1) & (f_all < f2)], f2]
        w2f = 2.0 * np.pi * fq
        i = np.clip(np.searchsorted(f_all, fq, side="right") - 1, 0, len(f_all) - 2)
        t = (fq - f_all[i]) / (f_all[i + 1] - f_all[i])
        amp = np.where(t == 0, p_all[:, i], (1 - t) * p_all[:, i] + t * p_all[:, i + 1])
        if output in ("ACC", "COUNTS"):
            vals = np.sqrt(np.trapezoid(amp, fq, axis=1))
        elif output == "VEL":
            vamp = amp / w2f ** 2
            vals = np.sqrt(np.trapezoid(vamp, fq, axis=1))
        else:
            vamp = amp / w2f ** 2
            damp = vamp / w2f ** 2
            vals = np.sqrt(np.trapezoid(damp, fq, axis=1))
        # "%.1f" is lossy below 0.05 Hz: (0.05, 0.1) and (0.06, 0.1) both
        # label as "0.1-0.1" and the second silently overwrites the first.
        # Keep the historical one-decimal label whenever it round-trips
        # exactly (all round-numbered bands, e.g. "1.0-20.0") and fall back
        # to a lossless one otherwise.
        rms_bands[f"{_band_label(fmin)}-{_band_label(fmax)}"] = vals

    bands = list(rms_bands.keys())
    data  = np.column_stack(list(rms_bands.values())) if bands else np.empty((len(times), 0))
    da_rms = xr_mod.DataArray(
        data, coords=[times, bands], dims=["times", "bands"], name="RMS"
    )
    out = da_rms.to_dataset()
    out.attrs["rms_unit"] = "counts" if counts else {"ACC": "m/s^2", "VEL": "m/s", "DISP": "m"}.get(output, output)
    return out


def psd_unit(ds):
    """Unit of a PSD Dataset of the psd step.

    ``"acceleration"`` (response removed, dB re 1 (m/s²)²/Hz) or ``"counts"``
    (dB re 1 count²/Hz). Files written before ``psd_response`` existed are
    acceleration.
    """
    return str(getattr(ds, "attrs", {}).get("psd_unit", "acceleration"))





def _morlet_wavelet(M, s, w=5.0):
    """L2-normalised complex Morlet for :func:`tfpws_stack`.

    Abscissa in samples, centre frequency ``w / (2*pi*s)`` cycles per sample,
    Gaussian sd *s* samples. *M* samples (odd).
    """
    x = np.arange(M) - (M - 1) / 2.0        # sample offsets from the centre
    wav = np.exp(1j * w * x / s) * np.exp(-0.5 * (x / s) ** 2)
    return wav / (np.pi ** 0.25 * np.sqrt(s))


def tfpws_stack(data, fs, freqmin, freqmax, power=2, nscales=20):
    r"""Scale-averaged phase-weighted stack (``stack_method = tfpws``).

    The phase coherence of a complex Morlet CWT (:math:`\omega_0 = 5`,
    *nscales* frequencies log-spaced in [*freqmin*, *freqmax*]) averaged over
    scales into one weight per lag, applied to the linear stack.

    An approximation of :footcite:t:`Schimmel2007`, which weights each
    time-frequency cell: a coherent band cannot be kept while an incoherent
    one at the same lags is suppressed. NaN rows must be removed first
    (:func:`stack` does).

    :param fs: sampling rate (Hz).
    :param power: exponent of the weight (``pws_power``).
    """
    from scipy.signal import fftconvolve

    N, T = data.shape
    W = 5.0
    freqs  = np.logspace(np.log10(freqmin), np.log10(freqmax), nscales)
    scales = W / (2.0 * np.pi * freqs / fs)

    phase_sum = np.zeros((nscales, T), dtype=complex)
    for trace in data:
        for k, s in enumerate(scales):
            M = max(int(10 * s), 3) | 1
            wav = _morlet_wavelet(M, s, w=W)
            coeffs = fftconvolve(trace, wav[::-1].conj(), mode="same")
            phase_sum[k] += np.exp(1j * np.angle(coeffs))

    coh    = np.abs(phase_sum) / N
    weight = coh.mean(axis=0) ** power
    return data.mean(axis=0) * weight

def stack(data, stack_method="linear", pws_timegate=10.0, pws_power=2,
          goal_sampling_rate=20.0, freqmin=1.0, freqmax=10.0,
          tfpws_nscales=20):
    """Stack CCFs (rows of *data*).

    ``linear``, ``pws`` or ``tfpws`` (:footcite:t:`Schimmel1997`,
    :footcite:t:`Schimmel2007`; method: :ref:`stacking_methods`).

    :param pws_timegate: smoothing of the PWS coherence (s), ``pws`` only.
    :param pws_power: exponent of the coherence weight (``pws``, ``tfpws``).
    :param goal_sampling_rate: sampling rate of *data* (Hz).
    :param freqmin, freqmax, tfpws_nscales: CWT scales, ``tfpws`` only.
    :returns: 1-D stack, or ``[]`` if every row is NaN.
    """
    if len(data) == 0:
        logger.debug("No data to stack.")
        return []
    data = data[~np.isnan(data).any(axis=1)]
    if len(data) == 0:
        return []
    if stack_method == "linear":
        corr = data.mean(axis=0)

    elif stack_method == "pws":
        import scipy.signal as ss
        corr = np.zeros(data.shape[1], dtype='f8')
        phasestack = np.zeros(data.shape[1], dtype='c8')
        for i in range(data.shape[0]):
            data[i] -= data[i].mean()
        for c in data:
            phase = np.angle(ss.hilbert(c))
            phasestack.real += np.cos(phase)
            phasestack.imag += np.sin(phase)
        coh = 1. / data.shape[0] * np.abs(phasestack)

        timegate_samples = max(1, int(pws_timegate * goal_sampling_rate))
        # running mean of the coherence, edges extended (np.convolve 'same'
        # crashed for a gate longer than the CCF and halved the coherence
        # near +-maxlag: 0.35x after **pws_power)
        from scipy.ndimage import uniform_filter1d
        coh = uniform_filter1d(coh, min(timegate_samples, len(coh)), mode="nearest")
        coh = np.power(coh, pws_power)
        for c in data:
            corr += c * coh
        corr /= data.shape[0]

    elif stack_method == "tfpws":
        corr = tfpws_stack(
            data, fs=goal_sampling_rate,
            freqmin=freqmin, freqmax=freqmax,
            power=pws_power, nscales=tfpws_nscales,
        )

    else:
        logger.warning(f"Unknown stack_method {stack_method!r}; falling back to linear.")
        corr = data.mean(axis=0)

    return corr

# Wiener filter helpers (moved from msnoise/wiener.py)

def odd_window(n):
    """Nearest odd window length >= 1 (an even box is not centred)."""
    n = max(1, int(round(n)))
    return n if n % 2 else n + 1


def find_segments_times(times, row_spacing, gap_threshold):
    """Split row indices into continuous segments based on actual timestamps.

    Splits on the real time axis:
    a missing span of at least *gap_threshold* between two data rows starts a
    new segment; shorter spans are bridged.

    :param times: sorted datetime64 array, one value per data row.
    :param row_spacing: nominal spacing between rows (``pd.Timedelta``-like).
    :param gap_threshold: minimum missing span that splits segments.
    :returns: list of integer index arrays into *times*.
    """
    import pandas as pd
    times = np.asarray(times, dtype="datetime64[ns]")
    if not len(times):
        return []
    missing = np.diff(times) - np.timedelta64(pd.Timedelta(row_spacing))
    split = np.flatnonzero(
        missing >= np.timedelta64(pd.Timedelta(gap_threshold))) + 1
    return np.split(np.arange(len(times)), split)


def wiener2d(im, size, noise=None):
    """Adaptive 2-D Wiener filter (as ``scipy.signal.wiener``).

    Centred odd box, reflected edges.

    Ported from asyates/alec-stable ``wiener.py``: the box is always odd
    (an even box in ``scipy.signal.wiener`` shifts the output by half a
    sample) and edges are padded by reflection instead of zeros, so the
    local mean is not pulled towards zero at segment/lag ends.

    :param im: 2-D array (times × lag).
    :param size: (M, N) box size, each made odd via :func:`odd_window`.
    :param noise: noise level; defaults to the mean local variance.
    """
    from scipy.ndimage import uniform_filter
    im = np.asarray(im, dtype=float)
    size = tuple(odd_window(s) for s in size)
    l_mean = uniform_filter(im, size, mode="reflect")
    l_var = uniform_filter(im * im, size, mode="reflect") - l_mean ** 2
    l_var = np.maximum(l_var, 0.0)  # round-off can make it slightly < 0
    if noise is None:
        noise = l_var.mean()
    with np.errstate(divide="ignore", invalid="ignore"):
        out = l_mean + (1.0 - noise / l_var) * (im - l_mean)
    # <= (not <): where l_var == noise the result is l_mean anyway, and it
    # avoids 0/0 on flat regions (l_var == noise == 0)
    return np.where(l_var <= noise, l_mean, out)


def wiener_filt(data, M, N, gap_threshold=None, mode="scipy", row_spacing=None,
                segment_by_time=False):
    """2-D Wiener filter of the (time × lag) CCFs, block by block.

    (:footcite:t:`Hadziioannou2011`). Rows on both sides of a gap (missing,
    all-NaN or partly NaN row) are never mixed; such rows are left as they are.

    :param data: Dataset with a ``CCF`` variable (times × taxis).
    :param M, N: window along time and lag.
    :param gap_threshold: shortest missing span that splits blocks (a
        duration with *row_spacing*; default half of it). Without
        *row_spacing*: a number of rows (default 1).
    :param mode: ``"scipy"`` (``scipy.signal.wiener``) or ``"adaptive"``
        (:func:`wiener2d`, needs *row_spacing*).
    :param row_spacing: nominal spacing of the rows (the CC step).
    :param segment_by_time: ``"scipy"`` mode: split on timestamps
        (:func:`find_segments_times`), for absent rather than NaN rows.
    :returns: copy of *data*, ``CCF`` filtered.
    """
    from scipy.signal import wiener as _wiener
    import xarray as xr
    import pandas as pd

    ccfs = data["CCF"]
    vals = ccfs.values
    # complete rows only: an all-NaN row is a gap, a partly NaN row too
    rows = np.flatnonzero(np.isfinite(vals).all(axis=1))
    if mode == "adaptive":
        if row_spacing is None:
            raise ValueError("wiener_filt mode='adaptive' requires row_spacing")
        filt = lambda arr: wiener2d(arr, (M, N))
    else:
        if segment_by_time and row_spacing is None:
            raise ValueError("segment_by_time=True requires row_spacing")
        filt = lambda arr: _wiener(arr, (M, N))
    if mode == "adaptive" or segment_by_time:
        if gap_threshold is None:
            gap_threshold = pd.Timedelta(row_spacing) / 2
        segments = [rows[seg] for seg in
                    find_segments_times(ccfs.times.values[rows], row_spacing,
                                        gap_threshold)]
    else:
        # legacy index mode: a jump of more than gap_threshold rows splits
        thr = 1 if gap_threshold is None else gap_threshold
        segments = np.split(rows, np.flatnonzero(np.diff(rows) > thr) + 1) \
            if len(rows) else []

    # Work on a single numpy array (one allocation) rather than two deep
    # DataArray/Dataset copies; peak memory is now ~2× CCF instead of ~3×.
    filtered_values = vals.copy()
    for segment in segments:
        if len(segment):
            filtered_values[segment, :] = filt(vals[segment, :])

    filtered_data = data.copy(deep=False)   # shallow: copies Dataset shell only
    filtered_data["CCF"] = xr.DataArray(
        filtered_values, coords=ccfs.coords, dims=ccfs.dims, attrs=ccfs.attrs
    )
    del filtered_values
    return filtered_data


def min_rows(min_coverage, expected):
    """Rows a stack needs: the fraction *min_coverage* of *expected*, at least 1.

    Rounded before the ceiling: 0.28 * 25 is 7.000000000000001 in floats.
    """
    return int(max(1, np.ceil(round(min_coverage * expected, 6))))


def resample_stack(dr, step, min_coverage=0.0, period=86400.0,
                   stack_method="linear", **stack_kwargs):
    """Stack of the CCFs of *dr* in consecutive windows of *step*.

    Labels at the end, on a grid from the epoch; for moving stacks whose window
    equals their step.

    :param min_coverage: Fraction of the expected CCFs (``step / period``)
        a label needs; fewer: dropped. 0 keeps a label with one CCF.
    :param period: Time of one CCF row (``corr_duration`` with keep_all, a
        day otherwise), in s.
    :param stack_method: ``linear``, ``pws`` or ``tfpws`` (:func:`stack`, which
        gets *stack_kwargs*).
    """
    import pandas as pd
    bins = dr.resample(times=step, label="right", closed="right", origin="epoch")
    xx = bins.mean(skipna=True)
    expected = pd.to_timedelta(step).total_seconds() / period
    if stack_method != "linear":
        for label, rows in bins.groups.items():
            ccfs = dr["CCF"].values[rows]
            ccfs = ccfs[~np.isnan(ccfs).any(axis=1)]
            if len(ccfs):
                xx["CCF"].loc[{"times": label}] = stack(ccfs, stack_method, **stack_kwargs)
    if min_coverage > 0:
        rows = dr["CCF"].notnull().any("taxis").astype(int)
        cnt = rows.resample(times=step, label="right", closed="right",
                            origin="epoch").sum()
        xx = xx.where(cnt >= min_rows(min_coverage, expected))
    return xx.dropna("times", how="all")


def rolling_mean_nan(arr: "np.ndarray", window: int, min_periods: int = 1,
                     rows=None) -> "np.ndarray":
    """O(N) NaN-aware rolling mean along axis 0 using cumulative sums.

    Drop-in replacement for xarray's ``rolling(times=W).mean()`` on a 2-D
    numpy array.  Complexity is O(N × F) regardless of *window* size:
    unlike xarray's default implementation which is O(N × W × F) when NaN
    handling forces a fallback from the cumsum fast-path.

    :param arr:         2-D array of shape ``(T, F)`` (time × taxis).
    :param window:      Rolling window size (number of time steps).
    :param min_periods: Minimum number of non-NaN values required to produce
                        a result; positions with fewer valid values yield NaN.
    :param rows:        compute only these rows (the others NaN).
    :returns:           Array of same shape and dtype as *arr*.
    """
    import numpy as np

    T, F = arr.shape

    # validity mask and value fill
    valid  = ~np.isnan(arr)                          # bool  (T, F)

    # window sums via cumulative sums, float64, by column blocks
    # float32 cumulative sums lose precision linearly with T (relative error
    # ~5e-4 after 35 000 rows); float64 is exact enough, and processing the
    # lag axis in blocks keeps the extra memory bounded.
    r = np.arange(T) if rows is None else np.asarray(rows, dtype=int)
    i1 = r + 1
    i0 = np.maximum(0, i1 - window)
    rdt = np.result_type(arr.dtype, np.float32)
    result = (np.empty((T, F), dtype=rdt) if rows is None
              else np.full((T, F), np.nan, dtype=rdt))
    block = max(1, int(64 * 2**20 // (8 * (T + 1))))   # ~64 MB per block
    for c0 in range(0, F, block):
        c1 = min(F, c0 + block)
        v = valid[:, c0:c1]
        cv = np.zeros((T + 1, c1 - c0), dtype=np.float64)
        np.copyto(cv[1:], arr[:, c0:c1], where=v)      # NaN -> 0, in place
        np.cumsum(cv[1:], axis=0, out=cv[1:])
        cc = np.zeros((T + 1, c1 - c0), dtype=np.int32)
        np.cumsum(v, axis=0, out=cc[1:])
        win_val = cv[i1] - cv[i0]
        win_cnt = cc[i1] - cc[i0]
        del cv, cc
        with np.errstate(invalid="ignore", divide="ignore"):
            blk = np.where(win_cnt >= min_periods,
                           win_val / np.where(win_cnt > 0, win_cnt, 1), np.nan)
        result[r, c0:c1] = blk
        del win_val, win_cnt, blk
    del valid
    return result.astype(arr.dtype, copy=False)


def rolling_stack(arr: "np.ndarray", window: int,
                  stack_method: str = "linear",
                  min_periods: int = 1,
                  rows=None,
                  **stack_kwargs) -> "np.ndarray":
    """Rolling stack over axis 0 (time).

    ``linear`` by a NaN-aware running mean, ``pws``/``tfpws`` window by window
    (:func:`stack`).

    :param window: rows per stack.
    :param min_periods: fewer valid rows give NaN.
    :param rows: compute only these rows (the ones the
        ``mov_sample`` keeps), the others are NaN.
    :param stack_kwargs: passed to :func:`stack`.
    """
    import numpy as np

    if stack_method == "linear":
        return rolling_mean_nan(arr, window, min_periods, rows=rows)

    T, F = arr.shape
    result = np.full_like(arr, np.nan)

    for i in (range(T) if rows is None else rows):
        start = max(0, i - window + 1)
        window_data = arr[start:i + 1]
        # Drop whole-trace NaN rows (days with no data)
        valid_rows = ~np.all(np.isnan(window_data), axis=1)
        window_valid = window_data[valid_rows]
        if len(window_valid) < min_periods:
            continue
        result[i] = stack(window_valid, stack_method=stack_method, **stack_kwargs)

    return result
