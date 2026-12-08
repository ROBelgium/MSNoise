"""Signal processing used by the workers: stacking, gaps, wavelets, PSD.

- stacking: :func:`stack` (linear, phase-weighted ``pws``, time-frequency
  ``tfpws``), :func:`rolling_stack` (moving stacks), :func:`wiener_filt`
  (2-D Wiener denoising of the CCF image)
- preprocessing helpers: :func:`winsorizing`, :func:`getGaps`,
  :func:`check_and_phase_shift`, :func:`make_same_length`,
  :func:`preload_instrument_responses`
- wavelet coherence (WCT): :func:`xwt`, :func:`apply_wct`,
  :func:`compute_wct_dtt`, :func:`get_wct_avgcoh`
- coherence and windows: :func:`getCoherence`, :func:`get_window`,
  :func:`nextpow2`
- PSD RMS: :func:`psd_rms`, :func:`psd_df_rms`

The cross-correlation itself and MWCS are in :mod:`msnoise.core.compute`.
"""

__all__ = [
    "check_and_phase_shift",
    "compute_wct_dtt",
    "wct_independent_frequencies",
    "find_segments",
    "find_segments_times",
    "getCoherence",
    "getGaps",
    "get_preprocessed_stream",
    "get_wavelet_type",
    "get_wct_avgcoh",
    "get_window",
    "make_same_length",
    "nextpow2",
    "odd_window",
    "preload_instrument_responses",
    "prepare_abs_positive_fft",
    "psd_df_rms",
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
]

import copy
import glob
import logging
import math
import os
import warnings

import numpy as np
import pandas as pd

from .config import get_config

logger = logging.getLogger(__name__)


def validate_stack_data(dataset, stack_type="reference"):
    """Validates stack data before processing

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

# ============================================================


def nextpow2(x):
    """
    Returns the next power of 2 of `x`.

    :type x: int
    :param x: any value

    :rtype: int
    :returns: the next power of 2 of `x`
    """

    return np.ceil(np.log2(np.abs(x)))



def whiten_ccf(data, taxis, fs, freqmin, freqmax, smooth=0.1, mute=None):
    """Whiten correlation functions before a dv/v measurement.

    Each trace (row) is divided, in the frequency domain, by its own
    amplitude spectrum smoothed over ``smooth * (freqmax - freqmin)`` Hz,
    and band-limited to ``[freqmin, freqmax]`` with cosine edges of the same
    width. The operator is real and positive (zero phase): delays and
    dilations are kept, only the spectral shape is removed. MWCS and WCT
    then see a flat spectrum (no leakage of a spectral peak into other
    frequencies, which biases dt towards 0), and stretching no longer reads
    a change of the noise spectrum as a dilation (Zhan et al. 2013).

    :param data: 1-D trace or 2-D array (one trace per row) on *taxis*.
        Rows with NaN are returned unchanged.
    :param taxis: Lag axis (s), zero lag in the middle.
    :param fs: Sampling rate (Hz).
    :param freqmin: Low end of the measurement band (Hz).
    :param freqmax: High end of the measurement band (Hz).
    :param smooth: Smoothing width and edge width, as a fraction of the band.
    :param mute: For single-station correlations: lags ``|lag| < mute`` (s)
        are muted first (cosine ramp over ``min(mute, 2 / freqmin)`` s,
        ending at *mute*), so that the zero-lag peak (source and instrument
        spectrum, not coda) neither sets the spectrum nor rings into the
        lag window. Keep *mute* at or before the start of the lag window.
        ``None``: whole trace (cross-correlations).
    :returns: Array of the shape of *data*.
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


def check_and_phase_shift(trace, pad_seconds=10.0):
    """Shift a trace by a fraction of a sample so its samples fall on
    whole multiples of ``delta`` (needed before merging and decimating).

    The shift is a phase rotation in the frequency domain. To keep the chunk
    intact (amplitude, offset, edges) for the merge that follows:

    * the linear trend is removed before and put back after (shifted too),
      so offsets between chunks are kept;
    * the ends are extended by odd reflection (*pad_seconds*, at most the
      trace length) instead of tapered, so the FFT sees no jump at the edges
      and there is no amplitude notch at the joins between chunks.

    Works in place and returns the trace. Traces of any length are shifted.

    :param pad_seconds: padding (odd reflection) at each end (s).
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
    k = np.arange(npts, dtype=float)
    # least-squares line in closed form (np.polyfit builds a Vandermonde
    # matrix and an SVD: 0.25 s for a day at 40 Hz, most of the shift)
    km = (npts - 1) / 2.0
    xm = x.mean()
    slope = np.dot(k - km, x - xm) / (npts * (npts ** 2 - 1) / 12.0)
    offset = xm - slope * km
    resid = x - (slope * k + offset)
    pad = int(min(npts - 1, max(1, round(pad_seconds * trace.stats.sampling_rate))))
    # odd extension: value and slope continuous at both ends (an even
    # mirror leaves a slope kink that rings over a few samples)
    xp = np.concatenate((2 * resid[0] - resid[pad:0:-1], resid,
                         2 * resid[-1] - resid[-2:-pad - 2:-1]))
    n = next_fast_len(xp.size)
    spec = sf.rfft(xp, n=n)
    freqs = sf.rfftfreq(n, d=trace.stats.delta)
    spec *= np.exp(1j * 2. * np.pi * freqs * dt)
    shifted = sf.irfft(spec, n=n)[pad:pad + npts]
    # x(t + dt): the trend moves by dt / delta samples
    trace.data = shifted + slope * (k + dt / trace.stats.delta) + offset
    trace.stats.starttime += dt
    return trace



def getGaps(stream, min_gap=None, max_gap=None):
    """Gaps and overlaps between consecutive traces of the same id, like
    :meth:`obspy.core.stream.Stream.get_gaps` but without printing.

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



def _ramn(trace, params):
    """Running absolute mean normalisation (RAMN), :footcite:t:`Bensen2007` §2.1.

    Divides the trace by the running mean of its absolute value over a
    centred window of ``2*half_win + 1`` samples, where ``half_win`` is
    ``params.cc.ramn_window`` (seconds) times ``params.cc.cc_sampling_rate``.
    A window of a single sample reduces to one-bit (sign) normalisation.

    If ``params.cc.ramn_eqfilt`` is set to ``"fmin,fmax"`` (Hz), the running
    mean is computed on a copy of the trace bandpassed to the earthquake
    band and the weights are applied to the raw trace (Bensen et al. 2007,
    eq. 2), which strongly down-weights earthquake/coda intervals. The
    earthquake-band filter is zero-phase so the weights stay aligned with
    the events.

    Edges use a shrunk window (only the available samples); windows with a
    near-zero mean are left unnormalised (guard against division by zero).
    """
    import scipy.signal
    fs = float(params.cc.cc_sampling_rate)
    half_win = int(round(float(params.cc.ramn_window) * fs))
    src = trace
    eqfilt = str(getattr(params.cc, "ramn_eqfilt", "") or "")
    if eqfilt.count(",") == 1:
        fmin, fmax = (float(v) for v in eqfilt.split(","))
        if 0.0 < fmin < fmax < 0.5 * fs:
            sos = scipy.signal.butter(4, [fmin, fmax], btype="band", fs=fs,
                                      output="sos")
            # zero-phase: the weights must stay aligned with the event
            # (a causal filter delayed them by ~ one period)
            src = scipy.signal.sosfiltfilt(sos, trace)
    absx = np.abs(src)
    n = absx.shape[0]
    if half_win < 1:
        r = absx  # one-sample window: normalise by |d| itself (one-bit)
    else:
        # O(n) running mean via cumulative sum; edges shrink the window
        c = np.concatenate(([0.0], np.cumsum(absx)))
        idx = np.arange(n)
        lo = np.maximum(idx - half_win, 0)
        hi = np.minimum(idx + half_win + 1, n)
        r = (c[hi] - c[lo]) / (hi - lo)
    # zero guard relative to the trace level: an absolute 1e-12 left quiet
    # stretches of response-corrected data (m/s, ~1e-9) unnormalised
    _floor = 1e-6 * np.median(r[r > 0]) if np.any(r > 0) else 1.0
    r = np.where(r < _floor, 1.0, r)
    return trace / r


def day_windows(stream, day, corr_duration, overlap, dt):
    """Windows of the CC step: ``corr_duration`` s (exactly
    ``corr_duration / dt`` samples), every ``corr_duration · (1 - overlap)``
    s from 00:00 of *day*, the last one ending before the next midnight.

    :meth:`obspy.core.stream.Stream.slide` starts at the first sample: a day
    whose data start at 03:17 (or at 00:00:00.05) had every window and
    label shifted. Windows without data are skipped.
    """
    from obspy import UTCDateTime
    day0 = UTCDateTime(str(day))
    step = corr_duration * (1 - overlap)
    n = int(np.floor((86400.0 - corr_duration) / step + 1e-9)) + 1
    for k in range(n):
        t0 = day0 + k * step
        w = stream.slice(t0, t0 + corr_duration - dt, nearest_sample=False)
        if len(w):
            yield w


def winsorizing(data, params, input="timeseries", nfft=0):
    """Clip or normalise a 2-D data array in the time or frequency domain.

    Supports one-shot sign-clipping (``winsorizing == -1``), RMS-based
    clipping (``winsorizing > 0``, clip at N x RMS) and running absolute
    mean normalisation (``winsorizing == -2``, see :func:`_ramn`).  When
    *input* is ``"fft"`` the array is temporarily transformed back to the
    time domain, processed, then re-transformed.

    :param data: 1-D or 2-D array of shape ``(n_traces, n_samples)``.
    :param params: MSNoise params object; must expose ``params.cc.winsorizing``.
    :param input: ``"timeseries"`` (default) or ``"fft"``.
    :param nfft: FFT length used when *input* is ``"fft"``; ignored otherwise.
    :returns: Processed array (same shape as input).
    """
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
        # NOTE: the array is nfft long while the trace is only npts long, so
        # the trailing zero-padding slightly dilutes the RMS below and makes
        # the clip threshold marginally tighter than the clip_after_whiten=N
        # path.  next_fast_len keeps nfft/npts under ~1.05, so the effect is
        # under ~2.5 % on the threshold.
        data = np.real(sf.ifftn(data, [nfft, ], axes=[1, ]))
    for i in range(data.shape[0]):
        if params.cc.winsorizing == -1:
            np.sign(data[i], data[i])  # inplace
        elif params.cc.winsorizing == -2:
            data[i] = _ramn(data[i], params)
        elif params.cc.winsorizing != 0:
            rms = data[i].std() * params.cc.winsorizing
            np.clip(data[i], -rms, rms, data[i])  # inplace
    if input == "fft":
        data = sf.fftn(data, [nfft, ], axes=[1, ])
    if input1D:
        data = data[0]
    return data



def get_window(window="boxcar", half_win=3):
    """Return a normalised complex smoothing window for MWCS processing.

    :param window: ``"boxcar"`` (default) or ``"hanning"``.
    :param half_win: Half-width in samples (full window = ``2*half_win+1``).
    :returns: Complex numpy array of length ``2*half_win+1``, sum-normalised.

    .. note::

        The normalisation used to be ``w / window_len``, which sum-normalises
        a boxcar but leaves a Hann window summing to about 0.45.  The
        constant cancels exactly in the MWCS coherence (numerator and
        denominator are smoothed with the same window) and in the
        origin-forced WLS slope and its error, so this is a consistency fix
        with :func:`~msnoise.core.compute.smooth`, not a numerical change.
    """
    import scipy.signal
    window_len = 2 * half_win + 1
    if window == "boxcar":
        w = scipy.signal.windows.boxcar(window_len).astype("complex")
    else:
        w = scipy.signal.windows.hann(window_len).astype("complex")
    return w / w.sum()



def getCoherence(dcs, ds1, ds2):
    """Compute cross-coherence between two spectra.

    :param dcs: Cross-spectrum magnitudes (1-D array, length *n*).
    :param ds1: Auto-spectrum of signal 1 (1-D array, length *n*).
    :param ds2: Auto-spectrum of signal 2 (1-D array, length *n*).
    :returns: Complex coherence array of length *n*, clipped to ``|coh| <= 1``.
    """
    n = len(dcs)
    coh = np.zeros(n).astype("complex")
    valids = np.argwhere(np.logical_and(np.abs(ds1) > 0, np.abs(ds2) > 0))
    coh[valids] = dcs[valids] / (ds1[valids] * ds2[valids])
    coh[coh > (1.0 + 0j)] = 1.0 + 0j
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

# ============================================================


def smoothCFS(cfs, scales, dt, ns, nt):
    """Smooth CWT coefficients along both time and scale axes.

    Time-axis smoothing is a Gaussian applied in the Fourier domain, with a
    width proportional to the (dt-normalised) scale of *that* row.  Scale-axis
    smoothing is a length-``ns`` moving average across rows.  Port of MATLAB
    ``wcoherence``'s ``smoothCFS``; the smoothing needed for a meaningful
    wavelet coherence is discussed by :footcite:t:`TorrenceWebster1999` and
    :footcite:t:`Grinsted2004`.

    With ``exp(-nt·(s/dt)²·ω²)`` in the Fourier domain the time smoothing is
    a Gaussian of standard deviation ``sqrt(2·nt)·s`` (Torrence & Webster
    use ``s``, i.e. ``nt = 0.5``); the scale smoothing is a boxcar of ``ns``
    rows of the log grid (``wct_ns_octaves × wct_vpo``: a fixed width in
    octaves at every frequency), with reflected edges.

    :param cfs: CWT coefficient array, shape ``(n_scales, n_times)``.
    :param scales: 1-D array of wavelet scales.
    :param dt: Sampling interval in seconds.
    :param ns: Width of the moving average across scales, in rows (may be
        fractional; ≤ 1: none).
    :param nt: Gaussian width parameter along time.
    :returns: Smoothed coefficient array, same shape as *cfs*.
    """
    import scipy.fft as sf
    N = cfs.shape[1]
    # zero padding beyond 4 standard deviations of the widest Gaussian: the
    # FFT convolution must not wrap one end of the lag axis onto the other
    # (it mixed +maxlag into -maxlag, where the delays have opposite signs)
    sig_max = np.sqrt(2.0 * float(nt)) * float(np.max(scales)) / dt
    npad = sf.next_fast_len(int(N + 4 * sig_max) + 1, real=True)
    normscales = (np.asarray(scales, float) / dt).reshape(-1, 1)
    # all rows at once; a real input (the powers) takes the real FFT
    if np.iscomplexobj(cfs):
        omega = 2 * np.pi * sf.fftfreq(npad)
        F = np.exp(-nt * normscales ** 2 * omega[None, :] ** 2)
        cfs = sf.ifft(F * sf.fft(cfs, npad, axis=1), axis=1)[:, :N]
    else:
        omega = 2 * np.pi * sf.rfftfreq(npad)
        F = np.exp(-nt * normscales ** 2 * omega[None, :] ** 2)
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
            cfs = (convolve1d(cfs.real, ker, axis=0, mode="reflect")
                   + 1j * convolve1d(cfs.imag, ker, axis=0, mode="reflect"))
        else:
            cfs = convolve1d(cfs, ker, axis=0, mode="reflect")
    return cfs




# ── Wavelet classes and CWT ──────────────────────────────────────────────────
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

    # NOTE: a ``smooth()`` method used to live here.  Nothing called it — the
    # WCT pipeline uses the standalone :func:`smoothCFS` — and it silently
    # degraded to a no-op scale smoothing for any f0 != 6, because deltaj0 is
    # only tabulated for f0 = 6 and is -1 otherwise.  Removed.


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
    psi_ft_bar = ((sj_col * ftfreqs[1] * N) ** 0.5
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
    elif name == "Paul":
        return _Paul(int(param))
    elif name == "DOG":
        return _DOG(int(param))
    elif name == "MexicanHat":
        if len(wavelet_type) == 2 and int(param) != 2:
            logger.warning(
                "get_wavelet_type: MexicanHat is DOG with m=2; the requested "
                "parameter %s is ignored. Use ('DOG', %s) instead.",
                wavelet_type[1], wavelet_type[1])
        return _MexicanHat()



def wct_frequencies(freqmin, freqmax, vpo=8):
    """WCT frequency grid: *vpo* frequencies per octave, log-spaced from
    *freqmax* down to *freqmin* (both included), as MATLAB ``wcoherence`` and
    :footcite:t:`Mao2020`.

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
    """Pre-compute the CWT and smoothed power of the **reference** trace.

    Call this once for a fixed reference waveform (Mode A), then pass the
    returned tuple to :func:`apply_wct` for each current-day trace.  This
    avoids recomputing ``cwt_reference`` and ``smoothCFS(power_ref)`` — the
    two most expensive operations — on every iteration of the time loop.

    :param trace_ref: Reference signal (1-D numpy array).
    :param fs: Sampling frequency in Hz.
    :param ns: Width of the scale smoothing, in octaves (``wct_ns_octaves``).
    :param nt: Time smoothing: Gaussian of standard deviation
        √(2·nt) × scale (0.25, as MATLAB ``wcoherence``).
    :param vpo: Voices (frequencies) per octave of the grid.
    :param freqmin: Lowest frequency of interest (Hz).
    :param freqmax: Highest frequency of interest (Hz).
    :param mother: Wavelet instance from :func:`get_wavelet_type`.
        If ``None``, defaults to ``_Morlet(6)``.
    :returns: an opaque tuple to pass to :func:`apply_wct` (it carries the
        smoothing, so :func:`apply_wct` uses the same).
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
    # (compute_wct_dtt, lagmap)
    sgn = 1.0 if np.nansum(meas * t_ref[None, :]) >= 0 else -1.0
    lagmap = np.where(np.isfinite(meas), meas / (sgn * eps0), t_ref[None, :] / kappa)
    return (cwt_ref, cfs1, scales_col, freqs, coi, invscales, dt, freqlim,
            mother, rows, nt, kappa, lagmap)


def wct_kappa(ref_wct_data):
    """Calibration :math:`\\kappa(f, t)` of a prepared reference
    (:func:`prepare_ref_wct`), ``(n_freqs, n_lags)``: the delay of a dv/v
    measured at lag :math:`t` is that of the effective lag
    :math:`t / \\kappa`. Pass it to :func:`compute_wct_dtt` (``kappa=``)."""
    return ref_wct_data[11]


def wct_lagmap(ref_wct_data):
    """Effective lag of each sample of a prepared reference
    (:func:`prepare_ref_wct`), ``(n_freqs, n_lags)``, in s: the delay that a
    dv/v of 1 gives at that sample (measured on the reference stretched by
    1e-4, no smoothing along the lags). It departs from :math:`t/\\kappa`
    with the reference (its instantaneous frequency): a misfit proportional
    to dv/v, the same for every current trace. Pass it to
    :func:`compute_wct_dtt` (``lagmap=``) so that the dt/t errors leave it
    out."""
    return ref_wct_data[12]


def apply_wct(ref_wct_data, trace_current):
    """Compute WCT for one current-day trace given pre-computed reference data.

    Implements the wavelet cross-spectrum following :footcite:t:`Grinsted2004`.
    The time-delay ``WXdt = phase(WXspec) / (2πf)`` follows
    :footcite:t:`Mao2020` (their eq. 1). The smoothing is the one given to
    :func:`prepare_ref_wct`.

    :param ref_wct_data: Tuple returned by :func:`prepare_ref_wct`.
    :param trace_current: Current-day signal (1-D numpy array, same length as ref).
    :returns: ``(WXamp, WXspec, WXangle, Wcoh, WXdt, freqs, coi)``

    ``WXdt`` is the phase divided by :math:`2\\pi f` (known modulo
    :math:`1/f`). It is the delay of a dv/v at the effective lag
    :math:`t / \\kappa(f, t)`, not at :math:`t` (:func:`wct_kappa`), which
    :func:`compute_wct_dtt` fits against.
    """
    (cwt_ref, cfs1, scales_col, freqs, coi, invscales, dt, freqlim,
     mother, rows, nt, kappa, _lagmap) = ref_wct_data
    trace_current = np.asarray(trace_current, dtype=float)
    nonfinite = not np.isfinite(trace_current).all()
    if nonfinite:          # no measurement: NaN coherence and delays below
        trace_current = np.where(np.isfinite(trace_current), trace_current, 0.0)
    x_cur = np.transpose(trace_current)
    nx = np.size(trace_current)
    # ``freqs=freqlim`` overrides dj/s0/J inside _cwt, so they are unused here.
    # The mother wavelet MUST be the same one used for the reference: the
    # scales are derived as 1/(mother.flambda()*f), so a mismatch would make
    # cwt_ref and cwt_cur live on different scale grids.
    cwt_cur, _, _, _, _, _ = _cwt(
        x_cur, dt, 1.0 / 12, -1, -1, mother, freqs=freqlim)
    # Recompute invscales for current length (same as ref if length unchanged)
    inv_cur = np.kron(np.ones((1, nx)), 1.0 / scales_col)
    power_cur = inv_cur * abs(cwt_cur) ** 2
    crossCFS_raw = cwt_ref * np.conj(cwt_cur)
    WXamp = abs(crossCFS_raw)
    cross_spectrum = (inv_cur * crossCFS_raw).astype(complex)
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


def xwt(trace_ref, trace_current, fs, ns=0.6, nt=0.25, vpo=8,
        freqmin=0.1, freqmax=8.0, wavelet_type=("Morlet", 6.), return_kappa=False,
        return_lagmap=False):
    """Wavelet Coherence Transform (WCT) between two time series
    (:footcite:t:`Grinsted2004`; traveltime estimation: :footcite:t:`Mao2020`).

    Convenience wrapper around :func:`prepare_ref_wct` + :func:`apply_wct`.
    Use those two functions directly in hot loops (Mode A fixed-REF) to avoid
    recomputing the reference CWT on every call.

    :param trace_ref: Reference signal (1-D array).
    :param trace_current: Current signal (1-D array, same length).
    :param fs: Sampling frequency in Hz.
    :param ns: Scale smoothing width, in octaves.
    :param nt: Time smoothing (Gaussian σ = √(2·nt) × scale).
    :param vpo: Voices (frequencies) per octave (:func:`wct_frequencies`).
    :param freqmin: Lowest frequency of interest (Hz).
    :param freqmax: Highest frequency of interest (Hz).
    :param wavelet_type: ``(name, param)`` tuple passed to :func:`get_wavelet_type`.
    :param return_kappa: Also return the calibration :func:`wct_kappa`.
    :param return_lagmap: Also return the lag map :func:`wct_lagmap`.
    :returns: ``(WXamp, WXspec, WXangle, Wcoh, WXdt, freqs, coi)``, plus
        ``kappa`` with *return_kappa*, then ``lagmap`` with *return_lagmap*.
    """
    mother = get_wavelet_type(wavelet_type)
    ref_data = prepare_ref_wct(trace_ref, fs, ns, nt, vpo,
                               freqmin, freqmax, mother)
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
    """Factor of the regression error of *n* samples of WCT delays at *f*
    (sampling rate *fs*): :math:`\\sqrt{\\min(k, n)\\,N/(N-1)}`,
    :math:`k = \\tau f_s` samples per independent one, :math:`N = n/k`
    independent samples (at least 1.5). The first term: correlated samples;
    the second: the residuals of :math:`N` independent samples
    underestimate their scatter by :math:`(N-1)/N` (a window of a few
    periods at low frequency)."""
    k = WCT_TAU_PERIODS * np.sqrt(1.0 + 4.0 * float(nt)) / f * fs
    N = max(n / k, 1.5)
    return float(np.sqrt(min(k, n) * N / (N - 1.0)))

#: One independent frequency per this width in ln(f) for the band average of
#: WCT dt/t (Morlet, ω0 = 6; same calibration).
WCT_LNF_INDEPENDENT = 0.46

_WCT_NULL_CACHE = {}


def _wct_null_rho(freqs, ns_rows, nt, fs, f1, f2):
    """Null model of the smoothed WCT cross-spectrum :math:`S` when the
    current trace is noise independent of the reference (both white over
    the band): :math:`S` is circular Gaussian. Morlet (:math:`\\omega_0 = 6`,
    scale :math:`s`): :math:`W_x W_y^*/s` at rows *a*, *b* has covariance
    :math:`\\frac{2}{A}e^{-\\omega_0^2 (s_a-s_b)^2/A} e^{-\\Delta^2/A}`,
    :math:`A = s_a^2 + s_b^2`; the time smoothing (Gaussians of sd
    :math:`\\sqrt{2 n_t}\\,s`) turns the last factor into
    :math:`(1+4n_t)^{-1/2} e^{-\\Delta^2/2V}`, :math:`V = A(1/2 + 2n_t)`;
    the scale smoothing (boxcar of *ns_rows* rows, reflected edges, as
    :func:`smoothCFS`) sums these over rows.

    Returns ``(rho, K, c1, c2)``: the correlation of :math:`S` at rows
    *f1*, *f2* for lag differences ``k / fs``, ``k = -K..K`` (``None``
    below 0.01), and the expected coherence :math:`E[R^2]` of each row
    (variance of :math:`S` over the product of the smoothed powers)."""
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
    """p-value of the phase consistency of one time step: the probability
    that a current trace independent of the reference agrees as well with
    one dt/t in ``±maxdtt``.

    *fits*: ``(t, delay, coh, row, idx)`` per frequency fitted (effective
    lags, delays, coherence :math:`R^2`, row of *freqs*, lag indices).
    Score: the coherency :math:`\\gamma = R e^{i 2\\pi f \\delta t}` (the
    normalised cross-spectrum) projected on the phase of one dt/t,
    :math:`Z(m) = \\sum_f a_f \\sum_i R_i \\cos 2\\pi f (\\delta t_i - m t_i)`,
    :math:`a_f = \\overline{R^2_f}\\,/\\,E_0[R^2_f]\\,/\\sqrt{n_f E_0[R^2_f]}`
    (:math:`n_f` lags; frequencies more coherent than noise count more,
    about alike on noise). For an independent current trace,
    :math:`\\gamma` is circular Gaussian with the correlation
    :math:`\\rho` and the coherence :math:`E_0[R^2]` of
    :func:`_wct_null_rho`, so the variances of :math:`Z(m)` and
    :math:`Z'(m)` follow, with no free constant:
    :math:`\\frac12 \\mathrm{Re}\\sum_{ij} c_i c_j^* \\rho_{ij}
    \\sqrt{E_0 R_i^2\\, E_0 R_j^2}`, :math:`c_i = a_f e^{-i 2\\pi f m t_i}`
    (:math:`\\times 2\\pi f t_i` for :math:`Z'`). The magnitude weights are
    :math:`R` itself: a weight that is a nonlinear function of :math:`R`
    (as :math:`\\sqrt{R^2/(1-R^2)}` of the fit) correlates with the
    alignment of neighbouring phases and inflates the variance (×1.5 on
    noise). The maximum :math:`u` of
    :math:`Z/\\sigma_Z` over :math:`m` is tested with the Rice formula,
    :math:`p = Q(u) + \\frac{2\\,maxdtt}{2\\pi}\\sqrt{\\lambda_2}\\,e^{-u^2/2}`,
    :math:`\\lambda_2 = \\sigma_{Z'}^2/\\sigma_Z^2` at the maximum."""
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

    def score(m):
        return sum(np.cos(py[None, :] - m[:, None] * pt[None, :]) @ k
                   for py, pt, k, _, _ in terms)

    # grid (16 steps per wrap at fmax), then a finer one around its maximum
    step = 1.0 / (16 * fmax * tmax)
    grid = np.arange(-M, M + step / 2, step)
    m0 = grid[np.argmax(score(grid))]
    fine = np.clip(m0 + np.linspace(-step, step, 9), -M, M)
    zf = score(fine)
    m_hat, Zmax = fine[np.argmax(zf)], float(zf.max())

    # null variance of Z and Z' at m_hat, by FFT over the lags
    lo = min(int(idx.min()) for *_, idx in terms)
    hi = max(int(idx.max()) for *_, idx in terms)
    n = hi - lo + 1
    Kmax = max(_wct_null_rho(freqs, ns * vpo, nt, fs, r, r)[1] for *_, r, _ in terms)
    nfft = _sfft.next_fast_len(n + Kmax + 1)
    spec = []
    for (py, pt, k, r, idx), a_f in zip(terms, af):
        a = np.zeros((2, n), complex)
        ph = a_f * np.exp(1j * m_hat * pt) / np.sqrt(len(k))   # k sqrt(E0 R^2) / R
        a[0, idx - lo] = ph
        a[1, idx - lo] = pt * ph
        spec.append(_sfft.fft(a, nfft, axis=1))
    var = np.zeros(2)
    for i in range(len(terms)):
        for j in range(i, len(terms)):
            rho, K, _, _ = _wct_null_rho(freqs, ns * vpo, nt, fs, terms[i][3], terms[j][3])
            if rho is None:
                continue
            x = _sfft.ifft(spec[i] * np.conj(spec[j]), axis=1)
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
    """Number of independent frequencies of a Morlet (ω0 = 6) WCT between
    *fmin* and *fmax* (at least 1): :math:`\\ln(f_{max}/f_{min}) / \\Delta`,
    :math:`\\Delta = \\sqrt{0.46^2 + (n_s \\ln 2)^2}`.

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
    """Slope through the origin of *y* against *t*, weights *w* (1/σ):
    least squares or Huber IRLS; returns ``(slope, standard error)``.
    *u*: lags of the error residuals :math:`y - m u` (default *t*)."""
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
        for _ in range(huber_iter):
            h = _huber_factor(np.sqrt(w2) * (yy - m * tt), valid)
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
    """Slope of the delays *y* (s) against *t* at frequency *f*, fitted on the
    phase circle: maximise :math:`J(m) = \\sum w^2 \\cos 2\\pi f (y - m t)`
    over :math:`|m| \\le` *maxdtt*. A delay beyond half a period, wrapped by
    the WCT, still fits, as long as the coherence holds (a delay of more
    than 1–2 periods decorrelates the waveforms).

    Two candidates: the maximum nearest *m_start* (Newton from it; the
    straight-line estimate) and the global one (grid, 8 steps per wrap, then
    Newton). The global one is kept only if :math:`J` is higher by more than
    *z_jump* noise standard deviations of the difference,
    :math:`\\sqrt{\\sum w^4}` times *infl* (correlated samples): at low
    coherence noise makes many maxima of similar height, the straight-line
    one is the safe choice there. *z_jump* = 1 is empirical (synthetics and
    one dataset). *u*: lags of the error residuals :math:`y - m u` (default
    *t*). NaN when the maximum is within one grid step of
    ±*maxdtt*, or when the mean cosine of the residual phases is below half
    the mean :math:`\\sqrt{R^2}` of *coh* (an alias of a dv/v beyond
    *maxdtt*).
    Returns ``(slope, sandwich standard error)``."""
    k2 = w ** 2
    om = 2 * np.pi * f
    tmax = np.max(np.abs(t))
    if not maxdtt:
        maxdtt = 0.5 / (f * tmax)            # one wrap over the window

    def J(m):
        return np.cos(om * (y[None, :] - np.atleast_1d(m)[:, None] * t[None, :])) @ k2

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
    m_g = newton(float(grid[np.argmax(J(grid))]))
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


def compute_wct_dtt(freqs, tvec, WXamp, Wcoh, delta_t, lag_min=5, coda_cycles=20,
                    mincoh=0.5, maxdtt=0.02, min_nonzero=0.25, freqmin=0.1,
                    freqmax=2.0, sides="both", nt=0.25, fit="phasor", width=0.0,
                    kappa=None, lagmap=None, pmax=0.05, ns=0.6):
    """Compute dv/v and associated errors from WCT results following
    :footcite:t:`Mao2020`.

    For each frequency band, fits ``delta_t(t) = -(dv/v) * t`` through the
    origin with log-amplitude (their eq. 3–4) and coherence weights, robustly
    by default (see Weights below).


    :param freqs: Frequency values from the WCT.
    :param tvec: Time axis.
    :param WXamp: Cross-wavelet amplitude array (freqs × taxis).
    :param Wcoh: Wavelet coherence array (freqs × taxis).
    :param delta_t: Time delay array (freqs × taxis).
    :param lag_min: Start of the coda window (s); each frequency starts one
        period later, so that its wavelet lies in the coda.
    :param coda_cycles: Minimum length of the lag window, in periods of
        each frequency.
    :param width: Length of the lag window in seconds (at least
        *coda_cycles* periods); 0: *coda_cycles* periods only.
    :param kappa: Calibration of the reference (:func:`wct_kappa`),
        ``(n_freqs, n_lags)``: the delays are fitted against the effective
        lags :math:`t/\\kappa`. ``None``: the lags themselves.
    :param lagmap: Effective lag of each sample (:func:`wct_lagmap`),
        ``(n_freqs, n_lags)``, for the error (below). ``None``: the fitted
        lags.
    :param mincoh: Minimum coherence threshold.
    :param maxdtt: Largest ``abs(dt/t)`` (fraction), as ``mwcs_dtt.dtt_maxdtt``
        for MWCS: the search range of the phasor fit; for the straight-line
        fits, points with a larger ``abs(dt / t)`` are left out; ``None``: no limit. Relative to
        the lag, so early and late lags are judged alike for a given dv/v.
    :param min_nonzero: Minimum fraction of valid (non-zero weight) samples required.
    :param freqmin: Lower frequency bound for regression.
    :param freqmax: Upper frequency bound for regression.
    :param nt: Time smoothing of the WCT (``wavelet.wct_nt``), for the error.
    :param fit: ``"auto"`` (default): ``"phasor"`` at the frequencies where a
        delay within *maxdtt* can wrap (``maxdtt · t_max · f ≥ 0.5``),
        ``"huber"`` elsewhere; ``"phasor"``: fit on the phase circle (below);
        ``"huber"``: robust straight-line fit (Huber IRLS, sandwich error);
        ``"ls"``: weighted least squares.
    :param pmax: Largest p-value of the phase-consistency test (below) for
        the time step to be kept; 0 or ``None``: no test.
    :param ns: Scale smoothing of the WCT (``wavelet.wct_ns_octaves``), for
        the number of independent frequencies of the test.

    **Phase-consistency test.** A current trace decorrelated from the
    reference (the medium changed beyond recognition, a broken station)
    gives phases independent of the reference: every fit still returns a
    dt/t, and its error is not much larger. The test asks whether the
    phases of all the frequencies fitted agree with one dt/t within
    ±*maxdtt* better than such phases would
    (:func:`_wct_phase_pvalue`); if not (p > *pmax*), dt/t and its error
    are NaN at every frequency. Coherence alone does not separate the two
    cases (smoothed noise has a coherence of ~0.45). The null distribution
    is derived from the wavelet and the smoothing (:func:`_wct_null_rho`),
    with no fitted constant. Pure noise kept 3.5–7.0 % at *pmax* 0.05
    (0.1–8 Hz, ns 0.3–1, nt 0.1–1, vpo 4–12, 10–60 s windows); a coda
    independent of the reference with the same envelope, 3.5–5 % above
    0.5 Hz and 8.6 % at 0.1–1 Hz; SNR ≥ 0.5 kept 100 %. Ridgecrest 2019, 1-day stacks: 94.6 % of the pre-event days
    kept (all those where stretching gives a value), 95 % of the
    decorrelated post-event days NaN (5-day: 99 %, 91 %).

    **Phasor fit.** The WCT delay is a phase, :math:`\\delta t = \\phi / 2\\pi f`,
    known modulo one period. A straight-line fit of :math:`\\delta t` against
    lag fails once :math:`|dv/v|\\,t > 1/(2f)`: the delays wrap. The phasor fit
    maximises :math:`\\sum_i w_i^2 \\cos 2\\pi f(\\delta t_i - m\\, t_i)` over
    :math:`|m| \\le` *maxdtt*: the von Mises likelihood of the phases. Two
    candidates: the maximum nearest the Huber fit of the unwrapped points
    (Newton from it) and the global one (grid, 8 steps per wrap, then
    Newton); the global one is kept only if it is higher by more than the
    noise of the difference. *maxdtt* bounds the search instead of
    rejecting points; a maximum on the bound, or residual phases that agree
    much worse than the coherence says (an alias of a dv/v beyond *maxdtt*),
    give NaN. Tested on synthetics (2–8 Hz, 60-period window: dv/v of 1 %
    recovered at 0.98–1.00, straight-line fits ~0) and on real 1-day
    stacks with a known dv/v added.
    Error: sandwich (score scatter over curvature).

    **Weights.** :math:`w = a \\sqrt{R^2/(1-R^2)}`: the log-amplitude weight
    :math:`a` of :footcite:t:`Mao2020` (min-max normalised) times a coherence
    weight (:math:`R^2` = ``Wcoh``, capped at 0.99), as the MWCS weights. At low
    coherence the phase of a point is nearly uniform: a delay change moves
    some points across :math:`\\pm\\pi`, so their mean response is ~0 and they
    pull dv/v towards zero. Down-weighting them (coherence weight) and the
    wrapped outliers (Huber) removes most of that bias on real 1-day stacks
    with a known dv/v added.
    :returns: Tuple of (dt/t, err, weighting_function).

    **Error.** The regression error assumes independent samples; the WCT
    delays are correlated over :math:`\\tau = 2.7\\sqrt{1 + 4 n_t}/f`
    (the wavelet and the time smoothing). The :math:`n` samples fitted hold
    :math:`N = n / (\\tau f_s)` independent ones (:math:`f_s` sampling rate):
    the error is multiplied by :math:`\\sqrt{\\min(\\tau f_s,\\ n)\\,N/(N-1)}`
    (:math:`N \\ge 1.5`; :math:`N/(N-1)`: the residuals of :math:`N`
    independent samples underestimate their scatter).
    The residuals are taken against *lagmap* (:func:`wct_lagmap`), not
    :math:`t/\\kappa`: the difference, a misfit proportional to dv/v and
    the same for every trace, is not scatter. It made the errors up to 1.5×
    too large at 2–8 Hz for a dv/v of 0.1 % (2–5× at 1 %, high SNR).
    Monte Carlo (0.1–1, 0.5–2, 2–8 Hz; SNR 1–10; dv/v 0.01–0.1 %; 30-s
    window; phasor and Huber): rms of the errors / actual scatter
    1.0–1.2 per frequency (1.8 at 0.1 Hz, SNR 1), 0.95–1.16 for the band
    mean, 1.0–1.35 for the band median
    (:func:`wct_independent_frequencies`). 2–8 Hz with a dv/v of 1 %
    (delays above one period): 1.4 for the band median, the frequencies
    decorrelate.

    .. warning::

        The first element returned is **dt/t**, not dv/v.  Callers must
        negate it (``dv/v = -dt/t``), exactly as the ``mwcs_dtt`` path does.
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

    # Amplitude weighting, log-scaled and min-max normalised to [0, 1].
    #
    # This used to be  w = log|WXamp| / log|WXamp|.max()  followed by
    # (w + |w.min()|) / w.max().  Dividing by the max of a LOG makes the
    # result depend on the absolute amplitude scale: when every |WXamp| < 1
    # (the normal case for CCFs, which run around 1e-12..1e-8) all logs are
    # negative and the max is the least-negative one, so the ordering flips
    # and the largest amplitudes receive the SMALLEST weights.  Measured
    # correlation between log|WXamp| and the weight was -1.000 for CCF-scale
    # amplitudes and +1.000 for amplitudes above 1.
    #
    # Min-max normalising the log is invariant to the amplitude unit (a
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
    return dvv, err, wf



def get_wct_avgcoh(freqs, tvec, wcoh, freqmin, freqmax, lag_min=5, coda_cycles=20,
                   sides="both", width=0.0):
    """
    Calculate average wavelet coherence over a frequency range and coda window.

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

# ============================================================


def preload_instrument_responses(session, return_format="dataframe"):
    """
    This function preloads all instrument responses from ``response_path``
    and stores the seed ids, start and end dates, and paz for every channel
    in a DataFrame. Any file readable by obspy's read_inventory will be processed.

    :type session: :class:`sqlalchemy.orm.session.Session`
    :param session: A :class:`~sqlalchemy.orm.session.Session` object, as
        obtained by :func:`connect`

    :type return_format: str
    :param return_format: The format of the returned object, either
        ``dataframe`` or ``inventory``.

    :rtype: :class:`~pandas.DataFrame` or :class:`~obspy.core.inventory.inventory.Inventory`
    :returns: A table containing all channels with the time of operation and
        poles and zeros (DataFrame), or an obspy Inventory object.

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
                        except Exception as e:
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

        except Exception as e:
            logger.error('Failed to process file %s: %s' % (file, str(e)))


    logger.debug('Finished Loading instrument responses')
    if return_format == "inventory":
        return all_inv

    if return_format == "dataframe":
        channels = pd.DataFrame(channels, columns=["channel_id", "start_date",
                                                   "end_date", "paz",
                                                   "latitude", "longitude", "elevation"],)
        return channels







def save_preprocessed_streams(stream, output_dir, step_name, goal_day):
    """Write preprocessed traces to per-station files.

    Output layout::

        <output_dir>/<step_name>/_output/<goal_day>/<NET.STA.LOC>.mseed

    One file per station (all channels for that station in the same file).
    This is concurrency-safe: each station writes its own file with no
    shared state between parallel workers.

    :param stream: :class:`~obspy.core.stream.Stream` to write.
    :param output_dir: Base output directory (``params.global_.output_folder``).
    :param step_name: Workflow step name (e.g. ``"preprocess_1"``).
    :param goal_day: Processing date string (``YYYY-MM-DD``).
    :returns: List of written file paths (one per station).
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
        st.write(output_path, format="MSEED")
        saved.append(output_path)

    return saved


def get_preprocessed_stream(output_dir, step_name, goal_day, stations):
    """Read per-station preprocessed files and return a merged Stream.

    Counterpart to :func:`save_preprocessed_streams`.  Reads only the
    station files needed for *stations* (a list of ``"NET.STA.LOC"``
    strings) and returns them merged into a single
    :class:`~obspy.core.stream.Stream`.

    Missing station files are silently skipped (the cc worker checks
    for empty streams downstream).

    :param output_dir: Base output directory.
    :param step_name: Workflow step name (e.g. ``"preprocess_1"``).
    :param goal_day: Processing date string (``YYYY-MM-DD``).
    :param stations: List of ``"NET.STA.LOC"`` strings to load.
    :returns: :class:`~obspy.core.stream.Stream`.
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


# ── PSD computation helpers ──────────────────────────────────────────────────

def ppsd_max_period(ppsd_length, sampling_rate, smoothing_octaves):
    """Longest period at which ObsPy's PPSD smoothing interval holds an FFT bin.

    The PPSD (McNamara & Buland, 2004) averages 13 segments of
    ``prev_pow_2(ppsd_length·fs/4)`` samples, i.e. a frequency resolution
    :math:`\\delta f = 1/T_{seg}`. At period :math:`P` it averages the
    frequencies in :math:`[2^{-w/2}, 2^{w/2}]/P` (:math:`w` = smoothing width,
    octaves), an interval of width :math:`(2^{w/2} - 2^{-w/2})/P`. Above

    .. math:: P_{max} = (2^{w/2} - 2^{-w/2})\\,T_{seg}

    the interval may hold no bin: the PSD is NaN there ("Mean of empty slice").
    With the defaults (3600 s, 1/8 octave) :math:`P_{max}` is ~70 s at 20 Hz,
    ~57 s at 100 Hz.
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


def psd_df_rms(d, freqs, output="VEL"):
    """Compute per-frequency-band RMS from PSD data.

    :param d: :class:`xarray.Dataset` with a ``PSD`` variable and dims
        ``(times, periods)``, as returned by :func:`~msnoise.core.io.xr_load_psd`.
    :param freqs: List of ``(fmin, fmax)`` tuples defining frequency bands.
        The PSD stops at the Nyquist frequency of the raw data: a band reaching
        above it is integrated up to Nyquist (its label is kept), a band
        entirely above it is left out.
    :param output: Physical unit - ``"VEL"`` (default), ``"ACC"``, or ``"DISP"``.
    :returns: :class:`xarray.Dataset` with one ``RMS`` variable and dims
        ``(times, bands)``, ready for :func:`~msnoise.core.io.xr_save_rms`.
    """
    import xarray as xr_mod
    da = d.PSD.load()  # materialise — we need numpy ops
    periods = da.coords["periods"].values.astype(float)
    times   = da.coords["times"].values

    rms_bands = {}
    for fmin, fmax in freqs:
        pmin = 1.0 / fmax
        pmax = 1.0 / fmin
        ix = np.where((periods >= pmin) & (periods <= pmax))[0]
        if ix.size == 0:
            continue
        # ObsPy's PPSD reports an acceleration PSD **per unit frequency**
        # against a PERIOD axis.  Both the omega factor and the integration
        # variable must therefore be frequencies:
        #     rms^2 = int S(f) df,   S_vel = S_acc / (2*pi*f)^2
        # The previous code passed ``periods`` in as ``f``, so it used
        # omega = 2*pi*T instead of 2*pi/T and integrated dT instead of df.
        fq    = 1.0 / periods[ix]                  # Hz
        order = np.argsort(fq)                     # trapezoid needs ascending x
        fq    = fq[order]
        w2f   = 2.0 * np.pi * fq
        amp   = 10.0 ** (da.values[:, ix][:, order] / 10.0)   # (times, n_freq)
        if output == "ACC":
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
    return da_rms.to_dataset()

def make_same_length(st):
    """
    This function takes a stream of equal sampling rate and makes sure that all
    channels have the same length and the same gaps.
    """
    warnings.warn("make_same_length() is deprecated and will be removed in a future MSNoise release.", DeprecationWarning, stacklevel=2)
    from obspy import Stream
    # Merge traces
    st.merge()

    # Initialize arrays to be filled with start+endtimes of all traces
    starttimes = []
    endtimes = []

    # Loop over all traces of the stream
    for tr in st:
        # Force conversion to masked arrays
        if not np.ma.count_masked(tr.data):
            tr.data = np.ma.array(tr.data, mask=False)
        # Read out start+endtimes of traces to trim
        starttimes.append(tr.stats.starttime)
        endtimes.append(tr.stats.endtime)

    # trim stream to common starttimes
    if max(starttimes) >= min(endtimes):
        return Stream()
    st.trim(max(starttimes), min(endtimes))

    # get the mask of all traces, i.e. the parts where at least one trace has
    # a gap

    if len(st) < 2:
        return st

    masks=[]
    for tr in st:
        masks.append(tr.data.mask)
    mask =  np.any(masks,axis=0)

    # apply the mask to all traces
    for tr in st:
        tr.data.mask = mask

    st = st.split()
    return st

# ============================================================



def _morlet_wavelet(M, s, w=5.0):
    """Complex Morlet wavelet (L2-normalised) for use in :func:`tfpws_stack`.

    The abscissa is the **sample offset** from the centre of the window, so
    the wavelet has a centre frequency of ``w / (2*pi*s)`` cycles per sample
    and a Gaussian envelope of standard deviation ``s`` samples — which is
    what :func:`tfpws_stack`'s ``scales = w / (2*pi*f/fs)`` mapping assumes.

    .. note::

        This used to be ``x = np.linspace(-10, 10, M)``, i.e. a fixed
        abscissa independent of *M* and *s*.  The sample spacing was then
        ``20/(M-1) ~ 2/s``, making the actual centre frequency scale as
        ``1/s**2`` and the envelope width as ``s**2/2``.  The scale set
        requested by :func:`tfpws_stack` therefore analysed a completely
        different frequency band from the one asked for.

    :param M: Number of samples (odd).
    :param s: Scale parameter in samples (controls dilation).
    :param w: Central angular frequency (default 5.0).
    :returns: Complex 1-D array of length *M*.
    """
    x = np.arange(M) - (M - 1) / 2.0        # sample offsets from the centre
    wav = np.exp(1j * w * x / s) * np.exp(-0.5 * (x / s) ** 2)
    return wav / (np.pi ** 0.25 * np.sqrt(s))


def tfpws_stack(data, fs, freqmin, freqmax, power=2, nscales=20):
    """Scale-averaged phase-weighted stack, after the time-frequency PWS of
    :footcite:t:`Schimmel2007` and :footcite:t:`Schimmel2011`.

    .. note::

       The published tf-PWS weights each time-frequency cell of the
       S-transform of the linear stack and transforms back. Here the
       phase coherence is averaged over scales into a single weight per
       lag, applied to the time-domain linear stack: an approximation that
       cannot keep a coherent band while suppressing an incoherent one at
       the same lags.

    Computes the CWT of every input trace with a complex Morlet wavelet at
    *nscales* log-spaced scales, derives the instantaneous-phase coherence
    :math:`c(a, t)` across traces at each (scale *a*, lag *t*) point,
    averages over scales to produce a per-lag weight :math:`w(t)`, then
    returns the linear mean multiplied by :math:`w(t)^{\\textit{power}}`.

    The Morlet wavelet used here is the standard complex Morlet in the
    convolution (not the FFT-based :class:`_Morlet` used by the WCT
    pipeline):

    .. math::

        \\psi_{M,s}(t) =
            \\frac{1}{\\pi^{1/4} \\sqrt{s}}\\,
            e^{i\\omega_0 t/s}\\,
            e^{-t^2/(2s^2)}, \\qquad \\omega_0 = 5

    The scale–frequency relationship is :math:`f = \\omega_0 f_s / (2\\pi s)`,
    so scales are chosen as
    :math:`s_k = \\omega_0 / (2\\pi f_k / f_s)` for *nscales* frequencies
    :math:`f_k` log-spaced in [*freqmin*, *freqmax*].

    The weight is:

    .. math::

        w(t) = \\left[
            \\frac{1}{A} \\sum_{k=1}^{A}
            \\frac{1}{N} \\left|
                \\sum_{j=1}^{N} e^{i\\,\\arg\\mathcal{W}_j(s_k, t)}
            \\right|
        \\right]^{\\textit{power}}

    where :math:`\\mathcal{W}_j(s_k, t)` is the CWT coefficient of trace
    *j* at scale *k* and lag *t*, and *A* = *nscales*.

    .. note::

        This function is called by :func:`stack` when
        ``stack_method="tfpws"``.  Prefer that entry-point in production
        code; call this function directly only when you need to tune
        *nscales* or *power* without going through the full stack
        dispatcher.

    :param data: 2-D array of shape ``(N_traces, N_lags)``.  NaN rows
        must be removed before calling (handled by :func:`stack`).
    :param fs: Sampling rate of the CCF traces (Hz).
    :param freqmin: Lower frequency bound for the CWT scale range (Hz).
        Should match the parent filter's *freqmin*.
    :param freqmax: Upper frequency bound for the CWT scale range (Hz).
        Should match the parent filter's *freqmax*.
    :param power: Exponent applied to the coherence weight (default 2).
        Equivalent to the ``pws_power`` parameter in :func:`stack`.
    :param nscales: Number of log-spaced CWT scales (default 20).
    :returns: 1-D array of length ``N_lags``.

    .. footcite:p:`Schimmel2007`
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
    """Stack an array of CCF traces into a single representative trace.

    Three methods are available, selected via *stack_method*:

    **Linear stack** (``"linear"``)
        The arithmetic mean across all input traces:

        .. math::

            s(t) = \\frac{1}{N} \\sum_{j=1}^{N} d_j(t)

        Incoherent noise cancels as :math:`1/\\sqrt{N}`.  Fastest and most
        transparent, but offers no protection against high-amplitude
        transients (earthquakes, instrumental glitches) that survive
        pre-processing.

    **Phase-weighted stack** (``"pws"``)
        Introduced by Schimmel & Paulssen (1997) :footcite:p:`Schimmel1997`.
        Each sample is weighted by the instantaneous phase coherence
        :math:`c(t)` of the analytic signal across all traces:

        .. math::

            c(t) = \\frac{1}{N} \\left|
                \\sum_{j=1}^{N} e^{i\\,\\phi_j(t)}
            \\right|, \\qquad c(t) \\in [0, 1]

        where :math:`\\phi_j(t) = \\arg\\bigl(d_j(t) + i\\,\\mathcal{H}\\{d_j\\}(t)\\bigr)`
        is the instantaneous phase of trace *j* obtained via the Hilbert
        transform :math:`\\mathcal{H}`.  The coherence is smoothed with a
        boxcar window of *pws_timegate* seconds before being raised to the
        power *v* = *pws_power*:

        .. math::

            s(t) = \\frac{1}{N} \\sum_{j=1}^{N} d_j(t) \\cdot c(t)^v

        High-amplitude incoherent transients have random phases across
        traces, so :math:`c(t) \\approx 0` at those times; coherent
        arrivals have :math:`c(t) \\approx 1` and are preserved.

    **Time-frequency phase-weighted stack** (``"tfpws"``)
        The TF extension of PWS by Schimmel & Gallart (2007)
        :footcite:p:`Schimmel2007`.  Phase coherence is computed in the
        time-frequency domain via a continuous wavelet transform (CWT)
        with a complex Morlet wavelet, giving a coherence map
        :math:`c(a, t)` that is both scale- and time-dependent.
        Averaging over the *nscales* log-spaced scales spanning
        [*freqmin*, *freqmax*] Hz yields a single per-lag weight:

        .. math::

            W_j(a, t) = \\mathcal{W}\\{d_j\\}(a, t)

        .. math::

            c(a, t) = \\frac{1}{N} \\left|
                \\sum_{j=1}^{N} e^{i\\,\\arg W_j(a,t)}
            \\right|

        .. math::

            w(t) = \\left[
                \\frac{1}{A} \\sum_{a} c(a, t)
            \\right]^v, \\qquad
            s(t) = \\frac{1}{N} \\sum_{j=1}^{N} d_j(t) \\cdot w(t)

        where :math:`A` is the number of scales.  Because coherence is
        evaluated independently at each scale, tf-PWS is more sensitive
        to narrow-band coherent arrivals than time-domain PWS.  It is
        particularly effective for noise autocorrelations where body-wave
        reflections occupy a limited frequency band
        (Romero & Schimmel 2018 :footcite:p:`Romero2018`).

        .. note::

            Memory scales as :math:`O(N \\times A \\times T)` complex128.
            For long CCFs or large archives consider reducing *nscales*
            (default 20) or chunking pairs outside this function.

    

    :type data: :class:`numpy.ndarray`
    :param data: 2-D array of shape ``(N_traces, N_lags)``, each row one CCF.
    :type stack_method: str
    :param stack_method: ``"linear"``, ``"pws"``, or ``"tfpws"``.
    :type pws_timegate: float
    :param pws_timegate: Boxcar smoothing window for the PWS coherence
        estimate, in seconds (``"pws"`` only).  Default 10 s.
    :type pws_power: float
    :param pws_power: Exponent *v* applied to the coherence weight.
        Larger values increase selectivity.  Shared by ``"pws"`` and
        ``"tfpws"``.  Default 2.
    :type goal_sampling_rate: float
    :param goal_sampling_rate: Sampling rate of the CCF array (Hz).
    :type freqmin: float
    :param freqmin: Lower frequency bound (Hz) for the CWT scale range
        — ``"tfpws"`` only.  Should match the parent filter's *freqmin*.
    :type freqmax: float
    :param freqmax: Upper frequency bound (Hz) for the CWT scale range
        — ``"tfpws"`` only.  Should match the parent filter's *freqmax*.
    :type tfpws_nscales: int
    :param tfpws_nscales: Number of log-spaced CWT scales between
        *freqmin* and *freqmax* — ``"tfpws"`` only.  Default 20.
    :rtype: :class:`numpy.ndarray`
    :return: 1-D stacked CCF of length ``N_lags``, or ``[]`` if no valid
        (non-NaN) traces are present.
    """
    if len(data) == 0:
        logger.debug("No data to stack.")
        return []
    data = data[~np.isnan(data).any(axis=1)]
    # NOTE: a correlation-coefficient "sanitize" block used to sit here behind
    # a hardcoded ``sanitize = False``.  It was never reachable and its own
    # TODO flagged that it would wrongly discard stable pairs and
    # autocorrelations, so it has been removed rather than wired in.

    if len(data) == 0:
        return []
    if stack_method == "linear":
        # logger.debug("Doing a linear stack")
        corr = data.mean(axis=0)

    elif stack_method == "pws":
        import scipy.signal as ss
        # logger.debug("Doing a PWS stack")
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
        coh = np.convolve(ss.windows.boxcar(timegate_samples) /
                          timegate_samples, coh, 'same')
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

# ── Wiener filter helpers (moved from msnoise/wiener.py) ──────────────────

def find_segments(data, gap_threshold):
    """Identify continuous non-NaN segments in an xarray DataArray.

    :param data: 2-D xarray DataArray (times × lags).
    :param gap_threshold: Maximum index gap before treating as a new segment.
        A run of ``>= gap_threshold`` consecutive all-NaN rows starts a new
        segment; shorter runs are bridged.
    :returns: List of lists of row indices forming each continuous segment.
    """
    current_segment = []
    continuous_segments = []
    prev_idx = None

    for i in range(data.shape[0]):
        if not data[i, :].isnull().all():
            # NOTE: an ``else: prev_idx = None`` branch used to reset the
            # tracker on every all-NaN row.  Because ``i`` is a contiguous
            # range, ``i - prev_idx`` was then always 1 on the next valid row
            # and the gap test could never fire — find_segments always
            # returned a single segment and wiener_filt smeared straight
            # across data gaps, which is exactly what it exists to prevent.
            if prev_idx is not None and (i - prev_idx > gap_threshold):
                continuous_segments.append(current_segment)
                current_segment = []
            current_segment.append(i)
            prev_idx = i

    if current_segment:
        continuous_segments.append(current_segment)

    return continuous_segments


def odd_window(n):
    """Nearest odd window length >= 1 (an even box is not centred)."""
    n = max(1, int(round(n)))
    return n if n % 2 else n + 1


def find_segments_times(times, row_spacing, gap_threshold):
    """Split row indices into continuous segments based on actual timestamps.

    Unlike :func:`find_segments` (index-based), this uses the real time axis:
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
    """Adaptive 2-D Wiener filter (as ``scipy.signal.wiener``) with a centred
    odd box and reflected edges.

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
    """Apply a 2-D Wiener filter to the CCF dataset, segment by segment.

    Denoising of the (time × lag) CCF matrix with an adaptive 2-D Wiener
    filter (local adaptive Wiener, as ``scipy.signal.wiener``), following
    :footcite:t:`Hadziioannou2011`; related, not implemented: the SVD-based
    Wiener filter of :footcite:t:`Moreau2017`.

    Each contiguous block of complete rows is filtered on its own, so CCFs
    on both sides of a gap are never mixed. A gap is a missing time row
    (absent, or all NaN) or a row with any NaN value. Such rows are left as
    they are: NaN rows stay NaN, a partly NaN row is not filtered (a NaN
    inside the box would turn the whole block NaN).

    :param data: xarray Dataset containing a ``CCF`` variable (times × taxis).
    :param M: Wiener filter window size along the time axis.
    :param N: Wiener filter window size along the lag axis.
    :param gap_threshold: Shortest missing span that splits two blocks.
        With *row_spacing* (``"adaptive"`` mode or *segment_by_time*) a
        duration; ``None`` (default) is half of *row_spacing*, i.e. one
        missing row is enough. Without *row_spacing* (legacy index mode) a
        number of rows passed to :func:`find_segments`; ``None`` is 1.
    :param mode: ``"scipy"`` (default, original filter kernel) or
        ``"adaptive"`` for the centred/reflect-padded :func:`wiener2d`
        (requires *row_spacing*).
    :param row_spacing: nominal spacing of the time rows (the CC step);
        used in ``"adaptive"`` mode and with *segment_by_time*.
    :param segment_by_time: in ``"scipy"`` mode, split blocks on the
        timestamps (:func:`find_segments_times`) instead of on the row
        index; needed when missing windows are absent rather than NaN.
    :returns: Copy of *data* with the filtered ``CCF`` variable.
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


def resample_stack(dr, step, min_coverage=0.0, period=86400.0):
    """Mean of the CCFs of *dr* in consecutive windows of *step* (labels at
    the end, on a grid from the epoch), for moving stacks whose window equals
    their step.

    :param min_coverage: Fraction of the expected CCFs (``step / period``)
        a label needs; fewer: dropped. 0 keeps a label with one CCF.
    :param period: Time of one CCF row (``corr_duration`` with keep_all, a
        day otherwise), in s.
    """
    import numpy as np
    import pandas as pd
    xx = dr.resample(times=step, label="right", closed="right", skipna=True,
                     origin="epoch").mean()
    if min_coverage > 0:
        expected = pd.to_timedelta(step).total_seconds() / period
        rows = dr["CCF"].notnull().any("taxis").astype(int)
        cnt = rows.resample(times=step, label="right", closed="right",
                            origin="epoch").sum()
        xx = xx.where(cnt >= max(1, np.ceil(min_coverage * expected)))
    return xx.dropna("times", how="all")


def rolling_mean_nan(arr: "np.ndarray", window: int, min_periods: int = 1) -> "np.ndarray":
    """O(N) NaN-aware rolling mean along axis 0 using cumulative sums.

    Drop-in replacement for xarray's ``rolling(times=W).mean()`` on a 2-D
    numpy array.  Complexity is O(N × F) regardless of *window* size —
    unlike xarray's default implementation which is O(N × W × F) when NaN
    handling forces a fallback from the cumsum fast-path.

    :param arr:         2-D array of shape ``(T, F)`` (time × taxis).
    :param window:      Rolling window size (number of time steps).
    :param min_periods: Minimum number of non-NaN values required to produce
                        a result; positions with fewer valid values yield NaN.
    :returns:           Array of same shape and dtype as *arr*.
    """
    import numpy as np

    T, F = arr.shape

    # ── validity mask and value fill ──────────────────────────────────────
    valid  = ~np.isnan(arr)                          # bool  (T, F)

    # ── window sums via cumulative sums, float64, by column blocks ─────────
    # float32 cumulative sums lose precision linearly with T (relative error
    # ~5e-4 after 35 000 rows); float64 is exact enough, and processing the
    # lag axis in blocks keeps the extra memory bounded.
    i1 = np.arange(1, T + 1)
    i0 = np.maximum(0, i1 - window)
    result = np.empty((T, F), dtype=np.result_type(arr.dtype, np.float32))
    block = max(1, int(64 * 2**20 // (8 * (T + 1))))   # ~64 MB per block
    for c0 in range(0, F, block):
        c1 = min(F, c0 + block)
        v = valid[:, c0:c1]
        cv = np.zeros((T + 1, c1 - c0), dtype=np.float64)
        np.cumsum(np.where(v, arr[:, c0:c1], 0.0), axis=0, out=cv[1:])
        cc = np.zeros((T + 1, c1 - c0), dtype=np.int32)
        np.cumsum(v, axis=0, out=cc[1:])
        win_val = cv[i1] - cv[i0]
        win_cnt = cc[i1] - cc[i0]
        del cv, cc
        with np.errstate(invalid="ignore", divide="ignore"):
            blk = np.where(win_cnt >= min_periods,
                           win_val / np.where(win_cnt > 0, win_cnt, 1), np.nan)
        result[:, c0:c1] = blk
        del win_val, win_cnt, blk
    del valid
    return result.astype(arr.dtype)


def rolling_stack(arr: "np.ndarray", window: int,
                  stack_method: str = "linear",
                  min_periods: int = 1,
                  rows=None,
                  **stack_kwargs) -> "np.ndarray":
    """Rolling stack along axis 0 using the requested stacking method.

    Dispatches to the appropriate implementation:

    * ``"linear"``:  :func:`rolling_mean_nan` — O(N), constant in window size.
    * ``"pws"`` / ``"tfpws"``:  sliding-window loop calling :func:`stack`
      — inherently O(N × W) because phase coherence is non-linear, but
      avoids xarray overhead and skips all-NaN windows early.

    :param arr:          2-D float32 array ``(T, F)`` — time × taxis.
    :param window:       Rolling window size in time steps.
    :param stack_method: ``"linear"``, ``"pws"``, or ``"tfpws"``.
    :param min_periods:  Minimum valid (non-NaN) traces required; positions
                         with fewer yield NaN.
    :param rows:         For ``pws``/``tfpws``: compute only these rows (the
                         ones kept by the sampling every ``mov_sample``);
                         the others are NaN. With 30-min windows and a
                         daily step this divides the cost by 48.
    :param stack_kwargs: Extra keyword arguments forwarded to :func:`stack`
                         (``pws_timegate``, ``pws_power``, ``freqmin``, …).
    :returns:            Array of same shape and dtype as *arr*.
    """
    import numpy as np

    if stack_method == "linear":
        return rolling_mean_nan(arr, window, min_periods)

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
