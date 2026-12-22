"""MSNoise core computation functions: cross-correlation, whitening, MWCS.

Moved from ``msnoise/move2obspy.py``.
"""

__all__ = [
    "mwcs",
    "mwcs_effective_lags",
    "mwcs_dtt_fit_rows",
    "myCorr2",
    "pcc_xcorr",
    "smooth",
    "whiten2",
    "compute_wct_dtt_batch",
    "resolve_wct_lag_min",
    "coda_lag_start",
    "build_wct_dtt_dataset",
    "mwcs_windows",
    "mwcs_dtt_fit",
    "mwcs_phase_pvalue",
]

import logging

import numpy as np
import scipy            # submodules (scipy.signal, ...) load on first use
import scipy.fft as sf


# imported on first call: scipy.stats and obspy.signal cost ~0.7 s at start-up
# for every step importing this module, most of which never call them
def scoreatpercentile(*args, **kwargs):
    from scipy.stats import scoreatpercentile as f
    return f(*args, **kwargs)


def cosine_taper(*args, **kwargs):
    from obspy.signal.invsim import cosine_taper as f
    return f(*args, **kwargs)


logger = logging.getLogger(__name__)

_MYCORR2_CHUNK = 64  # pairs per tile — tuned for L2 cache locality


def myCorr2(data, maxlag, energy, index, plot=False, nfft=None,
            normalized=False):
    """Cross-correlate the FFTs *data* for every pair of *index* (chunked over pairs).

    :param data: ``(n_stations, nfft)`` FFTs, or their non-negative half
        ``(n_stations, nfft // 2 + 1)`` (``rfft``).
    :param maxlag: half-length of the output (samples).
    :param energy: ``(n_stations,)`` RMS, for ``normalized="POW"``.
    :param index: ``[(ccf_id, i, j), ...]``.
    :param normalized: ``"POW"``, ``"MAX"``, ``"ABSMAX"`` or falsy.
    :returns: ``{ccf_id: ccf}`` of ``2*maxlag + 1`` samples.

    Amplitude: divided by ``nfft`` after ``ifft`` (historical scale), so raw
    amplitudes depend on ``nfft`` (whitened: as ``1/nfft``). No effect on
    dv/v or with any ``cc_normalisation`` but ``NO``.
    """
    if not index:
        return {}

    maxlag  = int(np.round(maxlag))
    # half spectra (rfft) of length nfft // 2 + 1, or full FFTs
    half_in = nfft is not None and data.shape[1] == nfft // 2 + 1 and nfft > data.shape[1]
    Nt      = nfft if half_in else data.shape[1]
    ids     = [item[0] for item in index]
    sta1s   = np.array([item[1] for item in index], dtype=int)
    sta2s   = np.array([item[2] for item in index], dtype=int)
    n_pairs = len(ids)

    # The circular correlation spans lags -(Nt-1) … +(Nt-1): maxlag cannot
    # exceed Nt-1 (clamped, one code path).
    if maxlag > Nt - 1:
        logger.warning(
            "myCorr2: maxlag=%i exceeds the %i available lags for nfft=%i; "
            "clamping to %i", maxlag, Nt - 1, Nt, Nt - 1)
        maxlag = Nt - 1
    # lags -maxlag … +maxlag read from the circular correlation (lag l at
    # index l mod Nt): no folded copy of the full 2·Nt correlation
    lag_idx = np.r_[Nt - maxlag:Nt, 0:maxlag + 1]
    folded_all = np.empty((n_pairs, lag_idx.size), dtype=np.float64)
    # real inputs give Hermitian spectra: the cross-spectrum's first half
    # and an inverse real FFT give the same correlation at half the cost
    half = Nt // 2 + 1 if (half_in or nfft in (None, Nt)) else None

    # Tiled batch: chunk pairs to stay cache-friendly
    for start in range(0, n_pairs, _MYCORR2_CHUNK):
        end = min(start + _MYCORR2_CHUNK, n_pairs)
        s1  = sta1s[start:end]
        s2  = sta2s[start:end]

        if half is not None:
            cross = np.conj(data[s1, :half]) * data[s2, :half]
            raw = sf.irfft(cross, n=Nt, axis=1)
        else:
            cross = np.conj(data[s1]) * data[s2]
            raw = np.real(sf.ifft(cross, n=nfft, axis=1))
        del cross
        raw /= Nt

        # normalisation on the whole correlation (as before: the max over
        # all lags, not only the lag window)
        if normalized == "POW":
            norms = energy[s1] * energy[s2]
            norms = np.where(norms != 0, norms, 1.0)
            raw /= norms[:, None]
        elif normalized == "MAX":
            mx = raw.max(axis=1, keepdims=True)
            mx[mx == 0] = 1.0
            raw /= mx
        elif normalized == "ABSMAX":
            mx = np.abs(raw).max(axis=1, keepdims=True)
            mx[mx == 0] = 1.0
            raw /= mx

        folded_all[start:end] = raw[:, lag_idx]

    return {ids[k]: folded_all[k] for k in range(n_pairs)}

def _analytic_phase(x: np.ndarray, eps_rel: float = 1e-6) -> np.ndarray:
    """Amplitude-normalised analytic signal of *x*.

    FastPCC ``AnalyticSignal`` + ``AmpNorm``: ``|y| <= 1``, floor ``eps_rel *
    max|X_a|``.
    """
    xa = scipy.signal.hilbert(x)          # scipy Hilbert = FFT-based analytic
    amp = np.abs(xa)
    eps = eps_rel * max(amp.max(), 1e-30)  # guard: all-zero input
    return xa / (amp + eps)


def _analytic_phase_batch(X: np.ndarray, eps_rel: float = 1e-6) -> np.ndarray:
    """Vectorised :func:`_analytic_phase` over rows of *X* (n_traces, N).

    :param X: 2-D real array ``(n_traces, N)``.
    :returns: Complex array ``(n_traces, N)`` of phase signals.
    """
    # analytic signal as scipy.signal.hilbert, from the half spectrum of the
    # real rows (rfft instead of a complex FFT)
    N = X.shape[1]
    H = sf.rfft(X, axis=1)
    full = np.zeros((X.shape[0], N), dtype=H.dtype)
    full[:, 0] = H[:, 0]
    if N % 2 == 0:
        full[:, 1:N // 2] = 2 * H[:, 1:N // 2]
        full[:, N // 2] = H[:, N // 2]
    else:
        full[:, 1:(N + 1) // 2] = 2 * H[:, 1:(N + 1) // 2]
    del H
    Xa = sf.ifft(full, axis=1)
    del full
    amp = np.abs(Xa)
    row_max = amp.max(axis=1, keepdims=True)
    eps = eps_rel * np.where(row_max > 0, row_max, 1e-30)
    return Xa / (amp + eps)


def pcc_xcorr(data, maxlag, energy, index, plot=False, nfft=None,
              normalized=False):
    """Phase cross-correlation (PCC2, :footcite:t:`Ventosa2019`) of the pairs of *index*.

    FFT version of FastPCC ``pcc2_set``: amplitude-normalised analytic
    signals, zero padded, correlated by FFT (conjugate on the first trace,
    as :func:`myCorr2`). Insensitive to amplitude transients; amplitudes are
    bounded by 1 and not comparable with CC. Biased estimator (divided by
    ``N``, not by the overlap).

    :param data: ``(n_stations, N)`` time series (not FFTs: the Hilbert
        transform comes first).
    :param maxlag: half-length of the output (samples).
    :param energy, plot, nfft: unused (same signature as :func:`myCorr2`).
    :param normalized: ``"MAX"``, ``"ABSMAX"`` or falsy (``"POW"`` is ignored).
    :returns: ``{ccf_id: ccf}`` of ``2*maxlag + 1`` samples.
    """
    if not index:
        return {}

    ml  = int(np.round(maxlag))
    N   = data.shape[1]
    Nz  = sf.next_fast_len(N + ml)          # zero-pad length (avoids aliasing)
    norm_factor = float(N)   # IFFT already divides by Nz; divide by N for unit peak

    # Compute all phase signals at once (vectorised over traces) ──────────
    phase = _analytic_phase_batch(data)      # (n_stations, N), complex

    # Pre-FFT all phase signals into the padded length ───────────────────
    PHASE = sf.fft(phase, n=Nz, axis=1)     # (n_stations, Nz), complex

    # real part of ifft(S) = irfft of the Hermitian part of S: half the work
    hN = Nz // 2 + 1
    rev = (-np.arange(hN)) % Nz
    corr = {}
    for ccf_id, sta1, sta2 in index:
        S = np.conj(PHASE[sta1]) * PHASE[sta2]
        Hs = S[:hN] + np.conj(S[rev])
        Hs *= 0.5
        xcorr_full = sf.irfft(Hs, n=Nz)
        xcorr_full /= norm_factor

        # Unwrap lags: [0 .. N-1] is positive lags, [Nz-ml .. Nz-1] is negative
        # Ventosa's convention: for lag<0 read from tail, for lag>=0 from head
        pos = xcorr_full[:ml + 1]       # lags  0 … +ml
        neg = xcorr_full[Nz - ml:Nz]   # lags -ml … -1
        ccf = np.concatenate([neg, pos])  # full: -ml … 0 … +ml

        if normalized == "MAX":
            mx = ccf.max()
            if mx != 0:
                ccf /= mx
        elif normalized == "ABSMAX":
            mx = np.abs(ccf).max()
            if mx != 0:
                ccf /= mx

        corr[ccf_id] = ccf

    return corr

def cross_spectra(data, energy, index, nfft, b0, b1):
    """Cross-spectra ``conj(X_i) X_j`` of the pairs of *index*.

    On the half-spectrum bins ``b0:b1`` (outside them the spectra are zero,
    e.g. after whitening), divided by ``energy_i energy_j`` when *energy* is
    given (``cc_normalisation = POW``).

    Linear in the window, so a day's linear stack is
    :func:`ccf_from_cross` of their sum: one inverse FFT per pair and day
    instead of one per window (:func:`myCorr2`, same values).

    :param data: ``(n_stations, nfft // 2 + 1)`` half spectra (``rfft``).
    :returns: ``(n_pairs, b1 - b0)`` complex array, rows in *index* order.
    """
    s1 = np.array([item[1] for item in index], dtype=int)
    s2 = np.array([item[2] for item in index], dtype=int)
    out = np.empty((len(index), b1 - b0), dtype=np.complex128)
    for start in range(0, len(index), _MYCORR2_CHUNK):
        end = min(start + _MYCORR2_CHUNK, len(index))
        a, b = s1[start:end], s2[start:end]
        np.multiply(np.conj(data[a, b0:b1]), data[b, b0:b1], out=out[start:end])
        if energy is not None:
            norms = energy[a] * energy[b]
            norms = np.where(norms != 0, norms, 1.0)
            out[start:end] /= norms[:, None]
    return out


def ccf_from_cross(cross, b0, nfft, maxlag):
    """CCFs (lags ``-maxlag … +maxlag``) of cross-spectra.

    The cross-spectra are on the half-spectrum bins ``b0:b0 + cross.shape[1]``
    (zero elsewhere); same scaling as :func:`myCorr2` (inverse real FFT divided
    by *nfft*).

    :returns: ``(n_pairs, 2 * maxlag + 1)`` float64.
    """
    maxlag = int(np.round(maxlag))
    maxlag = min(maxlag, nfft - 1)
    lag_idx = np.r_[nfft - maxlag:nfft, 0:maxlag + 1]
    half = nfft // 2 + 1
    out = np.empty((cross.shape[0], lag_idx.size), dtype=np.float64)
    for start in range(0, cross.shape[0], _MYCORR2_CHUNK):
        end = min(start + _MYCORR2_CHUNK, cross.shape[0])
        full = np.zeros((end - start, half), dtype=np.complex128)
        full[:, b0:b0 + cross.shape[1]] = cross[start:end]
        raw = sf.irfft(full, n=nfft, axis=1)
        del full
        raw /= nfft
        out[start:end] = raw[:, lag_idx]
    return out


def _whiten_taper(Nfft, low, high, porte1, porte2):
    """Spectral window of :func:`whiten2` on the non-negative frequencies.

    ``Nfft // 2 + 1`` values: 0 below *low*, cos² rising to 1 at
    *porte1* - 1, 1 to *porte2*, cos² falling to 0 at *high* - 1, 0 from
    *high*.
    """
    taper = np.ones(Nfft // 2 + 1)
    taper[0:low] *= 0
    taper[low:porte1] *= np.cos(np.linspace(np.pi / 2., 0, porte1 - low)) ** 2
    taper[porte2:high] *= np.cos(
        np.linspace(0., np.pi / 2., high - porte2)) ** 2
    taper[high:] *= 0
    return taper


def band_window(Nfft, low, high, porte1, porte2):
    """The :func:`whiten2` window on the full (two-sided) FFT of length *Nfft*.

    Multiplying a spectrum by it limits it to the filter band again, e.g. after
    a clip or one-bit in the time domain (``cc.time_norm_after_whiten``), which
    spreads energy out of the band (odd harmonics: a quarter of the power for
    one-bit).
    """
    t = _whiten_taper(Nfft, low, high, porte1, porte2)
    full = np.zeros(Nfft)
    full[:Nfft // 2 + 1] = t
    nneg = (Nfft - 1) // 2
    if nneg:
        full[Nfft - nneg:] = t[1:nneg + 1][::-1]
    return full


def whiten2(fft, Nfft, low, high, porte1, porte2, psds, whiten_type):
    """Whiten a batch of FFTs in place, in the filter band (:confval:`cc.whitening_type`).

    ``brutal``: unit amplitude with cosine tapers; ``HANN``: unit amplitude
    times a Hann window over the band; ``PSD``: divided by the smoothed
    amplitude spectrum *psds*, then every bin of the flat band
    (*porte1*–*porte2*) above the RMS of its 5–95 % magnitudes is scaled down
    to it (:footcite:t:`Bensen2007`); the tapers are not clipped. On white
    noise that clips about 40 % of the bins (Rayleigh magnitudes), so PSD
    whitening sits between a pure 1/PSD division and the brutal mode.
    Hermitian symmetry is restored afterwards.

    :param fft: ``(n_traces, Nfft)`` complex, or the non-negative half
        ``(n_traces, Nfft // 2 + 1)`` (``rfft``; no mirror), modified in place.
    :param low, high: first and last bin of the tapers.
    :param porte1, porte2: first and last bin of the flat band.
    :param psds: ``(n_traces, Nfft//2+1)`` smoothed amplitude spectra (``PSD`` only).
    """
    taper = _whiten_taper(Nfft, low, high, porte1, porte2)
    full = fft.shape[1] == Nfft and Nfft > Nfft // 2 + 1

    hann = scipy.signal.windows.hann(porte2 - porte1 + 1)  # / float(porte2-porte1)
    nneg = (Nfft - 1) // 2   # number of negative-frequency bins

    if whiten_type not in ("PSD", "HANN"):
        # brutal, all rows at once: unit amplitude (z/|z|; a bin with no
        # energy has no phase and stays 0) times the cos² tapers
        seg = fft[:, low:high]
        mag = np.abs(seg)
        np.divide(seg, mag, out=seg, where=mag > 0)
        seg *= taper[low:high]
        fft[:, :low] = 0
        fft[:, high:] = 0
        if full and nneg:
            fft[:, Nfft - nneg:] = np.conjugate(fft[:, 1:nneg + 1])[:, ::-1]
        return

    for i in range(fft.shape[0]):
        if whiten_type == "PSD":
            np.divide(fft[i][:Nfft // 2 + 1], psds[i], out=fft[i][:Nfft // 2 + 1],
                      where=psds[i] > 0)
            fft[i][:Nfft // 2 + 1] *= taper
            tmp = fft[i, porte1:porte2 + 1]       # porte2: last flat bin
            # Percentiles, the outlier mask and the clip must all be taken on
            # the MAGNITUDE.  Applied to the complex array (as they were),
            # numpy resolves them lexicographically on the real part, and
            # np.clip() replaces every out-of-range bin by the real scalar
            # +/-rms — i.e. it zeroes the imaginary part and destroys the phase
            # of exactly the bins the spike suppression is aimed at.
            amp = np.abs(tmp)
            imin = scoreatpercentile(amp, 5)
            imax = scoreatpercentile(amp, 95)
            not_outliers = np.where((amp >= imin) & (amp <= imax))[0]
            # RMS of the 5-95 % magnitudes (std() of the complex values
            # equals it only for a zero-mean, random-phase selection)
            rms = (float(np.sqrt(np.mean(amp[not_outliers] ** 2)))
                   if not_outliers.size else 0.0)
            if rms > 0:
                scale = np.ones_like(amp)
                np.divide(rms, amp, out=scale, where=amp > rms)
                fft[i, porte1:porte2 + 1] = tmp * scale
            fft[i, 0:low] *= 0
            fft[i, high:] *= 0
        else:  # HANN
            np.divide(fft[i], np.abs(fft[i]), out=fft[i], where=fft[i]!=0)
            fft[i][:porte1] *= 0.0
            fft[i][porte1:porte2 + 1] *= hann
            fft[i][porte2 + 1:] *= 0.0

        # Hermitian symmetry (because the input is real): X[Nfft-k] =
        # conj(X[k]) for k = 1 … (Nfft-1)//2 — correct for odd Nfft too.
        if full:
            fft[i, Nfft - nneg:] = np.conjugate(fft[i, 1:nneg + 1])[::-1]

def smooth(x, window='boxcar', half_win=3):
    """Smooth *x* with a normalised ``boxcar`` or ``hanning`` window.

    ``2*half_win + 1`` samples, reflected ends; same length as *x*.
    """
    window_len = 2 * half_win + 1
    # extending the data at beginning and at the end
    # to apply the window at the borders
    s = np.r_[x[window_len - 1:0:-1], x, x[-1:-window_len:-1]]
    if window == "boxcar":
        w = scipy.signal.windows.boxcar(window_len).astype('complex')
    else:
        w = scipy.signal.windows.hann(window_len).astype('complex')
    y = np.convolve(w / w.sum(), s, mode='valid')
    return y[half_win:len(y) - half_win]

def mwcs(current, reference, freqmin, freqmax, df, tmin, window_length, step,
         smoothing_half_win=5, coh_smoothing=7, delay="coherent",
         effective_time=True):
    """MWCS delays of one current trace against a reference.

    :func:`mwcs_windows` for a single trace.

    The traces must already be filtered to ``[freqmin, freqmax]``. Method,
    weights and errors: :mod:`msnoise.s05_compute_mwcs`.

    :param df: sampling rate (Hz).
    :param tmin: lag of the first sample (s).
    :param window_length, step: moving window and step (s).
    :param smoothing_half_win: Hann half-width (bins) of the phase smoothing.
    :param coh_smoothing: Hann half-width of the coherence smoothing, in
        independent frequencies (``1 / window_length``); 0: the phase
        smoothing (MSNoise < 2.0).
    :param delay: ``"coherent"`` (default) or ``"unwrap"`` (MSNoise < 2.0;
        valid only while ``|dt| < 1 / (2 freqmin)``).
    :returns: ``(n_windows, 4)``: lag, delay, error, mean coherence.
    """
    t, M, E, C = mwcs_windows(current, reference, freqmin, freqmax, df, tmin,
                              window_length, step, smoothing_half_win,
                              coh_smoothing=coh_smoothing, delay=delay,
                              effective_time=effective_time)
    return np.array([t, M[0], E[0], C[0]]).T


def _smooth_spectrum(a, win):
    """Smooth along the last axis of a full (two-sided) FFT, circularly.

    The spectrum of a real signal continues across DC and Nyquist into the
    negative frequencies, so a circular convolution of the full FFT smooths
    the bins near 0 Hz with their true neighbours (no zero padding, no
    reflection without conjugation).
    """
    from scipy.ndimage import convolve1d
    if np.iscomplexobj(a):
        return (convolve1d(a.real, win, axis=-1, mode="wrap")
                + 1j * convolve1d(a.imag, win, axis=-1, mode="wrap"))
    return convolve1d(a, win, axis=-1, mode="wrap")


def _smooth_band(a, win, i0, i1):
    """:func:`_smooth_spectrum` of *a* for bins ``i0 … i1`` only.

    Same values, computed on those bins and *len(win)* neighbours each side
    (circularly) instead of the whole padded spectrum.
    """
    from scipy.ndimage import convolve1d
    n = a.shape[-1]
    h = len(win)
    idx = np.arange(i0 - h, i1 + h + 1) % n
    seg = np.take(a, idx, axis=-1)
    if np.iscomplexobj(seg):
        out = (convolve1d(seg.real, win, axis=-1, mode="constant")
               + 1j * convolve1d(seg.imag, win, axis=-1, mode="constant"))
    else:
        out = convolve1d(seg, win, axis=-1, mode="constant")
    return out[..., h:h + i1 - i0 + 1]


def _taper_enbw(n, p=0.85):
    """Equivalent noise bandwidth of the power of the MWCS taper.

    In bins of the unpadded window: :math:`n\\sum w^4 / (\\sum w^2)^2` (1.74
    for the 85 % cosine taper).
    """
    w2 = cosine_taper(max(int(n), 8), p) ** 2
    return float(w2.size * np.sum(w2 * w2) / np.sum(w2) ** 2)


def mwcs_bin_correlation(bins_per_frequency, smoothing_half_win,
                         window_samples=1000):
    r"""Number of FFT bins sharing one error in the MWCS phase.

    :math:`B = \sqrt{(1.74\,p)^2 + (4h/3)^2}` (taper and Hann smoothing in
    quadrature; derivation and calibration: :doc:`/methods_errors`).

    :param bins_per_frequency: *p*, the zero padding (bins per independent frequency).
    :param smoothing_half_win: *h* (1: no smoothing).
    """
    h = float(smoothing_half_win or 0)
    h = h if h > 1 else 0.0
    c = _taper_enbw(window_samples)
    return float(np.sqrt((c * bins_per_frequency) ** 2 + (4.0 * h / 3.0) ** 2))


def mwcs_error_inflation(bcorr, n):
    """Variance factor of the MWCS delay error.

    For *n* band bins correlated over *bcorr* bins:
    :math:`B\\,\\min\\left(\\frac{n-1}{n-B},\\,2\\right)`.

    The slope variance is *B* times that of independent bins, and the
    residuals of *n* correlated bins underestimate their variance by
    :math:`(n-B)/(n-1)` (one fitted parameter removes *B* bins' worth).
    The bound 2 applies where the band holds few independent frequencies
    (*n* < 2 *B*: short windows or strong smoothing); there the error can
    still be off (reported / actual variance 0.55–1.22).
    """
    n = np.maximum(np.asarray(n, dtype=float), 1.0)
    d = n - bcorr
    f = np.divide(n - 1.0, d, out=np.full_like(n, 2.0), where=d > 0)
    return bcorr * np.minimum(f, 2.0)


def mwcs_window_overlap(window_length, step):
    """Variance inflation of a mean over MWCS windows that overlap.

    :math:`F = \\sum_k \\rho(k\\,\\mathrm{step})`, :math:`\\rho` the overlap of
    the squared tapers (cosine taper 85 %, as :func:`mwcs_windows`) of two
    windows *k* steps apart. 1 without overlap, about ``window/step`` with a
    large overlap.
    """
    if not step or step <= 0 or window_length <= 0:
        return 1.0
    n = 1000
    w = cosine_taper(n, 0.85) ** 2
    tot = np.sum(w * w)
    st = step / window_length * n
    F, k = 1.0, 1
    while k * st < n:
        s = int(round(k * st))
        F += 2.0 * np.sum(w[s:] * w[:n - s]) / tot
        k += 1
    return float(F)


def _band_power(a, win):
    """Power spectrum *a* smoothed by *win* within the band only.

    *a*: the band bins on the last axis. Smoothing: :math:`\\sum_j
    g_{k-j} a_j / \\sum_j g_{k-j}` over the band bins (no smoothing: the band
    mean).
    """
    from scipy.ndimage import convolve1d
    if win is None:
        return np.broadcast_to(a.mean(axis=-1, keepdims=True), a.shape)
    g = np.real(np.asarray(win))
    num = convolve1d(a, g, axis=-1, mode="constant")
    den = convolve1d(np.ones(a.shape[-1]), g, mode="constant")
    return num / den


def mwcs_null_power_factor(wl, padd, nbins, win=None):
    """Factor :math:`c` of the null variance of the MWCS coherency.

    For the normalisation by the measured band-mean power :math:`\\bar P` of
    the current window: to first order (delta method, Gaussian moments)
    :math:`E[|X|^2/\\bar P] = c\\,E|X|^2/E\\bar P`, :math:`c = 1 -
    \\mathrm{Cov}(|X|^2, \\bar P)/(E|X|^2\\,E\\bar P) + \\mathrm{Var}\\,\\bar
    P/(E\\bar P)^2`, with the correlation :math:`\\tau` of the FFT bins of the
    tapered window (*wl* samples, FFT length *padd*), over the *nbins* band
    bins; *win*: the phase smoothing. Close to 1 (one over the number of
    independent frequencies of the band).
    """
    tp = cosine_taper(wl, 0.85)
    A = sf.fft(tp ** 2, padd)
    A = A / A[0]

    def tau(d):
        return A[np.asarray(d) % padd]
    g = np.ones(1) if win is None else np.real(np.asarray(win))
    h = (g.size - 1) // 2
    ia = np.arange(g.size) - h
    a1, a2 = np.meshgrid(ia, ia, indexing="ij")
    ga = np.outer(g, g)
    EX = np.sum(ga * np.abs(tau(a1 - a2)) ** 2)
    kk = np.arange(nbins)
    k1, k2 = np.meshgrid(kk, kk, indexing="ij")
    vp = np.sum(np.abs(tau(k1 - k2)) ** 2) / nbins ** 2
    cs = []
    for k in (0, nbins // 2, nbins - 1):
        ib = kk - k
        cov = np.sum([np.sum(ga * np.conj(tau(a2 - a1)) * tau(b - a1) * tau(a2 - b))
                      for b in ib]) / nbins
        cs.append(1.0 - np.real(cov) / EX + vp)
    return float(np.mean(cs))


def mwcs_phase_pvalue(gd, taxis, tindex, maxdtt=0.02, full=False):
    """p-value of the MWCS phase test.

    The probability that a current trace independent of the reference agrees as
    well with one dt/t in ``±maxdtt`` (null distribution conditional on the
    reference, Rice formula, no fitted constant; :doc:`/methods_tests`).

    :param gd: dict of :func:`mwcs_windows` (``return_gamma=True``).
    :param tindex: windows of the lag window.
    :param full: also return the score and its scale.
    """
    import math
    G = np.asarray(gd["gamma"])
    n_rows = G.shape[0]
    p = np.full(n_rows, np.nan)
    uu, ll = p.copy(), p.copy()
    tindex = np.asarray(tindex, dtype=int)
    if tindex.size == 0 or G.size == 0:
        return (p, uu, ll) if full else p
    wl, padd, st, df = int(gd["wl"]), int(gd["padd"]), int(gd["st"]), float(gd["df"])
    kb = np.asarray(gd["gbin"], int)
    rb = np.asarray(gd["rbin"], int)
    g = np.real(np.asarray(gd["gwin"], float))
    hh = (g.size - 1) // 2
    R = np.asarray(gd["rspec"])
    Pr = np.asarray(gd["pref"], float)
    cfac = float(gd.get("cfac", 1.0))
    v = 2 * np.pi * kb * df / padd
    t = np.asarray(taxis, float)[tindex]
    # smoothing of the reference bins into the stored bins: Gm[k, p] = g[k - p]
    d = kb[:, None] - rb[None, :]
    Gm = np.where(np.abs(d) <= hh, g[np.clip(d + hh, 0, g.size - 1)], 0.0)
    tp = cosine_taper(wl, 0.85)
    W2 = float(np.sum(tp ** 2))
    Gs = G[:, tindex, :]
    tmax = np.abs(t).max()
    M = maxdtt or 0.5 / (v.min() / (2 * np.pi) * tmax)
    step = 2 * np.pi / (16 * v.max() * tmax)
    grid = np.arange(-M, M + step / 2, step)
    ph = np.exp(-1j * v[None, None, :] * grid[:, None, None] * t[None, :, None])
    starts = tindex * st
    nabs = int(starts.max()) + wl
    # null sd and Rice density on a coarse grid of m (they vary slowly
    # with m); the same for all rows of a fixed reference
    mc = np.linspace(-M, M, 33)
    cache = {}

    def null(r, okw):
        key = (r if R.ndim == 3 else -1, okw.tobytes())
        if key in cache:
            return cache[key]
        Rr = (R if R.ndim == 2 else R[r])[tindex][okw]       # (nw, nr)
        Pw = (Pr if Pr.ndim == 2 else Pr[r])[tindex][okw]     # (nw, nb)
        tw = t[okw]
        sw = starts[okw]
        sig, rl = [], []
        for m in mc:
            al = np.exp(-1j * v[None, :] * m * tw[:, None]) / np.sqrt(np.maximum(Pw, 1e-300))
            T = np.zeros((2, nabs), complex)
            for X, row in ((al, 0), (al * (-1j * v[None, :] * tw[:, None]), 1)):
                c = Rr * (X @ Gm)                              # (nw, nr)
                Cf = np.zeros((c.shape[0], padd), complex)
                np.add.at(Cf, (slice(None), rb % padd), c)
                Phi = sf.ifft(Cf, axis=-1)[:, :wl] * padd * tp[None, :]
                for jj, s0 in enumerate(sw):
                    T[row, s0:s0 + wl] += Phi[jj]
            vz = 0.5 * cfac * np.sum(np.abs(T[0]) ** 2) / W2
            vzz = 0.5 * cfac * np.sum(np.abs(T[1]) ** 2) / W2
            cz = 0.5 * cfac * np.real(np.sum(T[0] * np.conj(T[1]))) / W2
            sig.append(math.sqrt(max(vz, 1e-300)))
            rl.append(math.sqrt(max(vzz * vz - cz * cz, 0.0)) / max(vz, 1e-300))
        sig, rl = np.array(sig), np.array(rl)
        # expected upcrossings of u by Z/sigma over the range: e^{-u²/2}/2π ∫ sqrt(λ2) dm
        cache[key] = (sig, np.trapezoid(rl, mc) / (2 * np.pi))
        return cache[key]

    for r in range(n_rows):
        gr = Gs[r]
        okw = np.isfinite(gr).all(axis=1) & (np.abs(gr).sum(axis=1) > 0)
        if not okw.any():
            continue
        gr = np.where(okw[:, None], gr, 0)
        sig, nrice = null(r, okw)
        if not np.all(sig > 0):
            continue
        Y = np.real(np.einsum("gwk,wk->g", ph, gr)) / np.interp(grid, mc, sig)
        i = int(np.argmax(Y))
        fine = np.linspace(max(grid[i] - step, -M), min(grid[i] + step, M), 9)
        phf = np.exp(-1j * v[None, None, :] * fine[:, None, None] * t[None, :, None])
        u = float(np.max(np.real(np.einsum("gwk,wk->g", phf, gr)) / np.interp(fine, mc, sig)))
        uu[r], ll[r] = u, nrice
        p[r] = min(1.0, 0.5 * math.erfc(u / math.sqrt(2)) + nrice * math.exp(-u * u / 2))
    return (p, uu, ll) if full else p


def mwcs_effective_lags(r1, tc, freqmin, freqmax, df, tmin, window_length,
                        step, smoothing_half_win=5, coh_smoothing=7,
                        delay="coherent"):
    """Effective lag of each MWCS window of reference *r1* (1-D).

    The delay of the reference stretched by 0.01 %, divided by 0.01 %:
    the lag where the window's energy is. A window keeps its centre *tc*
    where the effective lag is outside 0.5–2 × the centre, within one
    window of zero lag, or would make the lags decrease.
    """
    n = r1.size
    eps0 = 1e-4
    lag = tmin + np.arange(n) / df
    nf2 = sf.next_fast_len(2 * n)
    drdt = sf.irfft(2j * np.pi * sf.rfftfreq(nf2, 1. / df) * sf.rfft(r1, nf2), nf2)[:n]
    _, Mc, _, _ = mwcs_windows(r1 + eps0 * lag * drdt, r1, freqmin, freqmax, df,
                               tmin, window_length, step, smoothing_half_win,
                               coh_smoothing, delay, effective_time=False)
    teff = -Mc[0] / eps0
    with np.errstate(invalid="ignore", divide="ignore"):
        ratio = teff / tc
    ok = (np.isfinite(ratio) & (ratio > 0.5) & (ratio < 2.0)
          & (np.abs(tc) > window_length))
    # keep the lag axis increasing: windows whose effective lag would
    # cross a neighbour's keep their centre
    t_new = np.where(ok, teff, tc)
    for _ in range(tc.size):
        bad_t = np.flatnonzero(np.diff(t_new) <= 0)
        if not bad_t.size:
            break
        ok[bad_t] = ok[bad_t + 1] = False
        t_new = np.where(ok, teff, tc)
    return t_new


def mwcs_windows(current, reference, freqmin, freqmax, df, tmin,
                 window_length, step, smoothing_half_win=5, coh_smoothing=7,
                 delay="coherent", effective_time=True, return_gamma=False):
    """MWCS of many current traces at once.

    The kernel of the ``mwcs`` step (method: :mod:`msnoise.s05_compute_mwcs`).

    :param current: ``(n_times, n)`` or ``(n,)`` current CCFs.
    :param reference: ``(n,)``, or ``(n_times, n)`` (rolling reference).
    :param smoothing_half_win, coh_smoothing, delay: as :func:`mwcs`.
    :param effective_time: return the effective lag of each window instead
        of its centre (step doc, *Lag of each window*).
    :param return_gamma: also return the dict of the phase test
        (:func:`mwcs_phase_pvalue`): coherencies ``gamma`` at every *q*-th
        band bin (``gbin``, ``gfreq``), reference spectra ``rspec``
        (``rbin``) and power ``pref``, ``gwin``, ``wl``, ``padd``, ``st``,
        ``df``, ``cfac``.
    :returns: ``(t, M, E, MCOH)``: lags ``(n_windows,)``; delay (s), error,
        mean coherence ``(n_times, n_windows)``. No coherent bin: NaN, NaN, 0.
    """
    from .signal import nextpow2, get_window
    if delay not in ("coherent", "unwrap"):
        raise ValueError(f"mwcs: delay must be 'coherent' or 'unwrap', not {delay!r}")
    cur = np.atleast_2d(np.asarray(current, dtype=float))
    ref = np.asarray(reference, dtype=float)
    # rows with non-finite samples (current, or their rolling reference)
    # give NaN; they are zeroed for the computation
    bad = ~np.isfinite(cur).all(axis=-1)
    if ref.ndim == 2:
        bad |= ~np.isfinite(ref).all(axis=-1)
        ref = np.where(np.isfinite(ref), ref, 0.0)
    elif not np.isfinite(ref).all():
        bad[:] = True
        ref = np.where(np.isfinite(ref), ref, 0.0)
    cur = np.where(np.isfinite(cur), cur, 0.0)
    wl = int(window_length * df)
    st = max(1, int(round(step * df)))
    padd = int(2 ** (nextpow2(wl) + 2))
    freq_vec = sf.fftfreq(padd, 1. / df)[:padd // 2]
    index_range = np.argwhere(np.logical_and(freq_vec >= freqmin,
                                             freq_vec <= freqmax)).flatten()
    if index_range.size < 2:
        raise ValueError(
            f"mwcs: the [{freqmin:g}, {freqmax:g}] Hz band contains "
            f"{index_range.size} FFT bin(s) for a {window_length:g} s window "
            f"at {df:g} Hz (bin width {df / padd:g} Hz). Widen the band or "
            f"increase mwcs_wlen.")
    win = (get_window("hanning", smoothing_half_win).real
           if smoothing_half_win else None)
    # coherence: K independent frequencies (1/wlen = padd/wl bins) each side
    if coh_smoothing and coh_smoothing > 0:
        win_c = get_window("hanning",
                           max(1, int(round(coh_smoothing * padd / wl)))).real
    else:
        win_c = win
    tp = cosine_taper(wl, 0.85)
    v = 2 * np.pi * freq_vec[index_range]
    bcorr = mwcs_bin_correlation(padd / wl, smoothing_half_win, wl)
    if delay == "coherent":
        # delays: ±half a window, every <= 0.1/freqmax (resolves the main
        # lobe; refined by Gauss-Newton below). Delays beyond half a period
        # of freqmin are found too (the old limit 0.5/freqmin clipped 0.25 s
        # at 2 Hz without a flag), but not beyond ±T/2: a larger true delay
        # gives a sidelobe inside the grid, kept as a measurement unless the
        # dt/t gates (dtt_maxdtt, coherence) reject it. A maximum on the edge
        # of the grid is not a measurement: NaN. The coherent
        # sum over the uniform frequency bins is a DFT: one FFT of length nfg
        # per window gives it on the whole grid, whatever the band and fs.
        dmax = 0.5 * window_length
        df_bin = df / padd
        nfg = int(2 ** np.ceil(np.log2(max(padd, 10.0 * freqmax / df_bin))))
        mg = int(np.floor(dmax * nfg * df_bin))
        gidx = np.r_[np.arange(nfg - mg, nfg), np.arange(0, mg + 1)]
        grid = np.arange(-mg, mg + 1) / (nfg * df_bin)
    out_t, out_m, out_e, out_c = [], [], [], []
    q = max(1, padd // wl)
    out_g, out_r, out_p = [], [], []
    _hh = (len(win) - 1) // 2 if win is not None else 0
    rbin = np.arange(index_range[0] - _hh, index_range[-1] + _hh + 1)
    count = 0
    start = 0
    # linear detrend in closed form (scipy's detrend solves a least-squares
    # problem per call): x - mean - slope * (k - centre)
    _tc = np.arange(wl) - (wl - 1) / 2.0
    _tc2 = np.dot(_tc, _tc)

    def _detrend_taper(x):
        x = np.asarray(x, dtype=float)
        y = x - x.mean(axis=-1, keepdims=True)
        y -= ((x @ _tc) / _tc2)[..., None] * _tc
        y *= tp
        return y

    while start + wl <= cur.shape[1]:
        cci = _detrend_taper(cur[:, start:start + wl])
        cri = _detrend_taper(ref[..., start:start + wl])
        fcur = sf.fft(cci, n=padd, axis=-1)
        fref = sf.fft(cri, n=padd, axis=-1)
        X0 = fref * fcur.conj()
        fcur2 = np.abs(fcur) ** 2
        fref2 = np.abs(fref) ** 2
        # smoothed spectra on the band bins only (index_range is contiguous)
        i0, i1 = index_range[0], index_range[-1]
        X = (_smooth_band(X0, win, i0, i1) if win is not None
             else X0[..., i0:i1 + 1])
        if win_c is not None:
            Xc = X if win_c is win else _smooth_band(X0, win_c, i0, i1)
            fcur2 = _smooth_band(fcur2, win_c, i0, i1)
            fref2 = _smooth_band(fref2, win_c, i0, i1)
        else:
            Xc = X
            fcur2, fref2 = fcur2[..., i0:i1 + 1], fref2[..., i0:i1 + 1]
        dcur = np.sqrt(np.maximum(fcur2, 0.0))
        dref = np.sqrt(np.maximum(fref2, 0.0))
        Xr = np.atleast_2d(X)
        dcs = np.abs(Xr)
        dcs_c = np.abs(np.atleast_2d(Xc))
        denom = dref * dcur
        coh = np.divide(dcs_c, denom, out=np.zeros_like(dcs_c), where=denom > 0)
        coh = np.clip(coh, 0.0, 1.0)
        mcoh = coh.mean(axis=-1)
        # weights (1/sigma): w² = γ²/(1 − γ²) · sqrt(|X|), γ capped at 0.99
        c2 = np.minimum(coh ** 2, 0.9801)
        w2 = c2 / (1.0 - c2) * np.sqrt(dcs)
        sw2v2 = (w2 * v ** 2).sum(axis=-1)
        n_eff = (w2 > 0).sum(axis=-1)
        ok = (sw2v2 > 0) & (n_eff > 1)
        safe = np.where(ok, sw2v2, 1.0)
        if delay == "unwrap":
            # phase unwrapped inside the band only (see the warning of mwcs)
            phi = np.unwrap(np.angle(Xr), axis=-1)
            # weighted least squares through the origin (ObsPy convention:
            # minimises sum(w²(phi - m v)²))
            m = np.where(ok, (w2 * v * phi).sum(axis=-1) / safe, np.nan)
            res = phi - np.nan_to_num(m)[:, None] * v
        else:
            # coherent sum of the unit phasors, weighted, on the grid
            z = w2 * np.divide(Xr, dcs, out=np.zeros_like(Xr), where=dcs > 0)
            Zg = np.zeros((z.shape[0], nfg), dtype=complex)
            Zg[:, index_range] = z
            # sum_k z_k exp(-2i pi f_k d) on the grid d = m / (nfg df_bin)
            S = np.real(sf.fft(Zg, axis=-1))[:, gidx]    # (n_rows, n_grid)
            k_raw = np.argmax(S, axis=-1)
            on_edge = (k_raw == 0) | (k_raw == grid.size - 1)
            k = np.clip(k_raw, 1, grid.size - 2)
            i = np.arange(S.shape[0])
            y0, y1, y2 = S[i, k - 1], S[i, k], S[i, k + 1]
            curv = y0 - 2 * y1 + y2
            m = grid[k] + np.divide(0.5 * (y0 - y2), curv, out=np.zeros_like(curv),
                                    where=curv != 0) * (grid[1] - grid[0])
            for _ in range(2):          # Gauss-Newton on the wrapped residual
                res = np.angle(Xr * np.exp(-1j * v * m[:, None]))
                m = m + (w2 * v * res).sum(axis=-1) / safe
            res = np.angle(Xr * np.exp(-1j * v * m[:, None]))
            ok = ok & ~on_edge & (np.abs(m) <= dmax)
            m = np.where(ok, m, np.nan)
        chi2 = (w2 * res ** 2).sum(axis=-1)
        e = np.full(sw2v2.shape, np.nan)
        e[ok] = np.sqrt(chi2[ok] / (n_eff[ok] - 1) / sw2v2[ok])
        # the bins are correlated (zero padding, phase smoothing): about
        # n / B independent ones (see mwcs_bin_correlation)
        e *= np.sqrt(mwcs_error_inflation(bcorr, n_eff))
        out_t.append(tmin + (count * st + (wl - 1) / 2.) / df)
        out_m.append(m)                 # slope of phi(2πf): the delay (s)
        out_e.append(e)
        out_c.append(mcoh)
        if return_gamma:
            # reference power smoothed inside the band only (normalised
            # convolution: the band-passed spectrum falls off outside it);
            # current: band mean (white within the band on the null)
            pr = _band_power(np.abs(fref[..., i0:i1 + 1]) ** 2, win_c)[..., ::q]
            pcm = np.mean(np.abs(fcur[..., i0:i1 + 1]) ** 2, axis=-1)
            den = np.sqrt(np.maximum(np.atleast_2d(pr) * pcm[:, None], 0.0))
            gam = np.divide(Xr[:, ::q], den, out=np.zeros(den.shape, complex), where=den > 0)
            out_g.append(gam.astype(np.complex64))
            out_r.append(fref[..., rbin % padd].astype(np.complex64))
            out_p.append(pr.astype(np.float32))
        count += 1
        start += st
    used = (count - 1) * st + wl if count else 0
    if used < cur.shape[1]:
        logger.debug(f"mwcs: last {cur.shape[1] - used} sample(s) not in any window")
    M, E, C = np.array(out_m).T, np.array(out_e).T, np.array(out_c).T
    if bad.any() and M.size:
        M[bad], E[bad], C[bad] = np.nan, np.nan, 0.0
    tc = np.array(out_t)
    if effective_time and tc.size:
        r1 = ref if ref.ndim == 1 else ref.mean(axis=0)
        tc = mwcs_effective_lags(r1, tc, freqmin, freqmax, df, tmin,
                                 window_length, step, smoothing_half_win,
                                 coh_smoothing, delay)
    if return_gamma:
        Gm = (np.transpose(np.array(out_g), (1, 0, 2)) if out_g
              else np.zeros((cur.shape[0], 0, 0), np.complex64))
        if bad.any() and Gm.size:
            Gm[bad] = np.nan
        two = ref.ndim == 2
        Rs = np.array(out_r)                  # (nw, nr) or (nw, rows, nr)
        Ps = np.array(out_p)
        if two:
            Rs, Ps = np.transpose(Rs, (1, 0, 2)), np.transpose(Ps, (1, 0, 2))
        extra = dict(gamma=Gm, gbin=index_range[::q], gfreq=freq_vec[index_range][::q],
                     rbin=rbin, rspec=Rs, pref=Ps,
                     gwin=(np.real(win) if win is not None else np.ones(1)),
                     wl=wl, padd=padd, st=st, df=float(df),
                     cfac=mwcs_null_power_factor(wl, padd, len(index_range), win))
        return tc, M, E, C, extra
    return tc, M, E, C


def _nanmedian_rows(a):
    """Median of the finite values of each row of the 2-D *a* (NaN for a row without any).

    Same result as ``np.nanmedian(a, axis=1)``, several times faster for the
    short rows of the dt/t fits.
    """
    ok = np.isfinite(a)
    n = ok.sum(1)
    srt = np.sort(np.where(ok, a, np.inf), axis=1)
    lo = np.take_along_axis(srt, np.maximum((n - 1) // 2, 0)[:, None], 1)[:, 0]
    hi = np.take_along_axis(srt, np.minimum(n // 2, a.shape[1] - 1)[:, None], 1)[:, 0]
    with np.errstate(invalid="ignore"):
        return np.where(n > 0, 0.5 * (lo + hi), np.nan)


def _huber_factor(r, valid, k=1.345):
    """Huber weight factors ``min(1, k·s/|r|)`` per row.

    *s* is the scaled MAD of the residuals *r* of the *valid* windows.
    """
    ra = np.where(valid, np.abs(r), np.nan)
    s = 1.4826 * _nanmedian_rows(ra)
    s = np.where(np.isfinite(s) & (s > 0), s, np.inf)[:, None]
    return np.where(valid, np.minimum(1.0, np.divide(k * s, ra, out=np.ones_like(ra),
                                                     where=ra > 0)), 0.0)


def _dtt_propagated(w2, t, n_valid):
    """Propagated errors of the slope and of the intercept.

    Slope through the origin and with intercept, from the per-window errors,
    ``w2 = 1/EM²``.
    """
    S = w2.sum(1)
    St = (w2 * t[None, :]).sum(1)
    Stt = (w2 * t[None, :] ** 2).sum(1)
    det = S * Stt - St ** 2
    with np.errstate(divide="ignore", invalid="ignore"):
        pm0 = np.where((Stt > 0) & (n_valid >= 1), 1 / np.sqrt(Stt), np.nan)
        pm = np.where((det > 0) & (n_valid > 2), np.sqrt(S / det), np.nan)
        pa = np.where((det > 0) & (n_valid > 2), np.sqrt(Stt / det), np.nan)
    return pm0, pm, pa


def _huber_se(w2, t, r, valid, n_valid, intercept, k=1.345):
    """Sandwich standard errors of a Huber fit.

    Fit of *r* (residuals) against *t* with weights *w2* (``w²``): :math:`s^2
    A^{-1} B A^{-1}\\,n/(n-p)`, :math:`A = \\sum \\psi'(u) x x^T`, :math:`B =
    \\sum \\psi(u)^2 x x^T`, :math:`u = w r / s`, :math:`x = w\\,(t[, 1])`.
    Returns ``(e_slope, e_intercept)`` (the second NaN without intercept).
    """
    w = np.sqrt(w2)
    wr = np.where(valid, w * r, np.nan)
    s = 1.4826 * _nanmedian_rows(np.abs(wr))
    s = np.where(np.isfinite(s) & (s > 0), s, np.nan)[:, None]
    u = np.nan_to_num(wr / s)
    psi = np.clip(u, -k, k) * valid
    dpsi = (np.abs(u) <= k) * valid
    x1 = w * t[None, :]
    p = 2 if intercept else 1
    corr = n_valid / np.maximum(n_valid - p, 1)
    s2 = s[:, 0] ** 2
    if not intercept:
        A = (dpsi * x1 ** 2).sum(1)
        B = (psi ** 2 * x1 ** 2).sum(1)
        with np.errstate(divide="ignore", invalid="ignore"):
            v = s2 * B / A ** 2 * corr
        return np.sqrt(np.where(n_valid > 1, v, np.nan)), np.full(len(v), np.nan)
    x2 = w
    A11, A12, A22 = ((dpsi * x1 * x1).sum(1), (dpsi * x1 * x2).sum(1),
                     (dpsi * x2 * x2).sum(1))
    B11, B12, B22 = ((psi ** 2 * x1 * x1).sum(1), (psi ** 2 * x1 * x2).sum(1),
                     (psi ** 2 * x2 * x2).sum(1))
    det = A11 * A22 - A12 ** 2
    with np.errstate(divide="ignore", invalid="ignore"):
        i11, i12, i22 = A22 / det, -A12 / det, A11 / det
        # cov = Ainv B Ainv
        c11 = i11 * (B11 * i11 + B12 * i12) + i12 * (B12 * i11 + B22 * i12)
        c22 = i12 * (B11 * i12 + B12 * i22) + i22 * (B12 * i12 + B22 * i22)
        v1, v2 = s2 * c11 * corr, s2 * c22 * corr
        # Least squares at the Huber solution, s²(XᵀX)⁻¹ over all valid
        # windows: used when the sandwich is unreliable, i.e. when the
        # inliers (ψ' = 1) are too few or bunched in lag, so that A is
        # nearly singular (one row in a few hundred gave 20-100x the
        # scatter, red team rt1 M3), or a variance comes out negative.
        L11, L12, L22 = ((valid * x1 * x1).sum(1), (valid * x1 * x2).sum(1),
                         (valid * x2 * x2).sum(1))
        dL = L11 * L22 - L12 ** 2
        r2 = np.where(valid, wr, 0.0) ** 2
        s2l = r2.sum(1) / np.maximum(n_valid - p, 1)
        l1, l2 = s2l * L22 / dL, s2l * L11 / dL
        cond_a = det / (A11 * A22)
        cond_l = dL / (L11 * L22)
        bad = (~(v1 > 0) | ~(v2 > 0) | (dpsi.sum(1) < p + 3)
               | ~(cond_a >= 0.25 * cond_l))
        v1, v2 = np.where(bad, l1, v1), np.where(bad, l2, v2)
    ok = (n_valid > 2) & (v1 > 0) & (v2 > 0)
    return (np.sqrt(np.where(ok, v1, np.nan)),
            np.sqrt(np.where(ok, v2, np.nan)))


def _dtt_fit0(w2, t, y, n_valid):
    """Weighted line through the origin: ``(m0, em0, chi2)`` per row."""
    Sw2t2 = (w2 * t[None, :] ** 2).sum(axis=1)
    Sw2ty = (w2 * t[None, :] * y).sum(axis=1)
    m0 = np.where(Sw2t2 != 0, Sw2ty / np.where(Sw2t2 != 0, Sw2t2, 1), np.nan)
    res0 = y - np.nan_to_num(m0)[:, None] * t[None, :]
    chi20 = (w2 * res0 ** 2).sum(axis=1)
    em0 = np.where((Sw2t2 != 0) & (n_valid > 1),
                   np.sqrt(np.abs(chi20) / np.maximum(n_valid - 1, 1)
                           / np.maximum(Sw2t2, 1e-30)), np.nan)
    return m0, em0, chi20


def _dtt_fit1(w2, t, y, n_valid):
    """Weighted line with intercept.

    ``(m, em, a, ea, chi2)`` per row. A fit through 2 points is exact (no
    error): NaN.
    """
    Sw2 = w2.sum(axis=1)
    Sw2t = (w2 * t[None, :]).sum(axis=1)
    Sw2t2 = (w2 * t[None, :] ** 2).sum(axis=1)
    Sw2y = (w2 * y).sum(axis=1)
    Sw2ty = (w2 * t[None, :] * y).sum(axis=1)
    denom = Sw2 * Sw2t2 - Sw2t ** 2
    dsafe = np.where(denom != 0, denom, 1)
    m = np.where((denom != 0) & (n_valid > 2), (Sw2 * Sw2ty - Sw2t * Sw2y) / dsafe, np.nan)
    a = np.where(denom != 0, (Sw2t2 * Sw2y - Sw2t * Sw2ty) / dsafe, np.nan)
    res1 = y - m[:, None] * t[None, :] - a[:, None]
    chi21 = (w2 * res1 ** 2).sum(axis=1)
    scale = np.where((denom != 0) & (n_valid > 2),
                     np.abs(chi21) / np.maximum(n_valid - 2, 1), np.nan)
    # inverse of the normal matrix [[Sw2t2, Sw2t], [Sw2t, Sw2]]:
    # var(m) = scale·Sw2/denom, var(a) = scale·Sw2t2/denom
    em = np.where(denom != 0, np.sqrt(np.abs(scale * Sw2 / np.maximum(denom, 1e-30))), np.nan)
    ea = np.where(denom != 0, np.sqrt(np.abs(scale * Sw2t2 / np.maximum(denom, 1e-30))), np.nan)
    return m, em, a, ea, chi21


def lag_sides(sides, station1, station2, components):
    """Lag sides of the dv/v window for a pair.

    ``both`` becomes ``right`` for an autocorrelation (same station, same
    component, e.g. ``ZZ``), whose two sides are the same samples. Measured on
    both, the measurement was the same but its error √2 too small.
    """
    sides = str(sides or "both").lower()
    if (sides == "both" and station1 == station2 and len(components) >= 2
            and components[0] == components[-1]):
        return "right"
    return sides


_ROW_KEYS = ("m", "em", "a", "ea", "m0", "em0", "mcoh", "good", "p", "valid")


def mwcs_dtt_fit_rows(M, EM, MCOH, taxis, teff=None, gamma=None, **kw):
    """:func:`mwcs_dtt_fit` with per-row lags.

    *teff* ``(n_times, n_windows)`` (rolling reference: effective lags of
    each row's batch), or ``None``: *taxis* for every row. Rows sharing a
    lag axis are fitted together.
    """
    if teff is None:
        return mwcs_dtt_fit(M, EM, MCOH, taxis, gamma=gamma, **kw)
    teff = np.where(np.isfinite(teff), teff, np.asarray(taxis, float)[None, :])
    keys, inv = np.unique(np.round(teff, 9), axis=0, return_inverse=True)
    inv = np.asarray(inv).ravel()
    out = None
    n = M.shape[0]
    for g in range(len(keys)):
        rows = np.flatnonzero(inv == g)
        sub_gamma = None
        if gamma is not None:
            sub_gamma = {k: (v[rows] if isinstance(v, np.ndarray) and v.ndim == 3
                             and v.shape[0] == n else v) for k, v in gamma.items()}
        f = mwcs_dtt_fit(np.asarray(M)[rows], np.asarray(EM)[rows],
                         np.asarray(MCOH)[rows], keys[g], gamma=sub_gamma, **kw)
        if out is None:
            out = dict(f)
            for k in _ROW_KEYS:
                if k in f:
                    v = np.asarray(f[k])
                    out[k] = np.zeros((n,) + v.shape[1:], dtype=v.dtype)
                    if v.dtype.kind == "f":
                        out[k][:] = np.nan
        for k in _ROW_KEYS:
            if k in f:
                out[k][rows] = f[k]
    return out


def _dtt_offset(M, EM, t, ok, k=3.0):
    """Constant delay (s) of each row, robust line; 0 where below *k* errors
    (windows taken as independent) or with fewer than 4 windows."""
    n = ok.sum(axis=1)
    y = np.where(ok, M, 0.0)
    pos = EM[ok & (EM > 0)]
    floor = float(pos.min()) if pos.size else 1e-12
    w2 = np.where(ok, 1.0 / np.maximum(np.where(np.isfinite(EM), EM, np.inf), floor) ** 2, 0.0)
    m, _, a, _, _ = _dtt_fit1(w2, t, y, n)
    for _ in range(10):
        r1 = y - np.nan_to_num(m)[:, None] * t[None, :] - np.nan_to_num(a)[:, None]
        m, _, a, _, _ = _dtt_fit1(w2 * _huber_factor(np.sqrt(w2) * r1, ok), t, y, n)
    r1 = y - np.nan_to_num(m)[:, None] * t[None, :] - np.nan_to_num(a)[:, None]
    ea = _huber_se(w2, t, r1, ok, n, intercept=True)[1]
    ea = np.fmax(ea, _dtt_propagated(w2, t, n)[2])
    with np.errstate(invalid="ignore"):
        return np.where((n >= 4) & np.isfinite(a) & (np.abs(a) > k * ea), a, 0.0)


def mwcs_dtt_fit(M, EM, MCOH, taxis, start, width, wlen, sides="both",
                 mincoh=0.65, maxerr=0.1, maxdtt=0.1, fit="huber", huber_iter=10,
                 gamma=None, pmax=0.05, offset=False):
    """dt/t of each row from MWCS delays.

    The kernel of the ``mwcs_dtt`` step (method:
    :mod:`msnoise.s06_compute_mwcs_dtt`).

    Keeps the windows inside the lag window (*start*, *width*, *sides*)
    that pass *mincoh*, *maxerr* and *maxdtt*, then fits dt against t
    (weights 1/error; ``fit="huber"``: robust, *huber_iter* passes;
    ``"ls"``: MSNoise < 2.0), through the origin (``m0``) and with an
    intercept (``m``, ``a``).

    :param M, EM, MCOH: ``(n_times, n_windows)`` from :func:`mwcs_windows`.
    :param taxis: window lags (s).
    :param gamma, pmax: phase test (:func:`mwcs_phase_pvalue`); rows with
        p > *pmax* are NaN; 0 or ``None``: no test.
    :param offset: a clock error is possible (two stations): *maxdtt* and the
        phase test apply after removing a constant delay, where it is larger
        than 3 times its error (:func:`_dtt_offset`). ``m0`` has no constant:
        its windows are gated on the delays as measured, and it is NaN in the
        rows that pass the phase test only without the constant.
    :returns: dict of ``(n_times,)`` arrays ``m, em, a, ea, m0, em0, mcoh,
        good, p``, plus ``tindex`` and the ``valid`` mask.
    """
    M = np.array(M, dtype=float)
    EM = np.array(EM, dtype=float)
    MCOH = np.array(MCOH, dtype=float)
    tArray = np.asarray(taxis, dtype=float)
    n_times = M.shape[0]

    # windows entirely inside [start, start + width]
    half = float(wlen) / 2.0
    rmlag = start + half
    rMlag = start + width - half
    lmlag, lMlag = -rmlag, -rMlag
    if sides == "both":
        tindex = np.where(((tArray >= lMlag) & (tArray <= lmlag)) |
                          ((tArray >= rmlag) & (tArray <= rMlag)))[0]
    elif sides == "left":
        tindex = np.where((tArray >= lMlag) & (tArray <= lmlag))[0]
    else:
        tindex = np.where((tArray >= rmlag) & (tArray <= rMlag))[0]
    # explicit masks (the sentinels EM = 1.0 / MCOH = 0.0 used before also
    # dropped a real window whose error was exactly 1 s)
    inwin = np.zeros(len(tArray), dtype=bool)
    inwin[tindex] = True
    with np.errstate(invalid="ignore"):
        coh_ok = inwin[None, :] & (MCOH >= mincoh) & (MCOH > 0)
        err_ok = (EM <= maxerr) if maxerr > 0 else np.ones_like(EM, dtype=bool)
        usable = coh_ok & err_ok & np.isfinite(M) & np.isfinite(EM)
        a0 = _dtt_offset(M, EM, tArray, usable) if offset else np.zeros(n_times)
        # |dt/t| > maxdtt rejected (zero-lag windows: inf, rejected too)
        gate0, gate = (~(np.abs(np.divide(M - c, tArray, where=tArray != 0,
                                          out=np.full_like(M, np.inf))) > maxdtt)
                       for c in (0.0, a0[:, None]))
        coh_ok0, coh_ok = coh_ok & gate0, coh_ok & gate
    # non-finite windows (no maximum inside the delay search, NaN data) are
    # not measurements
    valid, valid0 = (c & err_ok & np.isfinite(M) & np.isfinite(EM)
                     & np.isfinite(MCOH) for c in (coh_ok, coh_ok0))
    # weights 1/EM; EM == 0 (perfect fit) gets the largest weight, via the
    # smallest positive EM
    _pos = EM[(valid | valid0) & (EM > 0) & np.isfinite(EM)]
    _em_floor = float(np.min(_pos)) if _pos.size else 1e-12
    w_all = 1.0 / np.maximum(np.where(np.isfinite(EM), EM, np.inf), _em_floor) ** 2
    n_valid, n_valid0 = valid.sum(axis=1), valid0.sum(axis=1)

    t = tArray
    # the line through the origin (0) and the one with an intercept
    y, y0 = np.where(valid, M, 0.0), np.where(valid0, M, 0.0)
    w2, w20 = np.where(valid, w_all, 0.0), np.where(valid0, w_all, 0.0)
    m0, em0, _ = _dtt_fit0(w20, t, y0, n_valid0)
    m, em, a, ea, _ = _dtt_fit1(w2, t, y, n_valid)
    if fit == "huber":
        # IRLS: weights w²·h, h = min(1, k·s/|w r|), s = 1.4826·MAD of the
        # weighted residuals of the valid windows (Huber 1964, k = 1.345)
        for _ in range(huber_iter):
            h0 = _huber_factor(np.sqrt(w20) * (y0 - m0[:, None] * t[None, :]), valid0)
            m0, em0, _ = _dtt_fit0(w20 * h0, t, y0, n_valid0)
        for _ in range(huber_iter):
            r1 = y - np.nan_to_num(m)[:, None] * t[None, :] - np.nan_to_num(a)[:, None]
            h1 = _huber_factor(np.sqrt(w2) * r1, valid)
            m, em, a, ea, _ = _dtt_fit1(w2 * h1, t, y, n_valid)
        # errors of the M-estimator (sandwich), not of the reweighted LS
        em0 = _huber_se(w20, t, y0 - np.nan_to_num(m0)[:, None] * t[None, :],
                        valid0, n_valid0, intercept=False)[0]
        em, ea = _huber_se(w2, t, y - np.nan_to_num(m)[:, None] * t[None, :]
                           - np.nan_to_num(a)[:, None], valid, n_valid,
                           intercept=True)
        em = np.where(np.isfinite(m), em, np.nan)
        ea = np.where(np.isfinite(m), ea, np.nan)
        em0 = np.where(np.isfinite(m0), em0, np.nan)
    elif fit != "ls":
        raise ValueError(f"mwcs_dtt_fit: fit must be 'huber' or 'ls', not {fit!r}")
    # Floor: the errors propagated from the per-window errors (calibrated,
    # see mwcs_windows): with few windows the residuals underestimate them
    pm0 = _dtt_propagated(w20, t, n_valid0)[0]
    _, pm, pa = _dtt_propagated(w2, t, n_valid)
    em0, em, ea = np.fmax(em0, pm0), np.fmax(em, pm), np.fmax(ea, pa)
    # overlapping windows share data: the residuals are correlated
    if len(tArray) > 1:
        F = mwcs_window_overlap(float(wlen), float(np.median(np.diff(np.sort(tArray)))))
        em0, em, ea = em0 * np.sqrt(F), em * np.sqrt(F), ea * np.sqrt(F)

    # At least one degree of freedom (m0: 2 windows, m and a: 3). The
    # errors keep the floor propagated from the per-window errors above:
    # with few windows the residuals alone gave 4-5x too small errors
    # (red team, 2026-12-07). The 5/4 minimum of then left most days NaN
    # with published settings (Axial Seamount, Lee et al. 2024).
    few0 = n_valid0 < 2
    few1 = n_valid < 3
    m0, em0 = np.where(few0, np.nan, m0), np.where(few0, np.nan, em0)
    m, em = np.where(few1, np.nan, m), np.where(few1, np.nan, em)
    a, ea = np.where(few1, np.nan, a), np.where(few1, np.nan, ea)
    good = ~(few0 & few1)

    # phase test: a current trace decorrelated from the reference
    p = np.full(n_times, np.nan)
    if gamma is not None and pmax and len(tindex):
        p = mwcs_phase_pvalue(gamma, tArray, tindex, maxdtt)
        late = np.flatnonzero((a0 != 0) & (p > pmax))
        if late.size:
            # a clock error turns the phases: again without the constant. Its
            # value was chosen on the same data: p times the number of
            # different constants within a quarter window, 1 + wlen f_max, and
            # 5 so that this second chance adds at most pmax / 5
            v = 2 * np.pi * np.asarray(gamma["gbin"], int) * float(gamma["df"]) / int(gamma["padd"])
            g2 = {k: (x[late] if isinstance(x, np.ndarray) and x.ndim == 3
                      and x.shape[0] == n_times else x) for k, x in gamma.items()}
            g2["gamma"] = g2["gamma"] * np.exp(-1j * v[None, None, :] * a0[late, None, None])
            trials = 5 * (1 + float(wlen) * v.max() / (2 * np.pi))
            p2 = np.minimum(1.0, trials * mwcs_phase_pvalue(g2, tArray, tindex, maxdtt))
            p[late] = np.fmin(p[late], p2)
            # m0 has no constant: the clock error is in it
            m0[late], em0[late] = np.nan, np.nan
        dec = np.isfinite(p) & (p > pmax)
        for arr in (m0, em0, m, em, a, ea):
            arr[dec] = np.nan
        good = good & ~dec

    # mean coherence of the windows passing the coherence and dt/t gates
    # (the error gate does not change it, as before)
    keep = coh_ok & np.isfinite(MCOH)
    mcoh = (np.where(keep, MCOH, 0.0).sum(axis=1)
            / np.maximum(keep.sum(axis=1), 1))
    return {"m": m, "em": em, "a": a, "ea": ea, "m0": m0, "em0": em0,
            "mcoh": mcoh, "good": good, "tindex": tindex, "valid": valid, "p": p}

def coda_lag_start(mode, minlag, v=None, dist=0.0, single=False,
                   ac_minlag=None) -> float:
    """Start of the lag window (s), for MWCS, stretching and WCT.

    *ac_minlag* for single-station pairs (when given), else *minlag*
    (``static``) or ``dist / v + minlag`` (``dynamic``; static without *v*).
    """
    if single and ac_minlag is not None:
        return float(ac_minlag)
    minlag = float(minlag)
    if str(mode or "static").lower() == "dynamic" and v and float(v) > 0:
        return float(dist or 0.0) / float(v) + minlag
    return minlag


def resolve_wct_lag_min(dtt_params, dist: float, single: bool = False) -> float:
    """Resolve the coda lag minimum for WCT dt/t computation.

    :param dtt_params: Params object with ``wavelet_dtt`` attributes.
    :param dist: Interstation distance in km (used for dynamic lag).
    :param single: Single-station pair (starts at ``wct_ac_minlag``).
    :returns: Lag minimum in seconds.
    """
    fp = dtt_params.wavelet_dtt
    return coda_lag_start(fp.wct_lag, fp.wct_minlag, fp.wct_v, dist,
                          single=single, ac_minlag=fp.wct_ac_minlag)


def _wct_nt(params, default=0.25):
    """``wavelet.wct_nt`` of a merged params object.

    The time smoothing the WCT errors depend on; *default* if the wavelet layer
    is absent.
    """
    try:
        return float(params.wavelet.wct_nt)
    except (AttributeError, KeyError, TypeError, ValueError):
        logger.debug("wct_nt not in the params: WCT errors for nt = %g", default)
        return default


def compute_wct_dtt_batch(freqs, taxis, WXamp, Wcoh, WXdt, dtt_params, dist: float = 0.0,
                          autocorrelation: bool = False,
                          kappa=None, lagmap=None, single_station=None):
    """dt/t, error and coherence of one WCT time step, shared by the fused s08 path and s09.

    :param WXamp, Wcoh, WXdt: ``(freqs, taxis)`` amplitude, coherence, delay.
    :param dtt_params: params with the ``wavelet_dtt`` layer.
    :param dist: interstation distance (km), for the dynamic lag window.
    :param autocorrelation: ``wct_sides = both`` uses the positive lags only.
    :param single_station: lag window starts at ``wct_ac_minlag`` (default:
        *autocorrelation*).
    :param kappa, lagmap: ``KAPPA`` and ``TEFF`` of the WCT file
        (:func:`~msnoise.core.signal.wct_kappa`, :func:`~msnoise.core.signal.wct_lagmap`).
    :returns: ``(dtt, err, coh, freqs_subset)``.
    """
    from .signal import compute_wct_dtt, get_wct_avgcoh
    from .io import _wct_ns

    fp = dtt_params.wavelet_dtt
    if single_station is None:
        single_station = autocorrelation
    lag_min = resolve_wct_lag_min(dtt_params, dist, single=single_station)
    freqmin = fp.wct_dtt_freqmin
    freqmax = fp.wct_dtt_freqmax
    coda_cycles = int(fp.wct_codacycles)
    width = float(fp.wct_width)
    _sides = fp.wct_sides.lower()
    if autocorrelation and _sides == "both":
        _sides = "right"

    dtt_row, err_row, _ = compute_wct_dtt(
        freqs, taxis, WXamp, Wcoh, WXdt,
        lag_min=lag_min,
        coda_cycles=coda_cycles,
        width=width,
        mincoh=fp.wct_mincoh,
        maxdtt=float(fp.wct_maxdtt) or None,
        min_nonzero=fp.wct_min_nonzero,
        freqmin=freqmin,
        freqmax=freqmax,
        sides=_sides,
        nt=_wct_nt(dtt_params),
        fit=fp.wct_fit.lower(),
        kappa=kappa,
        lagmap=lagmap,
        pmax=float(fp.wct_pmax),
        ns=_wct_ns(dtt_params),
    )
    coh_row = get_wct_avgcoh(
        freqs, taxis, Wcoh,
        freqmin=freqmin,
        freqmax=freqmax,
        lag_min=lag_min,
        coda_cycles=coda_cycles,
        width=width,
        sides=_sides,
    )
    mask = (freqs >= freqmin) & (freqs <= freqmax)
    freqs_subset = freqs[mask]
    return dtt_row, err_row, coh_row, freqs_subset


def build_wct_dtt_dataset(dates_list, dtt_rows, err_rows, coh_rows, freqs_subset):
    """Build a sorted xarray Dataset of WCT dt/t results.

    Shared between the fused save path in s08 and the save path in s09.

    :param dates_list: List of datetime64 timestamps.
    :param dtt_rows: List of 1-D dt/t arrays (one per date).
    :param err_rows: List of 1-D error arrays.
    :param coh_rows: List of 1-D average-coherence arrays.
    :param freqs_subset: 1-D frequency array for the DTT band.
    :returns: :class:`xarray.Dataset` with variables ``DTT``, ``ERR``, ``COH``
        and dims ``(times, frequency)``, sorted by ``times``.
    """
    import numpy as np
    import xarray as xr

    dates_arr = np.array(dates_list, dtype="datetime64[ns]")
    sort_idx  = np.argsort(dates_arr)
    return xr.Dataset({
        "DTT": xr.DataArray(
            np.array(dtt_rows)[sort_idx],
            dims=["times", "frequency"],
            coords={"times": dates_arr[sort_idx], "frequency": freqs_subset},
        ),
        "ERR": xr.DataArray(
            np.array(err_rows)[sort_idx],
            dims=["times", "frequency"],
            coords={"times": dates_arr[sort_idx], "frequency": freqs_subset},
        ),
        "COH": xr.DataArray(
            np.array(coh_rows)[sort_idx],
            dims=["times", "frequency"],
            coords={"times": dates_arr[sort_idx], "frequency": freqs_subset},
        ),
    })
