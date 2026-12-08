"""MSNoise core computation functions — cross-correlation, whitening, MWCS.

Moved from ``msnoise/move2obspy.py``.
"""

__all__ = [
    "mwcs",
    "myCorr2",
    "pcc_xcorr",
    "smooth",
    "whiten",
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
import scipy
import scipy.fft as sf

import scipy.optimize
import scipy.signal
from scipy.stats import scoreatpercentile
from obspy.signal.invsim import cosine_taper


logger = logging.getLogger(__name__)

_MYCORR2_CHUNK = 64  # pairs per tile — tuned for L2 cache locality


def myCorr2(data, maxlag, energy, index, plot=False, nfft=None,
            normalized=False):
    """Compute cross-correlations for all requested station pairs.

    Tiled-batch implementation: processes pairs in chunks of ``_MYCORR2_CHUNK``
    to amortise Python loop overhead while keeping peak memory bounded.
    Faster than the original per-pair loop for N > ~50 stations (~2-3x for
    N=200-500); falls back gracefully to near-loop speed for small N.

    :type data: :class:`numpy.ndarray`
    :param data: 2-D array ``(n_stations, nfft)`` containing the FFT of each
        pre-whitened time series.
    :type maxlag: int
    :param maxlag: Output half-length in samples; CCF returned over
        ``[-maxlag : maxlag]`` (length ``2*maxlag + 1``).
    :type energy: :class:`numpy.ndarray`
    :param energy: Per-station RMS energy ``(n_stations,)`` used for POW
        normalisation.
    :type index: list
    :param index: List of ``(ccf_id, sta1_idx, sta2_idx)`` tuples.
    :type normalized: str or bool
    :param normalized: ``"POW"``, ``"MAX"``, ``"ABSMAX"``, or falsy for none.
    :rtype: dict
    :returns: ``{ccf_id: ccf_array}`` for every pair in *index*.

    .. note::

        **Amplitude scale.** ``sf.ifft`` already applies its own ``1/nfft``,
        and the result is divided by ``Nt == nfft`` a second time: a fixed
        ``1/nfft**2`` factor on the spectral product.  How the CCF amplitude
        then depends on the FFT length depends on the spectra: for whitened
        spectra (unit modulus) it scales as ``1/nfft``; for raw spectra,
        whose energy grows with the window length, it is nearly independent
        of ``nfft``.  This is the historical MSNoise convention and is kept
        for backward compatibility.  Since ``nfft =
        next_fast_len(npts)`` is recomputed per window in
        :mod:`~msnoise.s03_compute_no_rotation`, two windows of a day with
        different ``npts`` enter the daily stack at slightly different
        amplitudes.  This is irrelevant for every dv/v method (MWCS, WCT and
        stretching are all scale-invariant) and for any
        ``cc_normalisation`` other than ``NO``, but it does affect raw CCF
        amplitudes.
    """
    if not index:
        return {}

    maxlag  = int(np.round(maxlag))
    Nt      = data.shape[1]
    ids     = [item[0] for item in index]
    sta1s   = np.array([item[1] for item in index], dtype=int)
    sta2s   = np.array([item[2] for item in index], dtype=int)
    n_pairs = len(ids)

    # Lag-window index (same for all pairs).  ``folded`` below is
    # ``[raw[1:Nt], raw[0:Nt]]`` → 2*Nt - 1 samples spanning lags
    # -(Nt-1) … +(Nt-1), so maxlag cannot exceed Nt-1.  The old code had a
    # separate ``maxlag == Nt`` branch that sized the output buffer at 2*Nt
    # and therefore raised a broadcast error; clamping instead keeps a single
    # code path and always returns a usable CCF.
    if maxlag > Nt - 1:
        logger.warning(
            "myCorr2: maxlag=%i exceeds the %i available lags for nfft=%i; "
            "clamping to %i", maxlag, Nt - 1, Nt, Nt - 1)
        maxlag = Nt - 1
    tcorr   = np.arange(-(Nt - 1), Nt)
    dN      = np.where(np.abs(tcorr) <= maxlag)[0]
    out_len = len(dN)
    min_len = 2 * maxlag + 1

    folded_all = np.empty((n_pairs, out_len), dtype=np.float64)

    # ── Tiled batch: chunk pairs to stay cache-friendly ─────────────────
    for start in range(0, n_pairs, _MYCORR2_CHUNK):
        end = min(start + _MYCORR2_CHUNK, n_pairs)
        s1  = sta1s[start:end]
        s2  = sta2s[start:end]

        # Cross-spectrum for this chunk
        cross  = np.conj(data[s1]) * data[s2]                # (chunk, nfft)
        raw    = np.real(sf.ifft(cross, n=nfft, axis=1)) / Nt
        folded = np.concatenate(
            [raw[:, -(Nt - 1):], raw[:, :Nt + 1]], axis=1
        )                                                     # (chunk, 2*Nt)

        # Normalisation applied before lag trim (preserves legacy behaviour:
        # the max is computed over the full folded CCF, not just the lag window)
        if normalized == "POW":
            norms = energy[s1] * energy[s2]
            norms = np.where(norms != 0, norms, 1.0)
            folded /= norms[:, None]
        elif normalized == "MAX":
            mx = folded.max(axis=1, keepdims=True)
            mx[mx == 0] = 1.0
            folded /= mx
        elif normalized == "ABSMAX":
            mx = np.abs(folded).max(axis=1, keepdims=True)
            mx[mx == 0] = 1.0
            folded /= mx

        # Lag trim
        folded_all[start:end] = folded[:, dN]

    return {
        ids[k]: folded_all[k]
        for k in range(n_pairs)
        if folded_all.shape[1] >= min_len
    }

def _analytic_phase(x: np.ndarray, eps_rel: float = 1e-6) -> np.ndarray:
    """Return the amplitude-normalised analytic signal (phase signal) of *x*.

    This is a direct Python translation of ``AnalyticSignal`` + ``AmpNorm``
    from FastPCC (:footcite:t:`Ventosa2019` / :footcite:t:`Ventosa2023`):

    1. FFT of real *x*
    2. Zero negative-frequency bins, double positive-frequency bins → analytic
    3. IFFT → complex envelope  ``X_a[n] = x[n] + i·H{x[n]}``
    4. Divide each sample by its magnitude (+ eps for numerical safety)
       so every sample lies on the complex unit circle.

    :param x: 1-D real time series.
    :param eps_rel: Stability floor = ``eps_rel * max|X_a|``. Matches
        FastPCC's ``AmpNormf`` (which uses ``1e-6 * sqrt(max_power)``).
    :returns: Complex array of the same length as *x*, ``|y[n]| ≤ 1``.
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
    Xa = scipy.signal.hilbert(X, axis=1)
    amp = np.abs(Xa)
    row_max = amp.max(axis=1, keepdims=True)
    eps = eps_rel * np.where(row_max > 0, row_max, 1e-30)
    return Xa / (amp + eps)


def pcc_xcorr(data, maxlag, energy, index, plot=False, nfft=None,
              normalized=False):
    """Phase Cross-Correlation v=2 (PCC2) — pure NumPy/SciPy implementation.

    Replaces the former dependency on the unmaintained ``phasecorr`` package
    with a self-contained translation of the FFT-accelerated ``pcc2_set``
    routine from FastPCC (:footcite:t:`Ventosa2019`; :footcite:t:`Ventosa2023`).

    **Algorithm** (as FastPCC ``pcc2_set``, but with the conjugate on the
    first trace, the MSNoise CC convention: the lags are the mirror of
    FastPCC's):

    1. Compute the amplitude-normalised analytic signal (phase signal)
       ``φ[n] = X_a[n] / |X_a[n]|`` for each trace — amplitude information
       is discarded entirely, so the result is insensitive to amplitude
       transients (earthquakes, glitches) without explicit temporal
       normalisation.
    2. Zero-pad to ``Nz = next_fast_len(N + maxlag)`` to avoid circular
       wrap-around (linear cross-correlation).
    3. Compute ``PCC2(lag) = IFFT(conj(FFT(φ1)) · FFT(φ2)) / (Nz · N)``
       for every pair in *index* — O(N log N), same cost as GNCC.

    :type data: :class:`numpy.ndarray`
    :param data: 2-D **time-domain** array ``(n_stations, N)``; real-valued.
        Unlike :func:`myCorr2`, PCC2 requires the time-domain input because
        the Hilbert transform must be computed before any FFT.
    :type maxlag: int or float
    :param maxlag: Half-length of output CCF in **samples**.
    :param energy: Unused (kept for API compatibility with :func:`myCorr2`).
    :param index: List of ``(ccf_id, sta1_idx, sta2_idx)`` tuples.
    :param normalized: ``"MAX"`` or ``"ABSMAX"`` to normalise output; falsy
        for none. (``"POW"`` is meaningless for PCC2 since amplitudes are
        discarded; it is silently ignored.)
    :rtype: dict
    :returns: ``{ccf_id: ccf_array}`` of length ``2*maxlag + 1`` per pair.

    .. note::

        **Biased estimator.** The sum is divided by the fixed ``N`` rather
        than by the ``N - |lag|`` samples that actually overlap, so PCC2
        carries a triangular taper of ``(N - |lag|) / N`` across the lag
        window (≈3 % at ``maxlag = 0.03 N``).  Like :func:`myCorr2` it
        uses a fixed normalisation, but PCC amplitudes are bounded by 1 and
        are not on the same scale as CC amplitudes: compare shapes and
        arrival times, not absolute values.

    .. rubric:: References

    .. footcite:p:`Ventosa2019,Ventosa2023`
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

    corr = {}
    for ccf_id, sta1, sta2 in index:
        # Cross-spectrum → IFFT → real part
        xcorr_full = np.real(sf.ifft(np.conj(PHASE[sta1]) * PHASE[sta2]))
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

def whiten(data, Nfft, delta, freqmin, freqmax, plot=False, returntime=False):
    """Spectral whitening (1-bit / brutal mode) for a single real trace.

    Computes the FFT of *data*, normalises the amplitude to unity in the
    passband ``[freqmin, freqmax]``, and returns the result.  A 100-sample
    cosine taper transitions smoothly to zero outside the passband, ensuring
    no sharp spectral edges.  This is the "brutal" whitening described by
    :footcite:t:`Bensen2007` (their Section 2.2).

    .. math::

        \\tilde{X}[k] = \\exp\\!\\left(i\\,\\arg X[k]\\right)
        \\qquad \\text{for } \\nu_k \\in [f_\\text{low},\\, f_\\text{high}]

    Bins outside the passband are zeroed (with a cosine-tapered transition
    region); Hermitian symmetry is enforced so that the inverse FFT yields a
    real signal.

    :type data: :class:`numpy.ndarray`
    :param data: 1-D real time series.
    :type Nfft: int
    :param Nfft: FFT length (zero-padding if larger than ``len(data)``).
    :type delta: float
    :param delta: Sampling interval in seconds (``1 / sampling_rate``).
    :type freqmin: float
    :param freqmin: Lower passband frequency (Hz).
    :type freqmax: float
    :param freqmax: Upper passband frequency (Hz).
    :type plot: bool
    :param plot: Show a diagnostic plot of the whitening stages (default False).
    :type returntime: bool
    :param returntime: If True, return the whitened time-domain signal instead
        of the frequency-domain array.
    :rtype: :class:`numpy.ndarray`
    :returns: Whitened one-sided FFT array (complex) of length ``Nfft``, or the
        corresponding real time-domain signal if *returntime* is True.
    """
    if plot:
        import matplotlib.pyplot as plt
        plt.subplot(411)
        plt.plot(np.arange(len(data)) * delta, data)
        plt.xlim(0, len(data) * delta)
        plt.title('Input trace')

    Napod = 100
    Nfft = int(Nfft)
    # Positive-frequency bins are 0 … (Nfft-1)//2 — which is Nfft//2 - 1 for
    # even Nfft but Nfft//2 for odd Nfft (next_fast_len can return 9, 15, 25,
    # 27, 45, 75, 81, 125 …), hence (Nfft - 1) // 2 + 1 rather than Nfft // 2.
    freqVec = sf.fftfreq(Nfft, d=delta)[:(Nfft - 1) // 2 + 1]
    J = np.where((freqVec >= freqmin) & (freqVec <= freqmax))[0]
    if J.size == 0:
        raise ValueError(
            f"whiten: no FFT bin falls inside the [{freqmin:g}, {freqmax:g}] Hz "
            f"passband (Nfft={Nfft}, delta={delta:g} s → bin width "
            f"{1.0 / (Nfft * delta):g} Hz, Nyquist {0.5 / delta:g} Hz)")
    low = J[0] - Napod
    if low <= 0:
        low = 1

    porte1 = J[0]
    porte2 = J[-1]
    high = J[-1] + Napod
    if high > Nfft / 2:
        high = int(Nfft // 2)

    FFTRawSign = sf.fft(data, Nfft)

    if plot:
        plt.subplot(412)
        axis = np.arange(len(FFTRawSign))
        plt.plot(axis[1:], np.abs(FFTRawSign[1:]))
        plt.xlim(0, max(axis))
        plt.title('FFTRawSign')

    # Left tapering:
    FFTRawSign[0:low] *= 0
    FFTRawSign[low:porte1] = np.cos(
        np.linspace(np.pi / 2., np.pi, porte1 - low)) ** 2 * np.exp(
        1j * np.angle(FFTRawSign[low:porte1]))
    # Pass band:
    FFTRawSign[porte1:porte2] = np.exp(1j * np.angle(FFTRawSign[porte1:porte2]))
    # Right tapering:
    FFTRawSign[porte2:high] = np.cos(
        np.linspace(0., np.pi / 2., high - porte2)) ** 2 * np.exp(
        1j * np.angle(FFTRawSign[porte2:high]))
    FFTRawSign[high:] *= 0

    # Hermitian symmetry (because the input is real): X[Nfft-k] = conj(X[k])
    # for k = 1 … (Nfft-1)//2.  Writing it in terms of (Nfft-1)//2 rather than
    # Nfft//2 keeps it correct for odd Nfft, where the old slice left the
    # first negative-frequency bin untouched.
    nneg = (Nfft - 1) // 2
    FFTRawSign[Nfft - nneg:] = FFTRawSign[1:nneg + 1].conjugate()[::-1]

    if plot:
        plt.subplot(413)
        axis = np.arange(len(FFTRawSign))
        plt.axvline(low, c='g')
        plt.axvline(porte1, c='g')
        plt.axvline(porte2, c='r')
        plt.axvline(high, c='r')

        plt.axvline(Nfft - high, c='r')
        plt.axvline(Nfft - porte2, c='r')
        plt.axvline(Nfft - porte1, c='g')
        plt.axvline(Nfft - low, c='g')

        plt.plot(axis, np.abs(FFTRawSign))
        plt.xlim(0, max(axis))

        wdata = np.real(sf.ifft(FFTRawSign, Nfft))
        plt.subplot(414)
        plt.plot(np.arange(len(wdata)) * delta, wdata)
        plt.xlim(0, len(wdata) * delta)
        plt.show()
    if returntime:
        return np.real(sf.ifft(FFTRawSign, Nfft))[:len(data)]
    return FFTRawSign

def _whiten_taper(Nfft, low, high, porte1, porte2):
    """Spectral window of :func:`whiten2` on the ``Nfft // 2 + 1``
    non-negative frequencies: 0 below *low*, cos² up to *porte1*, 1 to
    *porte2*, cos² down to 0 at *high*, 0 above."""
    taper = np.ones(Nfft // 2 + 1)
    taper[0:low] *= 0
    taper[low:porte1] *= np.cos(np.linspace(np.pi / 2., 0, porte1 - low)) ** 2
    taper[porte2:high] *= np.cos(
        np.linspace(0., np.pi / 2., high - porte2)) ** 2
    taper[high:] *= 0
    return taper


def band_window(Nfft, low, high, porte1, porte2):
    """The :func:`whiten2` window on the full (two-sided) FFT of length
    *Nfft*. Multiplying a spectrum by it limits it to the filter band again,
    e.g. after a clip or one-bit in the time domain
    (``cc.clip_after_whiten``), which spreads energy out of the band (odd
    harmonics: a quarter of the power for one-bit)."""
    t = _whiten_taper(Nfft, low, high, porte1, porte2)
    full = np.zeros(Nfft)
    full[:Nfft // 2 + 1] = t
    nneg = (Nfft - 1) // 2
    if nneg:
        full[Nfft - nneg:] = t[1:nneg + 1][::-1]
    return full


def whiten2(fft, Nfft, low, high, porte1, porte2, psds, whiten_type):
    """Vectorised in-place spectral whitening for a batch of pre-computed FFTs.

    Operates on the one-sided positive-frequency half of each FFT row and
    enforces Hermitian symmetry afterward. Three modes are available via
    *whiten_type*, corresponding to the normalisation strategies described
    by :footcite:t:`Bensen2007`:

    - **brutal** (default) — one-bit normalisation: amplitude set to unity
      inside the passband with a cosine taper at both edges:

      .. math::

          \\tilde{X}[k] = \\exp\\!\\left(i\\,\\arg X[k]\\right)

    - **HANN** — one-bit normalisation weighted by a Hann window across the
      passband, smoothly tapering the spectral amplitude:

      .. math::

          \\tilde{X}[k] = \\frac{X[k]}{|X[k]|}\\cdot w_\\text{Hann}[k]

    - **PSD** — divide by a pre-computed smoothed PSD, then clip outlier bins
      at the 5th–95th percentile to suppress spectral spikes:

      .. math::

          \\tilde{X}[k] = \\operatorname{clip}\\!\\left(
              \\frac{X[k]}{S[k]},\\,-A,\\,A
          \\right)

      where :math:`S[k]` is the smoothed PSD and :math:`A` is the RMS of
      the non-outlier bins.

    :type fft: :class:`numpy.ndarray`
    :param fft: 2-D complex array ``(n_traces, Nfft)`` of pre-computed FFTs.
        **Modified in-place.**
    :type Nfft: int
    :param Nfft: FFT length (must match ``fft.shape[1]``).
    :type low: int
    :param low: Bin index where the left cosine taper begins (below passband).
    :type high: int
    :param high: Bin index where the right cosine taper ends (above passband).
    :type porte1: int
    :param porte1: First bin of the flat passband.
    :type porte2: int
    :param porte2: Last bin of the flat passband.
    :type psds: :class:`numpy.ndarray` or None
    :param psds: Smoothed PSD array ``(n_traces, Nfft//2+1)``; used only
        when *whiten_type* is ``"PSD"``.
    :type whiten_type: str
    :param whiten_type: One of ``"brutal"`` (default), ``"HANN"``, or
        ``"PSD"``.
    :returns: None (modifies *fft* in-place).
    """
    taper = _whiten_taper(Nfft, low, high, porte1, porte2)

    hann = scipy.signal.windows.hann(porte2 - porte1 + 1)  # / float(porte2-porte1)
    nneg = (Nfft - 1) // 2   # number of negative-frequency bins

    for i in range(fft.shape[0]):
        if whiten_type == "PSD":
            np.divide(fft[i][:Nfft // 2 + 1], psds[i], out=fft[i][:Nfft // 2 + 1],
                      where=psds[i] > 0)
            fft[i][:Nfft // 2 + 1] *= taper
            tmp = fft[i, porte1:porte2]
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
            # std() of a (zero-mean) complex spectrum == RMS of its magnitudes,
            # which is the "A" of the docstring formula.
            rms = float(tmp[not_outliers].std()) if not_outliers.size else 0.0
            if rms > 0:
                scale = np.ones_like(amp)
                np.divide(rms, amp, out=scale, where=amp > rms)
                fft[i, porte1:porte2] = tmp * scale
            fft[i, 0:low] *= 0
            fft[i, high:] *= 0
        elif whiten_type == "HANN":
            np.divide(fft[i], np.abs(fft[i]), out=fft[i], where=fft[i]!=0)
            fft[i][:porte1] *= 0.0
            fft[i][porte1:porte2 + 1] *= hann
            fft[i][porte2 + 1:] *= 0.0
        else:
            # print("Doing the classic Brutal Whiten")
            # a bin with no energy has no phase: it stays 0 (exp(1j·angle(0))
            # would be 1, turning an all-zero trace into a flat spectrum)
            empty = fft[i] == 0
            # Left tapering:
            fft[i, 0:low] *= 0
            fft[i, low:porte1] = np.cos(
                np.linspace(np.pi / 2., np.pi, porte1 - low)) ** 2 * np.exp(
                1j * np.angle(fft[i, low:porte1]))
            # Pass band:
            fft[i, porte1:porte2] = np.exp(1j * np.angle(fft[i, porte1:porte2]))
            # Right tapering:
            fft[i, porte2:high] = np.cos(
                np.linspace(0., np.pi / 2., high - porte2)) ** 2 * np.exp(
                1j * np.angle(fft[i, porte2:high]))
            fft[i, high:] *= 0
            fft[i, empty] = 0

        # Hermitian symmetry (because the input is real): X[Nfft-k] =
        # conj(X[k]) for k = 1 … (Nfft-1)//2 — correct for odd Nfft too.
        fft[i, Nfft - nneg:] = np.conjugate(fft[i, 1:nneg + 1])[::-1]

def smooth(x, window='boxcar', half_win=3):
    """Smooth a 1-D array with a symmetric window.

    Pads the signal by reflection at both ends (length ``2*half_win + 1``)
    to reduce boundary effects, then convolves with a normalised window.

    :type x: :class:`numpy.ndarray`
    :param x: 1-D input array.
    :type window: str
    :param window: ``"boxcar"`` (uniform, default) or ``"hanning"``.
    :type half_win: int
    :param half_win: Half-width of the window; full width = ``2*half_win+1``.
    :rtype: :class:`numpy.ndarray`
    :returns: Smoothed array, same length as *x*.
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
    """Moving Window Cross-Spectrum (MWCS) time-delay measurement.

    Both time series are sliced into overlapping windows. Each window is
    mean-adjusted and cosine-tapered (85%) before being Fourier-transformed.

    The cross-spectrum between the reference and current windows is:

    .. math::

        X(\\nu) = F_\\text{ref}(\\nu)\\, F_\\text{cur}^*(\\nu)

    where :math:`{}^*` denotes complex conjugation. :math:`X(\\nu)` is smoothed
    by convolution with a Hanning window. Cross-coherency is then:

    .. math::

        C(\\nu) = \\frac{
            \\left| \\overline{X(\\nu)} \\right|
        }{
            \\sqrt{
                \\overline{\\left|F_\\text{ref}(\\nu)\\right|^2}\\;
                \\overline{\\left|F_\\text{cur}(\\nu)\\right|^2}
            }
        }

    where the over-bar denotes smoothing. The phase of :math:`X` is smoothed
    over ``smoothing_half_win`` bins; the coherence over ``coh_smoothing``
    independent frequencies (:math:`1/T`, :math:`T` the window length) on each
    side, so that it is low for noise (with 5 bins of a 4×-padded spectrum,
    about one independent frequency, pure noise gives :math:`C \\approx 0.8`).
    The mean coherence per window is the mean of :math:`C(\\nu)` over the
    frequency band.

    The phase of :math:`X(\\nu)` is linearly proportional to frequency:

    .. math::

        \\phi_j = 2\\pi\\,\\delta t\\,\\nu_j

    so the time delay :math:`\\delta t` is the slope of a weighted line
    through the origin over the frequency band. With ``delay="coherent"`` it
    maximises the weighted coherent sum
    :math:`\\mathrm{Re}\\sum_j w_j^2\\, e^{i(\\phi_j - \\nu_j \\delta t)}` (grid
    search, then Gauss-Newton on the wrapped residuals: no unwrapping, robust
    at low coherence); with ``delay="unwrap"`` the phase is unwrapped and
    fitted by weighted least squares (:footcite:t:`Clarke2011`, extending
    :footcite:t:`Poupinet1984`). Weights incorporate both cross-spectral
    amplitude and coherence. The slope error is:

    .. math::

        e_m = \\sqrt{
            \\frac{\\hat{\\sigma}^2}{\\sum_j w_j^2\\,\\nu_j^2}
        }, \\qquad
        \\hat{\\sigma}^2 =
            \\frac{\\sum_j w_j^2\\,(\\phi_j - m\\,\\nu_j)^2}{N-1}

    where :math:`w_j` are the per-sample weights (in the
    :math:`1/\\sigma` convention used by ObsPy's ``linear_regression``) and
    :math:`\\nu_j` are the angular frequencies.

    Returns one row per moving window: central lag time, :math:`\\delta t`,
    error, and mean coherence.

.. warning::

    The time series will not be filtered before computing the cross-spectrum!
    They should be band-pass filtered around the `freqmin`-`freqmax` band of
    interest beforehand.

.. warning::

    With ``delay="unwrap"`` the phase is unwrapped **inside**
    ``[freqmin, freqmax]`` only. This is valid as long as
    :math:`|\\delta t| < 1 / (2\\,f_\\text{min})`: 0.25 s at 2 Hz, reached by a
    1 % dv/v at 25 s of lag. The coherent search (default) covers ±half a
    window and gives NaN when the maximum is on its edge. Before MSNoise 2.0 the
    unwrap started at DC, which let cycle slips in the incoherent sub-``freqmin``
    bins add a constant :math:`2\\pi k` to the whole band and produce isolated
    spurious ``dt`` values.

:type current: :class:`numpy.ndarray`
:param current: The "Current" timeseries
:type reference: :class:`numpy.ndarray`
:param reference: The "Reference" timeseries
:type freqmin: float
:param freqmin: The lower frequency bound to compute the dephasing (in Hz)
:type freqmax: float
:param freqmax: The higher frequency bound to compute the dephasing (in Hz)
:type df: float
:param df: The sampling rate of the input timeseries (in Hz)
:type tmin: float
:param tmin: The leftmost time lag (used to compute the "time lags array")
:type window_length: float
:param window_length: The moving window length (in seconds)
:type step: float
:param step: The step to jump for the moving window (in seconds)
:type smoothing_half_win: int
:param smoothing_half_win: If different from 0, defines the half length of
    the smoothing hanning window (bins) of the cross-spectrum phase.
:type coh_smoothing: float
:param coh_smoothing: Half length of the coherence smoothing, in independent
    frequencies (multiples of ``1 / window_length``). 0: the phase smoothing
    (MSNoise < 2.0).
:type delay: str
:param delay: ``"coherent"`` (default) or ``"unwrap"`` (MSNoise < 2.0).

:rtype: :class:`numpy.ndarray`
:returns: [time_axis,delta_t,delta_err,delta_mcoh]. time_axis contains the
    central times of the windows. The three other columns contain dt, error and
    mean coherence for each window.

    .. footbibliography::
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
    """:func:`_smooth_spectrum` of *a*, returned for bins ``i0 … i1`` only:
    the same values, computed on those bins and *len(win)* neighbours each
    side (circularly) instead of the whole padded spectrum."""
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
    """Equivalent noise bandwidth (bins of the unpadded window) of the
    power of the MWCS taper: :math:`n\\sum w^4 / (\\sum w^2)^2` (1.74 for
    the 85 % cosine taper)."""
    w2 = cosine_taper(max(int(n), 8), p) ** 2
    return float(w2.size * np.sum(w2 * w2) / np.sum(w2) ** 2)


def mwcs_bin_correlation(bins_per_frequency, smoothing_half_win,
                         window_samples=1000):
    """Number of FFT bins over which the MWCS phase residuals are
    correlated: :math:`B = \\sqrt{(c\\,p)^2 + (4h/3)^2}`, the equivalent
    noise bandwidths (bins) of the two kernels, added in quadrature.

    - *p*: bins per independent frequency (``padd / window_samples``, the
      zero padding). The noise of two bins *k* apart is correlated as
      :math:`|\\hat{w^2}(k)|^2`, the spectrum of the squared taper
      :math:`w`; its sum over *k* (Parseval) is
      :math:`c\\,p`, :math:`c = n\\sum w^4/(\\sum w^2)^2` = 1.74 (85 %
      cosine taper; 1.5 was used before 2.0).
    - *h*: half-width of the Hann phase smoothing ``hann(2h+1)``:
      :math:`(\\sum g)^2/\\sum g^2 = 4h/3` (*h* = 1 does not smooth).

    Calibrated on the mean of the squared errors (Monte Carlo: synthetic
    coda, SNR 2, windows 4–30 s, *h* 0–20, *p* 2–10, with
    :func:`mwcs_error_inflation`): reported / actual variance median 1.04,
    0.55–1.28 (old 1.5 *p*, 2.8 *h*, min(B, n): 1.03, 0.13–1.45). The
    coherence smoothing is not modelled: 0.8 at ``coh_smoothing`` 0, 1.25 at
    15 (7: 1.0).

    Notes (study, not implemented): a window's χ² has only 2.5–8 effective
    degrees of freedom, so the *median* error is 0.75–0.85 of the rms one;
    the 2.8 *h* of MSNoise < 2.0 was fitted to the median. The smoothed
    phase noise also varies with :math:`|R|^2` from bin to bin, which the
    coherence weights do not follow (×1.2 at *h* = 5, ×1.5 at *h* = 10,
    depends on ``coh_smoothing``; these partly cancel in the quadrature
    sum). A linearised sandwich error built from the reference spectrum,
    the kernels and the actual weights has no constant and follows
    ``coh_smoothing`` (actual / reported variance 0.8–1.1, 1.37 at *p* = 10).

    Low SNR: the error is a linearisation around the measured delay. Below
    SNR 2 (in the lag window) the delays of a window have heavy tails (other
    lobes of the coherent sum), which the residuals do not see: rms error /
    std of the delays 0.4–0.85 for the windows above ``dtt_mincoh`` at SNR
    0.5–1 (0.1–1 and 0.5–2 Hz, 6–12 s; 0.9–1.1 at SNR 2–5). Not corrected:
    the dt/t errors take the scatter of the window delays (sandwich) and
    stay calibrated (0.9–1.3 at SNR 0.5–5).
    """
    h = float(smoothing_half_win or 0)
    h = h if h > 1 else 0.0
    c = _taper_enbw(window_samples)
    return float(np.sqrt((c * bins_per_frequency) ** 2 + (4.0 * h / 3.0) ** 2))


def mwcs_error_inflation(bcorr, n):
    """Variance factor of the MWCS delay error for *n* band bins correlated
    over *bcorr* bins: :math:`B\\,\\min\\left(\\frac{n-1}{n-B},\\,2\\right)`.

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
    """Variance inflation of a mean over MWCS windows that overlap:
    :math:`F = \\sum_k \\rho(k\\,\\mathrm{step})`, :math:`\\rho` the overlap of
    the squared tapers (cosine taper 85 %, as :func:`mwcs_windows`) of two
    windows *k* steps apart. 1 without overlap, about ``window/step`` with
    a large overlap."""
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
    """Power spectrum *a* (last axis: the band bins) smoothed by *win*
    within the band only: :math:`\\sum_j g_{k-j} a_j / \\sum_j g_{k-j}`
    over the band bins (no smoothing: the band mean)."""
    from scipy.ndimage import convolve1d
    if win is None:
        return np.broadcast_to(a.mean(axis=-1, keepdims=True), a.shape)
    g = np.real(np.asarray(win))
    num = convolve1d(a, g, axis=-1, mode="constant")
    den = convolve1d(np.ones(a.shape[-1]), g, mode="constant")
    return num / den


def mwcs_null_power_factor(wl, padd, nbins, win=None):
    """Factor :math:`c` of the null variance of the MWCS coherency for the
    normalisation by the measured band-mean power :math:`\\bar P` of the
    current window: to first order (delta method, Gaussian moments)
    :math:`E[|X|^2/\\bar P] = c\\,E|X|^2/E\\bar P`,
    :math:`c = 1 - \\mathrm{Cov}(|X|^2, \\bar P)/(E|X|^2\\,E\\bar P)
    + \\mathrm{Var}\\,\\bar P/(E\\bar P)^2`, with the correlation :math:`\\tau`
    of the FFT bins of the tapered window (*wl* samples, FFT length
    *padd*), over the *nbins* band bins; *win*: the phase smoothing. Close to
    1 (one over the number of independent frequencies of the band)."""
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
    """p-value of the phase consistency of each row of MWCS windows: the
    probability that a current trace independent of the reference agrees
    as well with one dt/t in ``±maxdtt``.

    *gd*: the dict of :func:`mwcs_windows` (``return_gamma=True``). Score:
    the coherencies :math:`\\gamma_{jk} = X_{jk}/\\sqrt{P_{r,jk}\\bar P_{c,j}}`
    of the windows *tindex* (every *q*-th band bin) projected on the phases
    of one dt/t, :math:`Z(m) = \\sum_j \\sum_k \\mathrm{Re}\\,\\gamma_{jk}
    e^{-2\\pi i f_k m t_j}`.

    Null distribution, derived, conditional on the reference: for a
    current trace of white noise, :math:`Z(m)` is linear in its samples,
    :math:`Z = \\mathrm{Re}\\sum_n x_n \\Psi_n(m)` with
    :math:`\\Psi_n = \\sum_j w_{n-s_j}\\Phi_{j,n-s_j}`, :math:`w` the taper
    of window *j* (start :math:`s_j`), :math:`\\Phi_j` the inverse FFT of
    :math:`c_{jp} = R_{jp}\\sum_k g_{k-p}\\,e^{-2\\pi i f_k m t_j}/
    \\sqrt{P_{r,jk}}` (:math:`R` the FFT of the reference window,
    :math:`g` the phase smoothing). So :math:`\\mathrm{Var}\\,Z =
    \\frac{c}{2}\\sum_n|\\Psi_n|^2/\\sum w^2` exactly (window overlap,
    bin correlation and the reference spectrum included), :math:`c` the
    correction for the measured current power
    (:func:`mwcs_null_power_factor`); likewise for :math:`Z'`. The maximum
    :math:`u` of :math:`Z/\\sigma_Z` over :math:`|m| \\le` *maxdtt* is tested
    with the Rice formula, :math:`p = Q(u) + \\frac{e^{-u^2/2}}{2\\pi}
    \\int\\sqrt{\\lambda_2(m)}\\,dm`, :math:`\\lambda_2` the variance of
    the derivative of :math:`Z/\\sigma_Z` (:math:`\\sigma_Z` and
    :math:`\\lambda_2` on 33 values of :math:`m`, once per reference). No
    fitted constant.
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


def mwcs_windows(current, reference, freqmin, freqmax, df, tmin,
                 window_length, step, smoothing_half_win=5, coh_smoothing=7,
                 delay="coherent", effective_time=True, return_gamma=False):
    """MWCS of many current traces at once: the kernel of the ``mwcs`` step.

    Same measurement as :func:`mwcs` (which calls this function with one
    trace), vectorised over traces.

    :param current: ``(n_times, n)`` (or ``(n,)``) current CCFs.
    :param reference: ``(n,)`` reference, or ``(n_times, n)`` one reference
        per trace (rolling reference).
    :param smoothing_half_win: Hann half-width (bins) of the cross-spectrum
        smoothing used for the phase.
    :param coh_smoothing: Hann half-width of the coherence smoothing, in
        independent frequencies (``1 / window_length``); 0 uses
        *smoothing_half_win* (MSNoise < 2.0, coherence ≈ 0.8 on pure noise).
    :param delay: ``"coherent"``: delay maximising the weighted coherent sum
        of the phases (no unwrapping); ``"unwrap"``: least squares on the
        unwrapped phase (MSNoise < 2.0).
    :param effective_time: Return the effective lag of each window instead
        of its centre (see below).
    :returns: ``(t, M, E, MCOH)``: window lags ``(n_windows,)`` and
        delay (s), its error and the mean coherence, each
        ``(n_times, n_windows)``. A window with no coherent bin (e.g. only
        zeros) gives ``M = E = NaN`` and ``MCOH = 0``.
    :param return_gamma: Also return a dict for the phase test of
        :func:`mwcs_dtt_fit` (:func:`mwcs_phase_pvalue`): ``gamma``, the
        coherency :math:`X/\\sqrt{P_r \\bar P_c}` of each window
        ``(n_times, n_windows, n_bins)`` at every *q*-th band bin
        (*q* = ``padd // wl``: one per independent frequency or more;
        ``gbin``, ``gfreq``), the reference spectrum of each window
        (``rspec``, bins ``rbin``: the band and the smoothing margin) and
        power (``pref``), the smoothing ``gwin``, ``wl``, ``padd``, ``st``,
        ``df`` and ``cfac`` (:func:`mwcs_null_power_factor`).

    The delay of a window is that of the lags where its energy is, not of
    its centre: in a coda, the energy within a window is uneven (on
    synthetics the delay of a dv/v was 0.95–1.08 of that at the centre,
    0.99 on average). Fitted at the window centres, dt/t gave 0.94–0.99 of
    the dv/v (noise free, 12-s windows, coda decay 5–40 s, lag windows
    starting at 10–20 s; the shorter the decay, the lower), with the energy
    centroid of the tapered reference window 0.99, with the effective lags
    1.00. *t* is therefore the lag at which the delay of a
    dv/v is measured: the delay of the reference stretched by 0.01 %,
    divided by 0.01 % (the mean of the references for a rolling reference).
    A constant delay (clock error) is measured the same either way.
    A window keeps its centre where the effective lag is not within 0.5–2×
    the centre, within one window of zero lag, or would make *t* decrease.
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
        # lobe; refined by Gauss-Newton below). The coherent sum over the
        # band is unambiguous over the padded window (its DFT period), so
        # delays beyond half a period of freqmin are found too (the old
        # limit 0.5/freqmin clipped 0.25 s at 2 Hz without a flag). A maximum
        # on the edge of the grid is not a measurement: NaN. The coherent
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
    while start + wl <= cur.shape[1]:
        cci = scipy.signal.detrend(cur[:, start:start + wl], type="linear", axis=-1) * tp
        cri = scipy.signal.detrend(ref[..., start:start + wl], type="linear", axis=-1) * tp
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
        tc = t_new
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
    """Median of the finite values of each row of the 2-D *a* (NaN for a
    row without any). Same result as ``np.nanmedian(a, axis=1)``, several
    times faster for the short rows of the dt/t fits."""
    ok = np.isfinite(a)
    n = ok.sum(1)
    srt = np.sort(np.where(ok, a, np.inf), axis=1)
    lo = np.take_along_axis(srt, np.maximum((n - 1) // 2, 0)[:, None], 1)[:, 0]
    hi = np.take_along_axis(srt, np.minimum(n // 2, a.shape[1] - 1)[:, None], 1)[:, 0]
    with np.errstate(invalid="ignore"):
        return np.where(n > 0, 0.5 * (lo + hi), np.nan)


def _huber_factor(r, valid, k=1.345):
    """Huber weight factors ``min(1, k·s/|r|)`` per row; *s* is the scaled
    MAD of the residuals *r* of the *valid* windows."""
    ra = np.where(valid, np.abs(r), np.nan)
    s = 1.4826 * _nanmedian_rows(ra)
    s = np.where(np.isfinite(s) & (s > 0), s, np.inf)[:, None]
    return np.where(valid, np.minimum(1.0, np.divide(k * s, ra, out=np.ones_like(ra),
                                                     where=ra > 0)), 0.0)


def _dtt_propagated(w2, t, n_valid):
    """Errors of the slope (through the origin; with intercept) and of the
    intercept propagated from the per-window errors, ``w2 = 1/EM²``."""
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
    """Sandwich standard errors of a Huber fit of *r* (residuals) against
    *t* with weights *w2* (``w²``): :math:`s^2 A^{-1} B A^{-1}\\,n/(n-p)`,
    :math:`A = \\sum \\psi'(u) x x^T`, :math:`B = \\sum \\psi(u)^2 x x^T`,
    :math:`u = w r / s`, :math:`x = w\\,(t[, 1])`. Returns ``(e_slope,
    e_intercept)`` (the second NaN without intercept)."""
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
    """Weighted line with intercept: ``(m, em, a, ea, chi2)`` per row. A fit
    through 2 points is exact (no error): NaN."""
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
    # var(m) = scale·Sw2/denom, var(a) = scale·Sw2t2/denom (these were
    # swapped before 2.0: em was the intercept error, ~mean(t²) too large)
    em = np.where(denom != 0, np.sqrt(np.abs(scale * Sw2 / np.maximum(denom, 1e-30))), np.nan)
    ea = np.where(denom != 0, np.sqrt(np.abs(scale * Sw2t2 / np.maximum(denom, 1e-30))), np.nan)
    return m, em, a, ea, chi21


def lag_sides(sides, station1, station2, components):
    """Lag sides of the dv/v window for a pair: ``both`` becomes ``right``
    for an autocorrelation (same station, same component, e.g. ``ZZ``),
    whose two sides are the same samples. Measured on both, the
    measurement was the same but its error √2 too small."""
    sides = str(sides or "both").lower()
    if (sides == "both" and station1 == station2 and len(components) >= 2
            and components[0] == components[-1]):
        return "right"
    return sides


def mwcs_dtt_fit(M, EM, MCOH, taxis, start, width, wlen, sides="both",
                 mincoh=0.65, maxerr=0.1, maxdtt=0.1, fit="huber", huber_iter=10,
                 gamma=None, pmax=0.05):
    """dt/t of each row from MWCS delays: the kernel of the ``mwcs_dtt`` step.

    1. **Lag window**: keep the MWCS windows (centres *taxis*, length
       *wlen*) lying entirely in ``[start, start + width]`` on the chosen
       *sides* (``both``, ``left`` = negative lags, ``right``).
    2. **Rejection**: windows with coherence < *mincoh*, error > *maxerr*
       (if > 0), or ``|dt / t| > maxdtt``.
    3. **Weighted least squares** of ``dt`` against ``t`` with weights
       ``w = 1/error`` (ObsPy ``linear_regression`` convention: minimises
       :math:`\\sum w^2 r^2`): through the origin (``m0``) and with an
       intercept (``m``, ``a``; an intercept absorbs a clock error).
    4. **Robust** (``fit="huber"``, default): the fits are repeated
       (*huber_iter* times) with the weights multiplied by the Huber factor
       :math:`\\min(1, k s / |w r|)`, :math:`k = 1.345`, :math:`s` the scaled
       MAD of the weighted residuals: windows far from the line (late
       windows near the noise level, cycle slips) lose weight instead of
       pulling the slope. ``fit="ls"``: plain least squares (MSNoise < 2.0).

    :param M, EM, MCOH: ``(n_times, n_windows)`` delays (s), errors,
        coherences from :func:`mwcs`.
    :param taxis: ``(n_windows,)`` window centres (s).
    :returns: dict of ``(n_times,)`` arrays: ``m, em, a, ea, m0, em0, mcoh``
        and ``good`` (at least 2 valid windows), plus ``tindex`` (windows in
        the lag window) and ``valid`` (``(n_times, n_windows)`` mask used).
        dt/t = ``m`` (dv/v = ``-m``), and ``p``, the p-value of the phase
        test (NaN without *gamma*).
    :param gamma: the dict of :func:`mwcs_windows` (``return_gamma=True``):
        the phase test.
    :param pmax: Rows whose phases (windows of the lag window, all bins)
        agree with one dt/t within *maxdtt* no better than a current trace
        independent of the reference would, at this p-value
        (:func:`mwcs_phase_pvalue`), are NaN; 0 or ``None``: no test.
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
    tmp = np.setdiff1d(np.arange(len(tArray)), tindex)
    EM[:, tmp] = 1.0
    MCOH[:, tmp] = 0.0

    MCOH[MCOH < mincoh] = 0.0
    if maxerr > 0:
        EM[EM > maxerr] = 1.0
    # |dt/t| > maxdtt rejected (zero-lag windows: inf, rejected too)
    dtt_values = np.abs(np.divide(M, tArray, where=tArray != 0,
                                  out=np.full_like(M, np.inf)))
    bad = dtt_values > maxdtt
    EM[bad] = 1.0
    MCOH[bad] = 0.0

    # non-finite windows (no maximum inside the delay search, NaN data) are
    # not measurements: NaN compares unequal to the sentinels, so test it
    valid = ((EM != 1.0) & (MCOH != 0.0) & np.isfinite(M) & np.isfinite(EM)
             & np.isfinite(MCOH))
    # weights 1/EM; EM == 0 (perfect fit) gets the largest weight, via the
    # smallest positive EM
    _pos = EM[valid & (EM > 0) & np.isfinite(EM)]
    _em_floor = float(np.min(_pos)) if _pos.size else 1e-12
    w_raw = np.where(valid, 1.0 / np.maximum(np.where(np.isfinite(EM), EM, np.inf),
                                             _em_floor), 0.0) * valid
    n_valid = valid.sum(axis=1)
    good = n_valid >= 2

    t = tArray
    y = np.where(valid, M, 0.0)
    w2 = w_raw ** 2
    m0, em0, _ = _dtt_fit0(w2, t, y, n_valid)
    m, em, a, ea, _ = _dtt_fit1(w2, t, y, n_valid)
    if fit == "huber":
        # IRLS: weights w²·h, h = min(1, k·s/|w r|), s = 1.4826·MAD of the
        # weighted residuals of the valid windows (Huber 1964, k = 1.345)
        for _ in range(huber_iter):
            h0 = _huber_factor(np.sqrt(w2) * (y - m0[:, None] * t[None, :]), valid)
            m0, em0, _ = _dtt_fit0(w2 * h0, t, y, n_valid)
        for _ in range(huber_iter):
            r1 = y - np.nan_to_num(m)[:, None] * t[None, :] - np.nan_to_num(a)[:, None]
            h1 = _huber_factor(np.sqrt(w2) * r1, valid)
            m, em, a, ea, _ = _dtt_fit1(w2 * h1, t, y, n_valid)
        # errors of the M-estimator (sandwich), not of the reweighted LS
        em0 = _huber_se(w2, t, y - np.nan_to_num(m0)[:, None] * t[None, :],
                        valid, n_valid, intercept=False)[0]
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
    pm0, pm, pa = _dtt_propagated(w2, t, n_valid)
    em0, em, ea = np.fmax(em0, pm0), np.fmax(em, pm), np.fmax(ea, pa)
    # overlapping windows share data: the residuals are correlated
    if len(tArray) > 1:
        F = mwcs_window_overlap(float(wlen), float(np.median(np.diff(np.sort(tArray)))))
        em0, em, ea = em0 * np.sqrt(F), em * np.sqrt(F), ea * np.sqrt(F)

    # At least 3 degrees of freedom: with fewer windows the residuals say
    # nothing about the noise and one window decides the slope (1-day
    # stacks with 1-3 coherent windows gave 4-5x too small errors and,
    # with the intercept, slopes far off; red team, 2026-12-07).
    few0 = n_valid < 4
    few1 = n_valid < 5
    m0, em0 = np.where(few0, np.nan, m0), np.where(few0, np.nan, em0)
    m, em = np.where(few1, np.nan, m), np.where(few1, np.nan, em)
    a, ea = np.where(few1, np.nan, a), np.where(few1, np.nan, ea)
    good = ~few0

    # phase test: a current trace decorrelated from the reference
    p = np.full(n_times, np.nan)
    if gamma is not None and pmax and len(tindex):
        p = mwcs_phase_pvalue(gamma, tArray, tindex, maxdtt)
        dec = np.isfinite(p) & (p > pmax)
        for arr in (m0, em0, m, em, a, ea):
            arr[dec] = np.nan
        good = good & ~dec

    if len(tindex):
        coh_sum = MCOH[:, tindex].sum(axis=1)
        coh_cnt = np.maximum((MCOH[:, tindex] != 0).sum(axis=1), 1)
        mcoh = coh_sum / coh_cnt
    else:
        mcoh = np.zeros(n_times)
    return {"m": m, "em": em, "a": a, "ea": ea, "m0": m0, "em0": em0,
            "mcoh": mcoh, "good": good, "tindex": tindex, "valid": valid, "p": p}

def coda_lag_start(mode, minlag, v=None, dist=0.0, single=False,
                   ac_minlag=None) -> float:
    """Start of the coda (lag) window, in s, shared by MWCS, stretching
    and WCT.

    * single-station pairs (*single*, autocorrelations and cross-components
      of one station) with *ac_minlag* given: *ac_minlag*, in both modes
      (skips the zero-lag peak).
    * ``static``: *minlag*.
    * ``dynamic``: *minlag* after the direct wave, ``dist / v + minlag``
      (*minlag* is then a margin).

    :param mode: ``"static"`` or ``"dynamic"`` (``*_lag``).
    :param minlag: ``*_minlag`` (s).
    :param v: ``*_v`` (km/s); without it, dynamic falls back to static.
    :param dist: Interstation distance (km).
    :param single: Single-station pair.
    :param ac_minlag: ``*_ac_minlag`` (s), start for single-station pairs.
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
    return coda_lag_start(getattr(fp, "wct_lag", None),
                          getattr(fp, "wct_minlag", 0.0),
                          getattr(fp, "wct_v", 1.0), dist, single=single,
                          ac_minlag=getattr(fp, "wct_ac_minlag", 5.0))


def _wct_nt(params, default=0.25):
    """``wavelet.wct_nt`` of a merged params object (the time smoothing the
    WCT errors depend on); *default* if the wavelet layer is absent."""
    try:
        return float(params.wavelet.wct_nt)
    except (AttributeError, KeyError, TypeError, ValueError):
        logger.debug("wct_nt not in the params: WCT errors for nt = %g", default)
        return default


def compute_wct_dtt_batch(freqs, taxis, WXamp, Wcoh, WXdt, dtt_params, dist: float = 0.0,
                          autocorrelation: bool = False,
                          kappa=None, lagmap=None, single_station=None):
    """Compute WCT dt/t and average coherence for one time-step.

    Shared implementation used by both the fused path in s08 (where WXamp/Wcoh/WXdt
    are freshly computed in memory) and the standalone s09 path (where they are
    loaded from a WCT NetCDF file).

    :param freqs: 1-D frequency array from the WCT (Hz).
    :param taxis: 1-D lag-time axis array (s).
    :param WXamp: 2-D cross-wavelet amplitude array ``(freqs, taxis)``.
    :param Wcoh: 2-D wavelet coherence array ``(freqs, taxis)``.
    :param WXdt: 2-D time-delay array ``(freqs, taxis)``.
    :param dtt_params: Merged params object containing ``wavelet_dtt.*`` attributes.
    :param dist: Interstation distance in km (for dynamic lag). Default 0.
    :param autocorrelation: ``wct_sides = both`` then uses the positive lags
        only (:func:`lag_sides`).
    :param single_station: Single-station pair (lag window starts at
        ``wct_ac_minlag``); defaults to *autocorrelation*.
    :param kappa: Calibration of the reference (``KAPPA`` of the WCT file,
        :func:`~msnoise.core.signal.wct_kappa`).
    :param lagmap: Effective lag of each sample of the reference (``TEFF`` of
        the WCT file, :func:`~msnoise.core.signal.wct_lagmap`), for the errors.
    :returns: Tuple ``(dtt_row, err_row, coh_row, freqs_subset)`` where
        *dtt_row* and *err_row* are 1-D arrays over the DTT frequency subset
        and *coh_row* is the average coherence per frequency bin.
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
    width = float(getattr(fp, "wct_width", 0.0) or 0.0)
    _sides = str(getattr(fp, "wct_sides", "both") or "both").lower()
    if autocorrelation and _sides == "both":
        _sides = "right"

    dtt_row, err_row, _ = compute_wct_dtt(
        freqs, taxis, WXamp, Wcoh, WXdt,
        lag_min=lag_min,
        coda_cycles=coda_cycles,
        width=width,
        mincoh=fp.wct_mincoh,
        maxdtt=float(getattr(fp, "wct_maxdtt", 0.02) or 0) or None,
        min_nonzero=fp.wct_min_nonzero,
        freqmin=freqmin,
        freqmax=freqmax,
        sides=_sides,
        nt=_wct_nt(dtt_params),
        fit=str(getattr(fp, "wct_fit", "phasor") or "phasor").lower(),
        kappa=kappa,
        lagmap=lagmap,
        pmax=float(getattr(fp, "wct_pmax", 0.05) or 0),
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
