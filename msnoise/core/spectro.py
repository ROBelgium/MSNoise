"""Relative frequency changes df/f by ambient noise spectroscopy.

Sens-Schönfelder (2026, GJI 247, ggag333): the amplitude spectrum of a
correlation splits into a smooth part (source) and fluctuations (path,
scattering at lag ≈ quefrency *q*). The fluctuations, normalised by the smooth
parts, are stretched in frequency against the reference: a velocity change
moves them by df/f = dv/v.

Functions used by :mod:`msnoise.s11_spectro`.
"""
import numpy as np

_TINY = np.finfo(float).tiny


def amp_spectrum(ccf, fs, nfft=None, maxlag=None, taxis=None):
    """``|FFT|`` of CCFs ``(..., lags)``, Hann taper.

    :param maxlag: keep ``|lag|`` ≤ *maxlag* (s; needs *taxis*); ``None``: all.
    :param nfft: FFT length; default 4 × the next power of 2 (fine frequency
        sampling for the stretching).
    :returns: ``(freqs, amplitude)``.
    """
    x = np.nan_to_num(np.asarray(ccf, dtype=float))
    if maxlag is not None and taxis is not None:
        x = x[..., np.abs(np.asarray(taxis)) <= maxlag]
    n = x.shape[-1]
    nfft = nfft or 4 * int(2 ** np.ceil(np.log2(n)))
    x = x * np.hanning(n)
    return np.fft.rfftfreq(nfft, 1.0 / fs), np.abs(np.fft.rfft(x, n=nfft, axis=-1))


def qfilter(a, df, q_lo=None, q_hi=None, taper=0.2):
    """Filter *a* ``(..., f)`` along frequency: keep quefrencies q_lo ≤ q ≤ q_hi.

    Quefrency *q* (s) is the "frequency" of the spectrum along the frequency
    axis (step *df*, Hz): fluctuations repeating every 1/q Hz. Cosine edges of
    relative width *taper*. ``q_lo=None``: low-pass, ``q_hi=None``: high-pass.
    """
    n = a.shape[-1]
    q = np.fft.rfftfreq(n, df)
    w = np.ones_like(q)
    for q0, rising in ((q_lo, True), (q_hi, False)):
        if q0 is None:
            continue
        ramp = np.clip((q - q0 * (1 - taper)) / (2 * taper * q0), 0, 1)
        ramp = 0.5 - 0.5 * np.cos(np.pi * ramp)
        w = w * (ramp if rising else 1 - ramp)
    return np.fft.irfft(np.fft.rfft(a, axis=-1) * w, n=n, axis=-1)


def fluctuations(a, ref, df, q_band):
    """Normalised fluctuations of *a* ``(n, f)`` and of the reference ``(f,)``.

    ``ã / √(ā · ā_ref)`` and ``ã_ref / ā_ref``, with ā the smooth part
    (q < q_band[0]) and ã the fluctuations (q in *q_band*); NaN where a
    smooth part is ≤ 0.

    :returns: ``(fa, fr)``.
    """
    a = np.atleast_2d(np.asarray(a, dtype=float))
    a = a / np.maximum(np.max(np.abs(a), axis=-1, keepdims=True), _TINY)
    ref = np.asarray(ref, dtype=float)
    ref = ref / max(float(np.max(np.abs(ref))), _TINY)
    sm_a = qfilter(a, df, None, q_band[0])
    sm_r = qfilter(ref, df, None, q_band[0])
    with np.errstate(invalid="ignore", divide="ignore"):
        fa = qfilter(a, df, *q_band) / np.sqrt(np.where(sm_a > 0, sm_a, np.nan) *
                                               np.where(sm_r > 0, sm_r, np.nan))
        fr = qfilter(ref, df, *q_band) / np.where(sm_r > 0, sm_r, np.nan)
    return fa, fr


def spectro_measure(a, ref, freqs, band, q_band, str_range=0.02, nstr=401):
    """df/f of spectra *a* ``(n, f)`` against *ref* ``(f,)``.

    The normalised reference fluctuations are stretched in frequency,
    ``F_ref(f / (1 + ε))``, for *nstr* values of ε in ±*str_range*, and
    correlated with each row over *band* (Hz). The best ε (parabolic peak) is
    df/f: positive when the spectral fluctuations move up (faster medium).

    :returns: ``(delta, coeff, error)``: ``delta = 1 + df/f``, the correlation
        *X* at the peak, and the standard error of df/f from the curvature
        *c''* of the correlation at the peak (as for a time delay):

        .. math:: \\sigma = \\sqrt{\\frac{1 - X^2}{N\\, X\\, |c''|}},
            \\qquad N = 2\\,(q_{max} - q_{min})\\,(f_2 - f_1)

        *N*: independent values of the fluctuations in the band. NaN when the
        peak is on the edge of the search, or a smooth part ≤ 0 in *band*.
    """
    f = np.asarray(freqs, dtype=float)
    df = f[1] - f[0]
    fa, fr = fluctuations(a, ref, df, q_band)
    sel = (f >= band[0]) & (f <= band[1])
    valid = np.isfinite(fa[:, sel]).all(axis=1)
    if not np.isfinite(fr[sel]).all():
        n = len(fa)
        return np.full(n, np.nan), np.full(n, np.nan), np.full(n, np.nan)
    eps = np.linspace(-str_range, str_range, nstr)
    rs = np.array([np.interp(f[sel] / (1 + e), f, np.nan_to_num(fr)) for e in eps])
    rs -= rs.mean(axis=1, keepdims=True)
    rs /= np.maximum(np.linalg.norm(rs, axis=1, keepdims=True), _TINY)
    s = np.where(valid[:, None], np.nan_to_num(fa[:, sel]), 0.0)
    s = s - s.mean(axis=1, keepdims=True)
    s /= np.maximum(np.linalg.norm(s, axis=1, keepdims=True), _TINY)
    cc = s @ rs.T                                        # (n, nstr)
    best = np.argmax(cc, axis=1)
    r = np.arange(len(best))
    edge = (best == 0) | (best == nstr - 1) | ~valid
    i = np.clip(best, 1, nstr - 2)
    y0, y1, y2 = cc[r, i - 1], cc[r, i], cc[r, i + 1]
    den = y0 - 2 * y1 + y2
    with np.errstate(invalid="ignore", divide="ignore"):
        shift = np.where(den < 0, 0.5 * (y0 - y2) / den, 0.0)
    step = eps[1] - eps[0]
    dff = eps[i] + shift * step
    coeff = cc[r, best]
    n_ind = max(2.0 * (q_band[1] - q_band[0]) * (band[1] - band[0]), 1.0)
    curv = -den / step ** 2                              # |c''| at the peak
    with np.errstate(invalid="ignore", divide="ignore"):
        err = np.sqrt(np.clip(1 - coeff ** 2, 0, None) / (n_ind * coeff * curv))
    err = np.where((curv > 0) & (coeff > 0), err, np.nan)
    dff[edge] = np.nan
    err[edge] = np.nan
    coeff[~valid] = np.nan
    return 1.0 + dff, coeff, err

