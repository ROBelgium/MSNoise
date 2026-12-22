"""Relative frequency changes df/f by ambient noise spectroscopy.

Sens-Schönfelder (2026, GJI 247, ggag333): the amplitude spectrum of a
correlation splits into a smooth part (source) and fluctuations (path,
scattering at lag ≈ quefrency *q*). The fluctuations, normalised by their own
smooth part and weighted by the geometric mean of the two smooth parts (eqs
12–13), are stretched in frequency against the reference: a velocity change
moves them by df/f = dv/v.

Functions used by :mod:`msnoise.s11_spectro`.
"""
import numpy as np

_TINY = np.finfo(float).tiny


#: default inset of the comparison band in the filter band (each end): the
#: band-passed spectrum rolls off at the corners, its smooth part ≈ 0 there
BAND_INSET = 1.2


def default_band(band, filter_band):
    """Comparison band.

    *band* where set (> 0), else the filter band inset by :data:`BAND_INSET` at
    each end.
    """
    return (band[0] or filter_band[0] * BAND_INSET, band[1] or filter_band[1] / BAND_INSET)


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


def fluctuations(a, ref, df, q_band, floor=1e-3):
    """Normalised spectral fluctuations, Sens-Schönfelder (2026) eqs 12–13.

    With ā, ā_ref the smooth parts (q < q_band[0]) and ã, ã_ref the
    fluctuations (q in *q_band*) of *a* ``(n, f)`` and *ref* ``(f,)``:
    φ = ã / ā, φ_ref = ã_ref / ā_ref (0 where the own smooth part is below
    *floor* × its maximum), and the weight w = √(ā · ā_ref), the same for both
    (eq. 12: φ_ref · w; eq. 13: φ · w). The common weight keeps the
    correlation peak at the true stretch whatever the source spectra, and
    tapers the band where either smooth part vanishes.

    :returns: ``(phi, phi_ref, w)``: ``(n, f)``, ``(f,)``, ``(n, f)``.
    """
    a = np.atleast_2d(np.asarray(a, dtype=float))
    a = a / np.maximum(np.max(np.abs(a), axis=-1, keepdims=True), _TINY)
    ref = np.asarray(ref, dtype=float)
    ref = ref / max(float(np.max(np.abs(ref))), _TINY)
    sm_a = qfilter(a, df, None, q_band[0])
    sm_r = qfilter(ref, df, None, q_band[0])
    ok_a = sm_a > floor * np.max(sm_a, axis=-1, keepdims=True)
    ok_r = sm_r > floor * np.max(sm_r)
    with np.errstate(invalid="ignore", divide="ignore"):
        phi = np.where(ok_a, qfilter(a, df, *q_band) / sm_a, 0.0)
        phi_r = np.where(ok_r, qfilter(ref, df, *q_band) / sm_r, 0.0)
    w = np.sqrt(np.clip(sm_a, 0, None) * np.clip(sm_r, 0, None)[None, :])
    return phi, phi_r, w


def _stretch_matrix(f, fs, eps):
    """Sparse linear-interpolation matrix.

    Row (e, j) samples a function of *f* at ``fs[j] / (1 + eps[e])`` (as
    :func:`numpy.interp`, edges held).
    """
    from scipy import sparse
    x = (fs[None, :] / (1 + eps[:, None])).ravel()
    df = f[1] - f[0]
    pos = np.clip((x - f[0]) / df, 0, len(f) - 1)
    i0 = np.minimum(np.floor(pos).astype(int), len(f) - 2)
    t = pos - i0
    rows = np.arange(x.size)
    return sparse.csr_matrix((np.r_[1 - t, t], (np.r_[rows, rows], np.r_[i0, i0 + 1])),
                             shape=(x.size, len(f)))


def spectro_measure(a, ref, freqs, band, q_band, str_range=0.02, nstr=401, min_share=0.05):
    """df/f of spectra *a* ``(n, f)`` against *ref* ``(f,)``.

    The weighted reference fluctuations φ_ref · w (eq. 12, w = √(ā · ā_ref),
    :func:`fluctuations`) are stretched in frequency, ``(φ_ref w)(f / (1 + ε))``,
    for *nstr* values of ε in ±*str_range*, and correlated with φ · w (eq. 13)
    of each row over *band* (Hz). The best ε (parabolic peak) is df/f:
    positive when the spectral fluctuations move up (faster medium).

    :returns: ``(delta, coeff, error)``: ``delta = 1 + df/f``, the correlation
        *X* at the peak, and the standard error of df/f from the curvature
        *c''* of the correlation at the peak (as for a time delay; the paper
        gives no error estimate):

        .. math:: \\sigma = \\sqrt{\\frac{1 - X^2}{N\\, X\\, |c''|}},
            \\qquad N = 2\\,(q_{max} - q_{min})\\,(f_2 - f_1)\\,
            \\frac{(\\sum_f w^2)^2}{n_f \\sum_f w^4}

        *N*: independent values of the fluctuations in the band, fewer when
        the weights favour a part of it (a peaked spectrum). On synthetic
        finite stacks this error is 0.75–1.6 × the actual scatter for N ≈ 13
        (depending on the medium) and 0.95–1.15 × for N ≳ 80.
        NaN when the peak is on the edge of the search, or when less than
        *min_share* of the band keeps a weight (smooth parts ≈ 0: filter
        roll-off).
    """
    f = np.asarray(freqs, dtype=float)
    df = f[1] - f[0]
    phi, phi_r, w = fluctuations(a, ref, df, q_band)
    sel = (f >= band[0]) & (f <= band[1])
    n, k = phi.shape[0], int(sel.sum())
    ws = w[:, sel]
    share = (ws ** 2).sum(axis=1) / (k * np.maximum(ws.max(axis=1), _TINY) ** 2)
    valid = share >= min_share
    eps = np.linspace(-str_range, str_range, nstr)
    M = _stretch_matrix(f, f[sel], eps)                   # (nstr·k, f), sparse
    x = phi[:, sel] * ws
    x = x - x.mean(axis=1, keepdims=True)
    x /= np.maximum(np.linalg.norm(x, axis=1, keepdims=True), _TINY)
    cc = np.empty((n, nstr))
    rows = max(1, int(2e7 // (nstr * k)))                 # ~160 MB per block
    for j in range(0, n, rows):
        rw = (M @ (phi_r[None, :] * w[j:j + rows]).T).T.reshape(-1, nstr, k)
        rw = rw - rw.mean(axis=2, keepdims=True)
        rw /= np.maximum(np.linalg.norm(rw, axis=2, keepdims=True), _TINY)
        cc[j:j + rows] = np.einsum("nek,nk->ne", rw, x[j:j + rows])
    best = np.argmax(cc, axis=1)
    r = np.arange(n)
    edge = (best == 0) | (best == nstr - 1) | ~valid
    i = np.clip(best, 1, nstr - 2)
    y0, y1, y2 = cc[r, i - 1], cc[r, i], cc[r, i + 1]
    den = y0 - 2 * y1 + y2
    with np.errstate(invalid="ignore", divide="ignore"):
        shift = np.where(den < 0, 0.5 * (y0 - y2) / den, 0.0)
    step = eps[1] - eps[0]
    dff = eps[i] + shift * step
    coeff = cc[r, best].astype(float)
    w2 = ws ** 2
    used = w2.sum(axis=1) ** 2 / (k * np.maximum((w2 ** 2).sum(axis=1), _TINY))
    n_ind = np.maximum(2.0 * (q_band[1] - q_band[0]) * (band[1] - band[0]) * used, 1.0)
    curv = -den / step ** 2                              # |c''| at the peak
    with np.errstate(invalid="ignore", divide="ignore"):
        err = np.sqrt(np.clip(1 - coeff ** 2, 0, None) / (n_ind * coeff * curv))
    err = np.where((curv > 0) & (coeff > 0), err, np.nan)
    dff[edge] = np.nan
    err[edge] = np.nan
    coeff[~valid] = np.nan
    return 1.0 + dff, coeff, err
