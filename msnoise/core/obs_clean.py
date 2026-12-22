"""Tilt and compliance noise removal for ocean-bottom vertical channels.

Method (Crawford & Webb 2000; Bell et al. 2015; Janiszewski et al. 2019,
ATaCR; re-implemented here following the published equations, OBStools is
MIT-licensed): the vertical channel is cleaned by removing, frequency by
frequency, the parts that are coherent with the horizontals (tilt from
currents) and with pressure (compliance), in sequence and each time with the
previous channels removed from the next ones ("conditioned" spectra, Bendat &
Piersol 2010):

1. remove channel 1 from Z, 2 and P;
2. remove the cleaned 2 from the cleaned Z and P;
3. remove the cleaned P from the cleaned Z.

For an input x and an output y, the frequency response function is
:math:`H_{xy} = G_{xy}/G_{xx}` (noise on the output), estimated by averaging
cross-spectra over the quiet windows of a day.  It is applied only where the
coherence :math:`\\gamma^2_{xy}` exceeds its 95 % significance level for
:math:`n_d` independent windows, :math:`1-0.05^{1/(n_d-1)}`, and below
*fmax* (tilt: ~0.1 Hz; compliance: below the infragravity cut-off
:math:`\\sqrt{g/(2\\pi H)}`, :func:`infragravity_cutoff`).

``backend="tiskitpy"`` calls tiskitpy's ``DataCleaner`` (Crawford, GPL-3,
optional, not vendored) on the same stream instead.
"""

import numpy as np

__all__ = ["infragravity_cutoff", "transfer_function", "clean_vertical",
           "clean_rotate", "pressure_coherence", "tilt_direction", "compliance",
           "compliance_signal", "compliance_fit", "coherence_threshold"]

G = 9.81


def infragravity_cutoff(depth_m):
    """Highest frequency (Hz) of infragravity waves felt at depth *depth_m*.

    :math:`f_c = \\sqrt{g/(2\\pi H)}`: the wavelength equals the depth (deep-water
    dispersion, :math:`kH = 2\\pi`)."""
    return np.sqrt(G / (2 * np.pi * abs(depth_m)))


def coherence_threshold(nwin, p=0.95):
    """Coherence (squared) significance level for *nwin* independent windows."""
    return 1 - (1 - p) ** (1.0 / max(nwin - 1, 1))


def _windows(x, nperseg, overlap=0.5):
    step = max(1, int(nperseg * (1 - overlap)))
    starts = np.arange(0, len(x) - nperseg + 1, step)
    return np.stack([x[s:s + nperseg] for s in starts]) if len(starts) else np.empty((0, nperseg))


def _spectra(chans, fs, nperseg, quiet=None):
    """FFTs of tapered, detrended windows: dict name -> (nwin, nfreq)."""
    w = np.hanning(nperseg)
    out = {}
    for k, x in chans.items():
        W = _windows(np.asarray(x, float), nperseg)
        W = W - W.mean(1, keepdims=True)
        out[k] = np.fft.rfft(W * w, axis=1)
    if quiet is not None:
        out = {k: v[quiet] for k, v in out.items()}
    f = np.fft.rfftfreq(nperseg, 1.0 / fs)
    return f, out


def quiet_windows(z, fs, nperseg, band=(0.01, 0.1), nmad=3.0):
    """Boolean mask of the quiet windows of *z*.

    Windows whose band-limited Z energy is not an outlier (earthquakes, glitches): log energy within *nmad* MADs of the median."""
    f, S = _spectra({"z": z}, fs, nperseg)
    sel = (f >= band[0]) & (f <= band[1])
    e = np.log10(np.sum(np.abs(S["z"][:, sel]) ** 2, axis=1) + 1e-300)
    med = np.median(e)
    mad = np.median(np.abs(e - med)) * 1.4826 + 1e-12
    return np.abs(e - med) <= nmad * mad


def _fsmooth(x, k):
    if k <= 1:
        return x
    ker = np.ones(k) / k
    if np.iscomplexobj(x):
        return np.convolve(x.real, ker, "same") + 1j * np.convolve(x.imag, ker, "same")
    return np.convolve(x, ker, "same")


def transfer_function(X, Y, smooth=5):
    """``(H, coh2)`` from window spectra X, Y (nwin, nfreq): H = Gxy/Gxx.

    Cross-spectra averaged over windows and over *smooth* frequency bins."""
    gxy = _fsmooth(np.mean(np.conj(X) * Y, axis=0), smooth)
    gxx = _fsmooth(np.mean(np.abs(X) ** 2, axis=0), smooth)
    gyy = _fsmooth(np.mean(np.abs(Y) ** 2, axis=0), smooth)
    H = gxy / (gxx + 1e-300)
    coh2 = np.abs(gxy) ** 2 / (gxx * gyy + 1e-300)
    return H, coh2


def _reflect(x, pad):
    """*x* minus its mean, odd-reflected by *pad* samples at both ends."""
    x = np.asarray(x, float)
    return np.pad(x - x.mean(), pad, mode="reflect", reflect_type="odd")


def clean_vertical(z, h1=None, h2=None, p=None, fs=1.0, window_s=7200.0,
                   fmax_tilt=0.1, fmax_compliance=None, depth_m=None,
                   order=("1", "2", "P"), quiet=True, return_info=False,
                   backend="msnoise", rotate_first=True, tf=None):
    """Remove tilt and compliance noise from a vertical record.

    All inputs are 1-D arrays of the same length (one day, raw or corrected
    data, same sampling rate).  Missing channels are skipped.

    :param fmax_tilt: highest frequency corrected with the horizontals.
    :param fmax_compliance: highest frequency corrected with pressure;
        default: the infragravity cut-off for *depth_m* (×1.5), or 0.03 Hz.
    :param order: removal sequence ("1", "2", "P").
    :param rotate_first: first remove the frequency-independent tilt leak
        (:func:`clean_rotate`), then the frequency-dependent residue with the
        transfer functions: the transfer functions then only fit what is left,
        with less estimation noise.
    :param tf: the *info* of an earlier call (``return_info=True``, same
        sampling rate and window): its tilt leak and masked transfer
        functions are applied instead of being estimated on this record.
        Estimate them on quiet days and apply them to days with earthquakes,
        whose surface waves are coherent between Z and the horizontals.
    :returns: cleaned Z (same length); with *return_info*, also a dict with
        the frequency axis, transfer functions (``tf``, raw; ``tf_used``,
        masked), coherences, the constant tilt leak ``rotate = (a, b)`` and
        the tilt it implies: ``tilt_deg = asin(hypot(a, b))`` towards
        ``tilt_azimuth`` (degrees from channel 1 towards channel 2).
    """
    if backend == "tiskitpy":
        return _clean_tiskitpy(z, h1, h2, p, fs, window_s, fmax_tilt)
    z = np.asarray(z, float)
    n = len(z)
    nper = int(window_s * fs)
    a_ = b_ = None
    if tf is not None and tf.get("rotate") is not None and h1 is not None and h2 is not None:
        a_, b_ = tf["rotate"]
    elif rotate_first and tf is None and h1 is not None and h2 is not None:
        _zr, a_, b_ = clean_rotate(z, h1, h2, fs=fs, band=(0.005, min(0.05, fmax_tilt)),
                                   window_s=window_s)
    if a_ is not None:
        # applied below fmax_tilt only (cosine roll-off to 1.2 fmax_tilt), so
        # the band used for the correlations is never touched
        pad_ = min(n - 1, 2 * nper)
        x_ = _reflect(a_ * np.asarray(h1, float) + b_ * np.asarray(h2, float), pad_)
        nf_ = int(2 ** np.ceil(np.log2(x_.size)))
        ff_ = np.fft.rfftfreq(nf_, 1.0 / fs)
        w_ = np.clip((1.2 * fmax_tilt - ff_) / (0.2 * fmax_tilt), 0, 1)
        w_ = 0.5 - 0.5 * np.cos(np.pi * w_)
        leak = np.fft.irfft(np.fft.rfft(x_, nf_) * w_, nf_)[pad_:pad_ + n]
        z = z - leak
    chans = {"Z": z}
    for k, v in (("1", h1), ("2", h2), ("P", p)):
        if v is not None:
            chans[k] = np.asarray(v, float)
    order = [k for k in order if k in chans]
    if fmax_compliance is None:
        fmax_compliance = 1.5 * infragravity_cutoff(depth_m) if depth_m else 0.03
    qmask = quiet_windows(z, fs, nper) if quiet else None
    f, S = _spectra(chans, fs, nper, qmask)
    nwin = next(iter(S.values())).shape[0]
    # 50 % overlapping Hann windows: ~ nwin/1.9 independent; x5 frequency bins
    cth = coherence_threshold(max(2, int(nwin / 1.9) * 5))
    # full-length spectra to which the TFs are applied (zero-padded FFT)
    # odd reflection at both ends (continuous value and slope): the
    # non-causal transfer functions then do not ring at the record edges;
    # 2 windows: the interpolated transfer functions reach beyond one
    pad = min(n - 1, 2 * nper)
    nfft = int(2 ** np.ceil(np.log2(n + 2 * pad)))
    F = {k: np.fft.rfft(_reflect(v, pad), nfft) for k, v in chans.items()}
    ff = np.fft.rfftfreq(nfft, 1.0 / fs)
    info = {"f": f, "nwin": nwin, "coh_threshold": cth, "tf": {}, "coh": {},
            "tf_used": {}, "rotate": None if a_ is None else (a_, b_),
            "tilt_deg": np.nan if a_ is None else float(np.degrees(np.arcsin(min(1.0, np.hypot(a_, b_))))),
            "tilt_azimuth": np.nan if a_ is None else float(np.degrees(np.arctan2(b_, a_)) % 360)}
    done = []
    for src in order:
        fmax = fmax_compliance if src == "P" else fmax_tilt
        targets = [k for k in chans if k not in done and k != src]
        for tgt in targets:
            key = f"{src}->{tgt}"
            if tf is not None:
                Hm = np.asarray(tf["tf_used"].get(key, np.zeros_like(f)))
                if len(Hm) != len(f):
                    raise ValueError("tf from another window length or sampling rate")
                H, c2 = Hm, np.full(len(f), np.nan)
            else:
                H, c2 = transfer_function(S[src], S[tgt])
                # significant where most of the 9 neighbouring bins are: an
                # isolated dip below the threshold would leave a spike of noise
                sig = np.convolve((c2 >= cth).astype(float), np.ones(9) / 9, "same") >= 0.5
                use = sig & (f > 0) & (f <= fmax)
                Hm = np.where(use, H, 0.0)
            # interpolate the window-resolution TF to the full-length grid
            Hi = (np.interp(ff, f, Hm.real) + 1j * np.interp(ff, f, Hm.imag))
            S[tgt] = S[tgt] - Hm[None, :] * S[src]
            F[tgt] = F[tgt] - Hi * F[src]
            info["tf"][key] = H
            info["tf_used"][key] = Hm
            info["coh"][key] = c2
        done.append(src)
    out = np.fft.irfft(F["Z"], nfft)[pad:pad + n] + z.mean()
    return (out, info) if return_info else out


def _clean_tiskitpy(z, h1, h2, p, fs, window_s, fmax):
    try:
        from tiskitpy import DataCleaner
    except ImportError as exc:  # pragma: no cover
        raise ImportError("backend='tiskitpy' needs tiskitpy (pip install tiskitpy)") from exc
    from obspy import Stream, Trace, UTCDateTime
    st = Stream()
    for cha, v in (("BHZ", z), ("BH1", h1), ("BH2", h2), ("BDH", p)):
        if v is not None:
            st += Trace(np.asarray(v, float), header={"network": "XX", "station": "OBS",
                                                     "channel": cha, "sampling_rate": fs,
                                                     "starttime": UTCDateTime(0)})
    remove = [c for c in ("*1", "*2", "*H") if st.select(channel="BH" + c[-1]) or st.select(channel="BD" + c[-1])]
    dc = DataCleaner(st, remove, window_s=window_s, max_freq=fmax)
    return dc.apply(st).select(channel="*Z")[0].data


def clean_rotate(z, h1, h2, fs=1.0, band=(0.005, 0.05), window_s=7200.0):
    """Remove a frequency-independent tilt leak: :math:`Z - a H_1 - b H_2`.

    A sensor that is not exactly level records :math:`\\sin\\beta` times the
    horizontal motion along its tilt azimuth on Z, the same at all
    frequencies (Crawford & Webb 2000; tiskitpy ``CleanRotator``).  *a* and
    *b* are fitted by least squares on the band-passed quiet windows of the
    day, so earthquakes and the signal above *band* do not bias them.

    :returns: ``(z_clean, a, b)``; the tilt is ``asin(hypot(a, b))`` towards
        ``atan2(b, a)`` in the sensor frame.
    """
    z, h1, h2 = (np.asarray(x, float) for x in (z, h1, h2))
    n = len(z)
    f = np.fft.rfftfreq(n, 1.0 / fs)
    sel = (f >= band[0]) & (f <= band[1])

    def bp(x):
        X = np.fft.rfft(x - x.mean())
        X[~sel] = 0
        return np.fft.irfft(X, n)
    zb, ab, bb = bp(z), bp(h1), bp(h2)
    nper = int(window_s * fs)
    q = quiet_windows(z, fs, nper, band=band)
    keep = np.zeros(n, bool)
    step = max(1, nper // 2)
    for k, ok in enumerate(q):
        if ok:
            keep[k * step:k * step + nper] = True
    keep[: int(0.05 * n)] = keep[-int(0.05 * n):] = False   # FFT edge effects
    A = np.column_stack([ab[keep], bb[keep]])
    coef, *_ = np.linalg.lstsq(A, zb[keep], rcond=None)
    a, b = coef
    return z - a * h1 - b * h2, float(a), float(b)


def tilt_direction(z, h1, h2, fs=1.0, window_s=7200.0, band=(0.01, 0.05)):
    """Azimuth of maximum Z–horizontal coherence (Bell et al. 2015).

    In the sensor frame (degrees from channel 1 towards channel 2), and the
    coherence there.  Grid search in 1° steps."""
    nper = int(window_s * fs)
    f, S = _spectra({"z": z, "1": h1, "2": h2}, fs, nper, quiet_windows(z, fs, nper))
    sel = (f >= band[0]) & (f <= band[1])
    best, admittance = (np.nan, -1.0), 0.0
    for a in np.arange(0, 180, 1.0):
        r = np.radians(a)
        Hh = np.cos(r) * S["1"] + np.sin(r) * S["2"]
        gxy = np.mean(np.conj(Hh) * S["z"], axis=0)[sel]
        c = np.mean(np.abs(gxy) ** 2 / (np.mean(np.abs(Hh) ** 2, 0)[sel] * np.mean(np.abs(S["z"]) ** 2, 0)[sel]))
        if c > best[1]:
            best, admittance = (a, c), np.sum(gxy.real)
    # the coherence is the same for a and a + 180: keep the one with positive
    # real admittance (Z goes up when the tilt direction does)
    return best if admittance >= 0 else (best[0] + 180.0, best[1])


def compliance(z_acc, p, fs=1.0, window_s=7200.0, depth_m=4000.0):
    """Normalised seafloor compliance :math:`\\xi(f) = k(f)\\,|Z/P|`.

    Z is the vertical displacement (m) and P pressure (Pa), from the transfer function
    of P to vertical acceleration (m/s^2): :math:`Z/P = H_{PA}/\\omega^2`.
    *k* from the gravity-wave dispersion :math:`\\omega^2 = g k \\tanh(kH)`.

    :returns: ``(f, xi, coh2)``
    """
    nper = int(window_s * fs)
    f, S = _spectra({"a": z_acc, "p": p}, fs, nper, quiet_windows(z_acc, fs, nper))
    H, c2 = transfer_function(S["p"], S["a"])
    w = 2 * np.pi * f
    k = np.zeros_like(f)
    for i, wi in enumerate(w):
        if wi <= 0:
            continue
        kk = wi ** 2 / G
        for _ in range(50):  # Newton on g k tanh(kH) - w^2
            t = np.tanh(kk * depth_m)
            fk = G * kk * t - wi ** 2
            dfk = G * t + G * kk * depth_m * (1 - t ** 2)
            kk -= fk / dfk
        k[i] = kk
    with np.errstate(divide="ignore", invalid="ignore"):
        xi = k * np.abs(H) / w ** 2
    return f, xi, c2


def compliance_signal(z, h1=None, h2=None, p=None, fs=1.0, window_s=7200.0,
                      fmax_tilt=0.1, fmax_compliance=None, depth_m=None, lowpass=None,
                      **kwargs):
    """The part of the vertical that pressure explains (seafloor compliance).

    Tilt is removed first (horizontals), then the vertical predicted from
    pressure through the conditioned transfer function is returned (default
    removal order 1, 2, P; another order also changes the tilt terms):
    ``clean_vertical(z, h1, h2) - clean_vertical(z, h1, h2, p)``.  This is
    the compliance waveform (input to compliance studies), without the
    earthquakes, the tilt noise and the noise incoherent with pressure.  On
    the BRUIT-FM challenge training data (Crawford et al. 2026) it matches
    the reference "clean for compliance" waveform (score 99–100).

    :param lowpass: optional zero-phase low-pass (Hz; default None, e.g.
        the compliance band edge) on the result.
    :param kwargs: passed to :func:`clean_vertical` (``quiet``,
        ``rotate_first``, ``order``...).
    :returns: compliance part of *z* (same length).
    """
    if p is None:
        raise ValueError("compliance_signal needs the pressure channel")
    if depth_m is None and fmax_compliance is None:
        import warnings
        warnings.warn("compliance_signal: no depth_m nor fmax_compliance, the compliance "
                      "band stops at 0.03 Hz (infragravity cut-off of a ~1700 m site)",
                      stacklevel=2)
    kw = dict(fs=fs, window_s=window_s, fmax_tilt=fmax_tilt,
              fmax_compliance=fmax_compliance, depth_m=depth_m, **kwargs)
    z_tilt = clean_vertical(z, h1, h2, None, **kw)
    z_full = clean_vertical(z, h1, h2, p, **kw)
    out = z_tilt - z_full
    out = out - out.mean()
    if lowpass:
        from scipy.signal import butter, sosfiltfilt
        out = sosfiltfilt(butter(8, lowpass, btype="low", fs=fs, output="sos"), out)
    return out


def compliance_fit(f, xi, coh2, deg=2, coh_min=0.7, fmin=None, fmax=None,
                   extrapolate=0.5, on_fail="raise"):
    """Smooth compliance curve: polynomial in log f fitted to log xi.

    Weights :math:`\\gamma^2/(1-\\gamma^2)` (inverse variance of
    :math:`\\log|H|`, Bendat & Piersol), only where the coherence
    :math:`\\gamma^2 \\ge` *coh_min*.  Where the coherence is low because of
    noise on pressure (e.g. above the infragravity cut-off), the raw
    estimate of :func:`compliance` is biased low (:math:`H = G_{pa}/G_{pp}`);
    noise on the vertical does not bias it but makes it scatter.  A smooth
    fit to the coherent band does better than the raw curve (BRUIT-FM
    training data: compliance score 56 → 67 over 8 one-day sets, degree 2).

    Outside the fitted band the curve continues linearly in log-log with the
    slope at the band edge, up to *extrapolate* decades (NaN beyond).

    :param f, xi, coh2: output of :func:`compliance`.
    :param deg: polynomial degree in log-log (2 is enough for 1–2 decades).
    :param on_fail: ``"raise"`` (ValueError) or ``"nan"`` (NaN arrays) when
        fewer than ``deg + 3`` frequencies are coherent.
    :returns: ``(xi_fit, u)`` on *f*: *u* is a log factor, the bounds are
        ``xi_fit * exp(±u)``: 2 × the weighted rms misfit in ln (degrees of
        freedom corrected) inside the band, plus the distance in ln f outside
        it.  NaN where f ≤ 0 or beyond the extrapolation limit.
    """
    f = np.asarray(f, float)
    xi = np.asarray(xi, float)
    coh2 = np.asarray(coh2, float)
    out = np.full(f.shape, np.nan)
    u = np.full(f.shape, np.nan)
    good = (f > 0) & np.isfinite(xi) & (xi > 0) & np.isfinite(coh2) & (coh2 >= coh_min)
    if fmin is not None:
        good &= f >= fmin
    if fmax is not None:
        good &= f <= fmax
    ng = int(good.sum())
    if ng < deg + 3:
        if on_fail == "nan":
            return out, u
        raise ValueError(f"too few coherent frequencies ({ng}) for a degree-{deg} fit")
    w = coh2[good] / np.maximum(1 - coh2[good], 1e-3)
    lf = np.log(f[good])
    cf = np.polyfit(lf, np.log(xi[good]), deg, w=np.sqrt(w))
    rms = np.sqrt(np.average((np.log(xi[good]) - np.polyval(cf, lf)) ** 2, weights=w)
                  * ng / (ng - deg - 1))
    lo, hi = lf.min(), lf.max()
    d = np.polyder(cf)
    pos = f > 0
    lfa = np.log(np.where(pos, f, 1.0))
    val = np.polyval(cf, np.clip(lfa, lo, hi))
    val = np.where(lfa < lo, val + np.polyval(d, lo) * (lfa - lo), val)
    val = np.where(lfa > hi, val + np.polyval(d, hi) * (lfa - hi), val)
    ext = np.where(lfa < lo, lo - lfa, np.where(lfa > hi, lfa - hi, 0.0))
    keep = pos & (ext <= extrapolate * np.log(10))
    out[keep] = np.exp(val[keep])
    u[keep] = 2 * rms + ext[keep]
    return out, u


def pressure_coherence(z, p, fs=1.0, band=(0.1, 0.25), window_s=1024.0):
    """Health check of a pressure channel against the vertical.

    In the microseism band pressure and vertical ground motion are tied by
    the same waves (pressure ~ vertical acceleration, i.e. ±90° from
    velocity): a working hydrophone or DPG gives a high, stable coherence
    (RHUM-RUM: 0.84–0.93, phase −85 to −90°); a dead one ~0 (RR27, RR24:
    0.01).  Use it before giving pressure components to
    :meth:`msnoise.results.MSNoiseResult.get_clock`.

    :param z, p: one day of vertical and pressure (any units, same length).
    :returns: ``(coh2, phase_deg)``: median squared coherence and phase of
        the cross-spectrum (Z → P) in *band*.
    """
    from scipy.signal import csd, welch
    n = int(window_s * fs)
    f, pzp = csd(np.asarray(z, float), np.asarray(p, float), fs=fs, nperseg=n)
    _, pzz = welch(np.asarray(z, float), fs=fs, nperseg=n)
    _, ppp = welch(np.asarray(p, float), fs=fs, nperseg=n)
    sel = (f >= band[0]) & (f <= band[1])
    coh2 = np.abs(pzp[sel]) ** 2 / (pzz[sel] * ppp[sel] + 1e-300)
    return float(np.median(coh2)), float(np.degrees(np.angle(np.mean(pzp[sel]))))
