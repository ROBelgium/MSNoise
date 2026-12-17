"""H/V spectral ratio (diffuse field) from autocorrelations or PSDs.

Under the diffuse-field assumption (Sánchez-Sesma et al. 2011) the H/V ratio
of the noise power is

.. math:: H/V(f) = \\sqrt{\\frac{P_E(f) + P_N(f)}{P_Z(f)}}

with :math:`P_c` the power of component *c*: the spectrum of its
autocorrelation (:func:`ac_power`) or its PSD in linear units.

Convention: this is the "total horizontal energy" ratio of Geopsy and
hvsrpy (Sánchez-Sesma et al. 2011, eq. 4). It is √2 times the "squared
average" :math:`\\sqrt{(P_E + P_N)/2}/\\sqrt{P_Z}` that Geopsy shows by
default: divide by √2 to compare.

Geopsy and hvsrpy combine the horizontals at each frequency sample of a
window, before the smoothing, on amplitudes of noise: that biases their
curves up. On Gaussian noise the bias is exp(½(ψ(2) − ln 2 − ψ(1))) ≈ 1.17
for Geopsy (Konno–Ohmachi on log amplitudes, its default) and
Γ(5/2) / (√2 Γ(3/2)) ≈ 1.06 for hvsrpy (linear smoothing). MSNoise sums the
powers after the smoothing: unbiased. A synthetic with a known H/V (3.5 at
5.5 Hz) gives Geopsy 3.98, hvsrpy 3.59, MSNoise 3.43 (AC) and 3.46 (PSD);
on BE stations MSNoise / √2 matches Geopsy / 1.17 and hvsrpy / 1.06 within
3 %, with the same f0.

Functions used by :meth:`msnoise.results.MSNoiseResult.get_hvsr`: power of
autocorrelations, window selection by time of day and by transients,
estimators over windows, and the 1/n-octave smoothing of ObsPy's PPSD.
"""
import numpy as np
import pandas as pd

#: estimators of H/V over the windows of a group
ESTIMATORS = ("mean", "geometric", "median")


def _get(params, cat, key, default=None):
    try:
        v = getattr(getattr(params, cat), key)
    except AttributeError:
        return default
    return default if v is None or v == "" else v


def ac_amplitude_issues(params, route="windows"):
    """Settings that change the relative power of the Z, E, N autocorrelations.

    H/V from autocorrelations needs the amplitudes of the three components
    kept as they are: PCC, one-bit or RAMN give each component unit power,
    so (E + N) / Z tends to 2 over the band whatever the site (the peak
    frequency survives, its amplitude does not).

    :param route: ``"windows"`` (windowed ACs, ``keep_all = Y``) or
        ``"stack"`` (moving stacks).
    :returns: list of ``(level, code, message)``, level ``"error"`` or
        ``"warning"``; empty when the settings are fit for H/V.
    """
    out = []
    ac = str(_get(params, "cc", "cc_type_single_station_AC", "PCC")).strip().upper()
    if ac != "CC":
        out.append(("error", "cc_type_single_station_AC",
                    f"cc_type_single_station_AC={ac} normalises each component to "
                    f"unit power, so (E+N)/Z is ≈2 over the band: use CC"))
    for key in ("time_norm_before_whiten", "time_norm_after_whiten"):
        v = float(_get(params, "cc", key, 0.0))
        if v < 0:
            kind = "one-bit" if v == -1 else "RAMN"
            out.append(("error", key,
                        f"{key}={v:g} ({kind}) equalises the power of each component: "
                        f"use 0, or a clip ≥ 2 × RMS"))
        elif 0 < v < 2:
            out.append(("warning", key,
                        f"{key}={v:g}: clipping at {v:g} × RMS biases H/V by a few %"))
    norm = str(_get(params, "cc", "cc_normalisation", "NO")).strip().upper()
    if norm not in ("NO", "N"):
        out.append(("error", "cc_normalisation",
                    f"cc_normalisation={norm} scales each autocorrelation separately: use NO"))
    if route == "stack":
        if not _yes(_get(params, "cc", "keep_all", "N")):
            out.append(("warning", "keep_all",
                        "cc.keep_all=N: the daily Z, E, N stacks may cover different windows"))
        for cat in ("cc", "stack"):
            m = str(_get(params, cat, "stack_method", "linear")).strip().lower()
            if m != "linear":
                out.append(("warning", f"{cat}.stack_method",
                            f"{cat}.stack_method={m}: a nonlinear stack can give negative "
                            f"power; H/V is not validated for it"))
        if _yes(_get(params, "stack", "wienerfilt", "N")):
            out.append(("warning", "stack.wienerfilt",
                        "stack.wienerfilt=Y: H/V is not validated on Wiener-filtered stacks"))
    return out


def _yes(v):
    return v is True or str(v).strip().upper() in ("Y", "YES", "TRUE", "1")


def _parzen(n):
    """Parzen (de la Vallée Poussin) window of *n* points."""
    from scipy.signal.windows import parzen
    return parzen(n)


def ac_power(ac, fs, nfft=None):
    """Power spectrum of two-sided autocorrelations ``(..., lags)``.

    Lag 0 is in the middle (MSNoise CCF layout). It is moved to index 0, the
    negative lags wrapped to the end: the FFT of an even function is real,
    so the real part is the power (Blackman–Tukey). A Parzen window over
    the lags keeps it positive (its transform is ≥ 0) and its side lobes
    decay as 1/f⁴: a strong band (the microseism) does not leak into the
    weak bands of the spectrum. A Bartlett window (side lobes in 1/f²) did:
    on a synthetic with H/V = 3.5 at 5.5 Hz and a microseism 3·10⁴ times
    stronger on Z, it gave 2.9 (Parzen: 3.4, the smoothed truth). NaN
    samples count as 0.

    :param nfft: FFT length (≥ number of lags); default the next power of 2.
    :returns: ``(freqs, power)``, power ``(..., nfft // 2 + 1)``.
    """
    ac = np.nan_to_num(np.asarray(ac, dtype=float))
    n = ac.shape[-1]
    nfft = nfft or int(2 ** np.ceil(np.log2(n)))
    if nfft < n:
        raise ValueError(f"ac_power: nfft ({nfft}) < number of lags ({n})")
    ac = ac * _parzen(n)
    m = n // 2
    buf = np.zeros(ac.shape[:-1] + (nfft,))
    buf[..., :n - m] = ac[..., m:]                  # lags 0 … +maxlag
    buf[..., nfft - m:] = ac[..., :m]               # lags −maxlag … −dt
    return np.fft.rfftfreq(nfft, 1.0 / fs), np.fft.rfft(buf, axis=-1).real


def hv_ratio(pz, pe, pn, estimator="mean", axis=0):
    """H/V from the powers of the windows of a group (along *axis*).

    - ``mean``: √(mean(E + N) / mean(Z)), the ratio of the mean powers, as a
      linear stack of autocorrelations gives (loud windows weigh more);
    - ``geometric``: √(10^(mean log10(E + N) − mean log10(Z))), each window
      weighs the same;
    - ``median``: median over the windows of √((E + N) / Z).

    Powers ≤ 0 (an AC power can be slightly negative where the spectrum is
    near zero) are NaN. ``estimator=None``: H/V of each window.
    """
    pz, pe, pn = (np.asarray(p, dtype=float) for p in (pz, pe, pn))
    h = pe + pn
    with np.errstate(divide="ignore", invalid="ignore"):
        h = np.where(h > 0, h, np.nan)
        z = np.where(pz > 0, pz, np.nan)
        if estimator is None:
            return np.sqrt(h / z)
        if estimator == "mean":
            return np.sqrt(np.nanmean(h, axis=axis) / np.nanmean(z, axis=axis))
        if estimator == "geometric":
            return np.sqrt(10 ** (np.nanmean(np.log10(h), axis=axis)
                                  - np.nanmean(np.log10(z), axis=axis)))
        if estimator == "median":
            return np.nanmedian(np.sqrt(h / z), axis=axis)
    raise ValueError(f"estimator must be one of {ESTIMATORS} or None, not {estimator!r}")


def octave_smooth(freqs, power, centers, width=0.125):
    """Mean of 10·log10(*power*) over [fc·2^(−w/2), fc·2^(w/2)] for each centre.

    As ObsPy's PPSD (and MSNoise's PSD): the average is in dB, i.e. a
    geometric mean of the power. Returned in linear power; NaN where the
    interval holds no frequency.

    :param power: ``(..., freqs)``; values ≤ 0 are clipped to the smallest float.
    """
    f = np.asarray(freqs, dtype=float)
    lp = 10 * np.log10(np.maximum(np.asarray(power, dtype=float), np.finfo(float).tiny))
    cs = np.concatenate([np.zeros(lp.shape[:-1] + (1,)), np.cumsum(lp, axis=-1)], axis=-1)
    fc = np.asarray(centers, dtype=float)
    lo = np.searchsorted(f, fc * 2 ** (-width / 2), "left")
    hi = np.searchsorted(f, fc * 2 ** (width / 2), "right")
    n = hi - lo
    with np.errstate(divide="ignore", invalid="ignore"):
        out = 10 ** ((cs[..., hi] - cs[..., lo]) / n / 10)
    return np.where(n > 0, out, np.nan)


def select_windows(times, time_of_weekday=None, time_zone="UTC"):
    """Windows whose time falls in one of the *time_of_weekday* intervals.

    As ObsPy's PPSD: ``[(weekday, start, end), ...]``, ISO weekday 1 (Monday)
    … 7 (Sunday) or −1 for any day, *start* ≤ hour of day ≤ *end* (hours, as
    floats). *times* (naive UTC) are converted to *time_zone* (IANA name)
    first. ``None``: all windows.

    :returns: boolean array.
    """
    t = pd.DatetimeIndex(times)
    if time_of_weekday is None:
        return np.ones(len(t), bool)
    if time_zone not in (None, "UTC"):
        t = t.tz_localize("UTC").tz_convert(time_zone)
    hour = np.asarray(t.hour + t.minute / 60 + t.second / 3600, dtype=float)
    wd = np.asarray(t.dayofweek) + 1               # ISO: Monday = 1
    keep = np.zeros(len(t), bool)
    for weekday, start, end in time_of_weekday:
        k = (hour >= start) & (hour <= end)
        if weekday != -1:
            k &= wd == weekday
        keep |= k
    return keep


def reject_transients(power, k=3.0, times=None, window="2h", floor=2.0):
    """Windows not hit by a transient, on any component.

    Robust score of each window against its neighbours, so that a daily
    cycle of the noise level is not mistaken for transients: r = log P −
    running median of log P over ±*window* (centred; the day's median when
    fewer than 5 windows), and a window is rejected when r > *k* × 1.4826 ×
    MAD(r) **and** P > *floor* × its running median, on any component.

    A threshold on P / (day median) instead (former rule) rejected whole
    daytime hours on stations with a day/night cycle (34 % of the daytime
    windows at a 10× cycle, none at night), quietly turning H/V into a
    night-time H/V. This rule keeps 2–4 % of rejections by day and by night
    and catches ≥ 90 % of single ×10 transients (synthetics).

    :param power: ``(windows, components)`` window powers (AC zero lag, i.e.
        the power of the whole band, or the mean PSD power); NaN counts as
        rejected.
    :param times: window times (sorted); default: evenly spaced, 30 min.
    :returns: boolean array, True = kept.
    """
    from scipy.ndimage import median_filter
    p = np.asarray(power, dtype=float)
    if p.ndim == 1:
        p = p[:, None]
    keep = np.isfinite(p).all(axis=1) & (p > 0).all(axis=1)
    if keep.sum() < 3:
        return keep
    lp = np.log(p[keep])
    step = (pd.Series(pd.DatetimeIndex(times)[keep]).diff().median()
            if times is not None and keep.sum() > 1 else pd.Timedelta("30min"))
    half = max(1, int(round(pd.Timedelta(window) / step))) if step > pd.Timedelta(0) else 4
    if len(lp) >= 5:
        base = median_filter(lp, size=(2 * half + 1, 1), mode="nearest")
    else:
        base = np.median(lp, axis=0, keepdims=True)
    r = lp - base
    mad = 1.4826 * np.median(np.abs(r - np.median(r, axis=0)), axis=0)
    bad = ((r > k * np.maximum(mad, 1e-12)) & (r > np.log(floor))).any(axis=1)
    out = keep.copy()
    out[np.flatnonzero(keep)[bad]] = False
    return out


def group_hv(times, pz, pe, pn, freq="1D", estimator="mean"):
    """H/V per *freq* group of windows (window times, naive UTC).

    :returns: ``(labels, hv (groups, f), n windows per group)``; ``freq=None``:
        one group per window.
    """
    t = pd.DatetimeIndex(times)
    if freq is None:
        return t, hv_ratio(pz, pe, pn, None), np.ones(len(t), int)
    keys = t.floor(freq)
    labels, hv, n = [], [], []
    for key in np.unique(keys):
        sel = np.asarray(keys == key)
        labels.append(key)
        hv.append(hv_ratio(pz[sel], pe[sel], pn[sel], estimator))
        n.append(int(sel.sum()))
    return pd.DatetimeIndex(labels), np.array(hv), np.array(n)


def _select(times, zl, time_of_weekday, time_zone, reject):
    keep = select_windows(times, time_of_weekday, time_zone)
    if reject is not None and keep.any():
        kept = np.flatnonzero(keep)
        keep[kept] = reject_transients(zl[kept], reject, times=np.asarray(times)[kept])
    return keep


def ac_day(args):
    """H/V of one day from the windowed ACs (``keep_all``): worker of get_hvsr.

    *args*: ``(root, cc_lineage, filter_step, station, comps, day, fs, nfft,
    freq, estimator, time_of_weekday, time_zone, reject, smooth, win)``;
    *win*: the window length (s), ``cc.corr_duration``: the files label each
    window with its end, the H/V with its start (so a day holds its windows);
    *comps*: (Z, H1, H2) component names, e.g. ``("ZZ", "EE", "NN")``;
    *smooth*: ``None`` or ``(centers, width)`` (octave smoothing of the powers).

    :returns: ``None`` or ``(labels, hv, n, freqs)``.
    """
    (root, cc_lineage, filter_step, station, comps, day, fs, nfft, freq, estimator,
     time_of_weekday, time_zone, reject, smooth, win) = args
    from .io import xr_get_ccf_all
    try:
        w = [xr_get_ccf_all(root, cc_lineage, filter_step, station, station, c, day)
             for c in comps]
    except (FileNotFoundError, KeyError, OSError):
        return None
    common = sorted(set.intersection(*[set(x.times.values) for x in w]))
    if not common:
        return None
    w = [x.sel(times=common).values for x in w]
    t = pd.DatetimeIndex(common) - pd.Timedelta(seconds=float(win))   # window starts
    zl = np.column_stack([x[:, x.shape[1] // 2] for x in w])
    zl[~np.isfinite(np.column_stack([x.sum(axis=1) for x in w]))] = np.nan
    keep = _select(t, zl, time_of_weekday, time_zone, reject)
    if not keep.any():
        return None
    f, p = None, []
    for x in w:
        f, px = ac_power(x[keep], fs, nfft)
        p.append(px)
    if smooth is not None:
        centers, width = smooth
        p = [octave_smooth(f, px, centers, width) for px in p]
        f = np.asarray(centers)
    labels, hv, n = group_hv(t[keep], *p, freq=freq, estimator=estimator)
    return labels, hv, n, f


def psd_day(args):
    """H/V of one day from the PSD windows: worker of get_hvsr.

    *args*: ``(root, lineage, step_name, seeds, day, freq, estimator,
    time_of_weekday, time_zone, reject, band)``; *seeds*: (Z, H1, H2) seed
    ids; *band*: ``(fmin, fmax)`` of the window power used by *reject*.
    """
    (root, lineage, step_name, seeds, day, freq, estimator, time_of_weekday,
     time_zone, reject, band) = args
    from .io import xr_load_psd
    dfs = []
    for sid in seeds:
        ds = xr_load_psd(root, lineage, step_name, sid, day)
        if ds is None:
            return None
        with ds:
            df = ds["PSD"].load().to_pandas()
        df.columns = 1.0 / df.columns.values.astype(float)        # periods → Hz
        dfs.append(10 ** (df.sort_index(axis=1) / 10))            # dB → linear power
    common = dfs[0].index.intersection(dfs[1].index).intersection(dfs[2].index)
    if not len(common):
        return None
    p = [d.loc[common].values for d in dfs]
    f = dfs[0].columns.values
    t = pd.DatetimeIndex(common)
    sel = (f >= band[0]) & (f <= band[1])
    zl = np.column_stack([np.nanmean(px[:, sel], axis=1) for px in p])
    keep = _select(t, zl, time_of_weekday, time_zone, reject)
    if not keep.any():
        return None
    labels, hv, n = group_hv(t[keep], *(px[keep] for px in p), freq=freq, estimator=estimator)
    return labels, hv, n, f
