"""Clock errors from noise cross-correlations (OBS and other free-running clocks).

Convention
----------
MSNoise correlates pair "AB" as ``C_AB(tau) = sum_t A(t) B(t + tau)``.  If the
clock of station *i* reads true time plus :math:`\\delta_i` (a sample stamped
*t* holds the ground motion of true time :math:`t-\\delta_i`), then

.. math::

    C^{rec}_{ij}(\\tau) = C^{true}_{ij}(\\tau - \\Delta_{ij}),
    \\qquad \\Delta_{ij} = \\delta_j - \\delta_i .

The whole function moves by :math:`\\Delta_{ij}` towards positive lags.  A
velocity change :math:`\\varepsilon = -dv/v` instead stretches it: an arrival
at :math:`\\pm T` moves to :math:`\\pm T(1+\\varepsilon)`.  With :math:`s^+`
and :math:`s^-` the shifts (towards positive lag) measured on the causal and
acausal sides,

.. math::

    s^\\pm = \\Delta_{ij} \\pm \\varepsilon T
    \\;\\Rightarrow\\; \\Delta_{ij} = (s^+ + s^-)/2 .

Two measurements follow (Stehly et al. 2007; Sens-Schönfelder 2008;
Gouédard et al. 2014; Hable et al. 2018; Naranjo et al. 2024):

- **time-lapse** (:func:`lapse_shift`): :math:`s^\\pm` of each stack against
  a reference.  Gives :math:`\\Delta_{ij}(t) - \\Delta_{ij}^{ref}`; robust to
  asymmetric noise sources.
- **symmetry** (:func:`symmetry_shift`): the acausal side, time-reversed,
  against the causal side of the same function.  Causal arrival at
  :math:`T + \\Delta`, reversed acausal at :math:`T - \\Delta`, so the lag
  between them is :math:`2\\Delta`.  Absolute, but biased by asymmetric
  illumination (only the average over many pairs is reliable).

The per-pair :math:`\\Delta_{ij}` are then inverted for station clock errors
(:func:`invert_network`), with reference stations (GPS-timed land stations)
held at zero.

Shifts are measured by the slope of the cross-spectrum phase over a band
(as in MWCS, Clarke et al. 2011), which is accurate to a small fraction of a
sample.  Methods ported (re-implemented) from OCloC (Naranjo et al. 2024,
Apache-2.0) and the descriptions in Gouédard et al. (2014) and Hable et al.
(2018).
"""

import numpy as np
import pandas as pd

__all__ = ["phase_delay", "lapse_shift", "symmetry_shift", "invert_network",
           "invert_epochs", "fit_drift", "pair_shifts"]


def _taper(n, frac=0.1):
    w = np.ones(n)
    m = max(1, int(frac * n))
    ramp = 0.5 * (1 - np.cos(np.pi * np.arange(m) / m))
    w[:m] = ramp
    w[-m:] = ramp[::-1]
    return w


def phase_delay(cur, ref, fs, fmin, fmax, smooth=5):
    """Delay of *cur* with respect to *ref* (s, positive: *cur* is late).

    Cross-spectrum phase slope fitted through the origin over [fmin, fmax],
    weighted by coherence (MWCS formula, Clarke et al. 2011).

    :returns: ``(delay, error, mean_coherence)``
    """
    cur = np.asarray(cur, float)
    ref = np.asarray(ref, float)
    n = len(cur)
    w = _taper(n)
    a = (cur - cur.mean()) * w
    b = (ref - ref.mean()) * w
    nfft = int(2 ** np.ceil(np.log2(2 * n)))
    fa = np.fft.rfft(a, nfft)
    fb = np.fft.rfft(b, nfft)
    freq = np.fft.rfftfreq(nfft, 1.0 / fs)
    cross = fa * np.conj(fb)
    k = np.ones(smooth) / smooth if smooth > 1 else np.ones(1)
    sxy = np.convolve(cross, k, mode="same")
    sxx = np.convolve(np.abs(fa) ** 2, k, mode="same")
    syy = np.convolve(np.abs(fb) ** 2, k, mode="same")
    coh = np.abs(sxy) / np.sqrt(sxx * syy + 1e-300)
    sel = (freq >= fmin) & (freq <= fmax)
    if sel.sum() < 3:
        return np.nan, np.nan, np.nan
    phi = np.angle(sxy[sel])
    f = freq[sel]
    c = np.clip(coh[sel], 1e-6, 0.999999)
    wgt = np.sqrt(c ** 2 / (1 - c ** 2))
    wgt = wgt / wgt.mean()
    # cur late by d -> cross = A conj(B) = |.|e^{-i 2 pi f d}  -> phi = -2 pi f d
    x = -2 * np.pi * f
    m = np.sum(wgt * x * phi) / np.sum(wgt * x * x)
    resid = phi - m * x
    dof = max(len(f) - 1, 1)
    e = np.sqrt(np.sum((wgt * resid) ** 2) / dof / np.sum(wgt * x * x))
    return float(m), float(e), float(c.mean())


def _side_slices(taxis, tmin, tmax):
    taxis = np.asarray(taxis)
    pos = (taxis >= tmin) & (taxis <= tmax)
    neg = (taxis <= -tmin) & (taxis >= -tmax)
    return pos, neg


def lapse_shift(ccf, ref, taxis, fs, fmin, fmax, tmin, tmax):
    """Time-lapse clock shift of *ccf* against *ref*.

    Measures the delay on the causal window [tmin, tmax] and the acausal
    window [-tmax, -tmin] separately; returns
    ``(clock, dvv_term, err, coh)`` with ``clock = (s+ + s-)/2`` (the shift
    common to both sides) and ``dvv_term = (s+ - s-)/2`` (the opposite
    part, :math:`\\varepsilon T` from a velocity change).
    """
    pos, neg = _side_slices(taxis, tmin, tmax)
    sp, ep, cp = phase_delay(np.asarray(ccf)[pos], np.asarray(ref)[pos], fs, fmin, fmax)
    sn, en, cn = phase_delay(np.asarray(ccf)[neg], np.asarray(ref)[neg], fs, fmin, fmax)
    return (0.5 * (sp + sn), 0.5 * (sp - sn), 0.5 * np.hypot(ep, en),
            0.5 * (cp + cn))


def symmetry_shift(ccf, taxis, fs, fmin, fmax, tmin, tmax):
    """Absolute clock shift :math:`\\Delta` from the causal/acausal symmetry.

    The acausal window is time-reversed and its delay to the causal window
    measured; :math:`\\Delta` is half that delay.
    :returns: ``(delta, err, coh)``
    """
    taxis = np.asarray(taxis)
    ccf = np.asarray(ccf)
    pos, neg = _side_slices(taxis, tmin, tmax)
    causal = ccf[pos]
    acausal_rev = ccf[neg][::-1]
    n = min(len(causal), len(acausal_rev))
    d, e, c = phase_delay(causal[:n], acausal_rev[:n], fs, fmin, fmax)
    return 0.5 * d, 0.5 * e, c


def pair_shifts(stacks, ref, taxis, fs, fmin, fmax, tmin, tmax, mode="lapse"):
    """Shifts of a (times, taxis) array of stacks for one pair/component.

    :param stacks: ``pandas.DataFrame`` (index: times, columns: lag) or 2-D
        array with a ``times`` attribute ignored.
    :returns: DataFrame indexed like *stacks* with columns
        ``shift, err, coh`` (and ``dvv_term`` for ``mode="lapse"``).
    """
    if isinstance(stacks, pd.DataFrame):
        idx = stacks.index
        arr = stacks.values
    else:
        arr = np.asarray(stacks)
        idx = np.arange(arr.shape[0])
    rows = []
    for line in arr:
        if not np.all(np.isfinite(line)) or not np.any(line):
            rows.append((np.nan,) * (4 if mode == "lapse" else 3))
            continue
        if mode == "lapse":
            rows.append(lapse_shift(line, ref, taxis, fs, fmin, fmax, tmin, tmax))
        else:
            rows.append(symmetry_shift(line, taxis, fs, fmin, fmax, tmin, tmax))
    cols = ["shift", "dvv_term", "err", "coh"] if mode == "lapse" else ["shift", "err", "coh"]
    return pd.DataFrame(rows, index=idx, columns=cols)


def invert_epochs(obs, stations, reference=None, min_coh=0.0):
    """Station clock errors per epoch from pair shifts.

    Solves, for every epoch independently, :math:`d_{ij} = \\delta_j - \\delta_i`
    by weighted least squares (weights :math:`1/\\sigma^2`).  With
    *reference* stations their :math:`\\delta` is fixed to 0; without, the
    minimum-norm solution (mean zero) is returned, which synchronises the
    network but not to UTC.

    :param obs: DataFrame with columns ``time, sta1, sta2, shift, err``
        (and optionally ``coh``); several rows per pair (components) allowed.
    :param stations: list of station names (all unknowns).
    :param reference: list of station names held at zero.
    :returns: ``(delta, sigma)`` DataFrames (index time, columns stations).
    """
    reference = set(reference or [])
    stations = list(stations)
    col = {s: k for k, s in enumerate(stations)}
    o = obs.dropna(subset=["shift", "err"])
    if "coh" in o:
        o = o[o["coh"] >= min_coh]
    out, sig = {}, {}
    for t, g in o.groupby("time"):
        G = np.zeros((len(g), len(stations)))
        r = np.arange(len(g))
        G[r, [col[s] for s in g.sta2]] += 1.0
        G[r, [col[s] for s in g.sta1]] -= 1.0
        d = g["shift"].values
        w = 1.0 / np.maximum(g["err"].values, 1e-6)
        keep = [k for k, s in enumerate(stations) if s not in reference]
        A = G[:, keep] * w[:, None]
        b = d * w
        # stations with no observation this epoch stay undetermined
        seen = np.abs(G[:, keep]).sum(0) > 0
        A = A[:, seen]
        cols = [stations[keep[k]] for k in np.flatnonzero(seen)]
        if A.shape[1] == 0:
            continue
        if not reference:
            # minimum-norm: append mean-zero constraint
            A = np.vstack([A, np.ones(A.shape[1]) * w.mean()])
            b = np.append(b, 0.0)
        x, *_ = np.linalg.lstsq(A, b, rcond=None)
        res = b[:len(d)] - A[:len(d)] @ x
        dof = max(len(d) - A.shape[1], 1)
        s2 = np.sum(res ** 2) / dof
        try:
            cov = np.linalg.pinv(A.T @ A) * max(s2, 1.0)
            se = np.sqrt(np.clip(np.diag(cov), 0, None))
        except np.linalg.LinAlgError:
            se = np.full(len(x), np.nan)
        row = {s: np.nan for s in stations}
        srow = dict(row)
        for s in reference:
            row[s] = 0.0
            srow[s] = 0.0
        for s, v, e in zip(cols, x, se):
            row[s] = v
            srow[s] = e
        out[t] = row
        sig[t] = srow
    return (pd.DataFrame.from_dict(out, orient="index")[stations].sort_index(),
            pd.DataFrame.from_dict(sig, orient="index")[stations].sort_index())


def invert_network(obs, stations, reference=None, t0=None, min_coh=0.0,
                   nboot=0, seed=0):
    """Linear clock model :math:`\\delta_i(t) = a_i (t - t_0) + b_i`, all stations at once.

    Naranjo et al. (2024), eq. 5-6; weighted least squares.

    :param obs: as in :func:`invert_epochs`; ``time`` must be datetime-like.
    :param nboot: bootstrap resamples (over rows) for confidence intervals.
    :returns: DataFrame (index station) with ``drift_s_per_day, offset_s``
        and, when ``nboot``, ``drift_lo, drift_hi, offset_lo, offset_hi``
        (2.5 and 97.5 percentiles).
    """
    reference = set(reference or [])
    o = obs.dropna(subset=["shift", "err"]).copy()
    if "coh" in o:
        o = o[o["coh"] >= min_coh]
    t = pd.to_datetime(o["time"])
    t0 = pd.Timestamp(t0) if t0 is not None else t.min()
    o["tday"] = (t - t0).dt.total_seconds() / 86400.0
    unk = [s for s in stations if s not in reference]
    col = {s: k for k, s in enumerate(unk)}

    def solve(df):
        n = len(df)
        G = np.zeros((n, 2 * len(unk)))
        r = np.arange(n)
        for sign, key in ((1.0, "sta2"), (-1.0, "sta1")):
            for k, s in enumerate(df[key].values):
                if s in col:
                    j = col[s]
                    G[r[k], 2 * j] += sign * df["tday"].values[k]
                    G[r[k], 2 * j + 1] += sign
        w = 1.0 / np.maximum(df["err"].values, 1e-6)
        A = G * w[:, None]
        b = df["shift"].values * w
        if not reference:
            A = np.vstack([A, np.tile([0.0, 1.0], len(unk)) * w.mean(),
                           np.tile([1.0, 0.0], len(unk)) * w.mean()])
            b = np.append(b, [0.0, 0.0])
        x, *_ = np.linalg.lstsq(A, b, rcond=None)
        return x

    x = solve(o)
    res = pd.DataFrame({"drift_s_per_day": x[0::2], "offset_s": x[1::2]}, index=unk)
    if nboot:
        rng = np.random.default_rng(seed)
        bs = np.array([solve(o.iloc[rng.integers(0, len(o), len(o))]) for _ in range(nboot)])
        res["drift_lo"] = np.percentile(bs[:, 0::2], 2.5, axis=0)
        res["drift_hi"] = np.percentile(bs[:, 0::2], 97.5, axis=0)
        res["offset_lo"] = np.percentile(bs[:, 1::2], 2.5, axis=0)
        res["offset_hi"] = np.percentile(bs[:, 1::2], 97.5, axis=0)
    for s in reference:
        res.loc[s] = 0.0
    res.index.name = "station"
    return res


def _huber_lstsq(G, y, w0, k=1.345, niter=20):
    """Weighted least squares with Huber reweighting (IRLS)."""
    w = w0.copy()
    x = np.linalg.lstsq(G * w[:, None], y * w, rcond=None)[0]
    for _ in range(niter):
        r = y - G @ x
        sc = 1.4826 * np.median(np.abs(r - np.median(r))) + 1e-12
        u = np.abs(r) / (k * sc)
        w = w0 * np.where(u <= 1, 1.0, 1.0 / np.maximum(u, 1e-12))
        x_new = np.linalg.lstsq(G * np.sqrt(w)[:, None], y * np.sqrt(w), rcond=None)[0]
        if np.allclose(x_new, x, atol=1e-9):
            x = x_new
            break
        x = x_new
    return x, y - G @ x


def fit_drift(series, sigma=None, jump_threshold=None, min_side=3, max_jumps=3):
    """Robust linear fit of one station's clock series, with jump detection.

    Huber-reweighted least squares (single bad epochs do not tilt the
    drift).  Jumps: a step is accepted where the medians of the *min_side*
    detrended epochs before and after differ by more than *jump_threshold*
    (s); the strongest is taken first, up to *max_jumps*.  Each segment gets
    its own offset; the drift is shared.

    :param series: pandas Series (datetime index) of clock errors (s).
    :returns: dict ``drift_s_per_day, offset_s, jumps`` (list of
        ``(time, size)``), ``residual_std`` (robust, s).
    """
    s = series.dropna()
    if len(s) < 3:
        return {"drift_s_per_day": np.nan, "offset_s": np.nan, "jumps": [],
                "residual_std": np.nan}
    td = (s.index - s.index[0]).total_seconds().values / 86400.0
    y = s.values.astype(float)
    w0 = np.ones(len(s)) if sigma is None else \
        1.0 / np.maximum(sigma.reindex(s.index).fillna(np.nanmedian(sigma)).values, 1e-6)
    w0 = w0 / np.mean(w0)
    seg = np.zeros(len(s), int)
    jumps = []

    def design(seg):
        nseg = seg.max() + 1
        G = np.zeros((len(s), 1 + nseg))
        G[:, 0] = td
        G[np.arange(len(s)), 1 + seg] = 1.0
        return G
    x, res = _huber_lstsq(design(seg), y, w0)
    if jump_threshold is not None:
        for _ in range(max_jumps):
            best = None
            for k in range(min_side, len(s) - min_side + 1):
                if seg[k] != seg[k - 1]:
                    continue
                step = np.median(res[k:k + min_side]) - np.median(res[k - min_side:k])
                if abs(step) > jump_threshold and (best is None or abs(step) > abs(best[1])):
                    best = (k, step)
            if best is None:
                break
            seg[best[0]:] += 1
            x, res = _huber_lstsq(design(seg), y, w0)
        # sizes of the accepted jumps from the fitted segment offsets
        for j in range(1, seg.max() + 1):
            k = int(np.flatnonzero(seg == j)[0])
            jumps.append((s.index[k], float(x[1 + j] - x[j])))
    mad = 1.4826 * np.median(np.abs(res - np.median(res)))
    return {"drift_s_per_day": float(x[0]), "offset_s": float(x[1]),
            "jumps": jumps, "residual_std": float(mad)}
