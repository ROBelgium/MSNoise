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
- **symmetry** (:func:`symmetry_shift`): arrival times on both sides of
  the same function.  Causal arrival at :math:`T + \\Delta`, acausal at
  :math:`-T + \\Delta`, so :math:`\\Delta = (t^+ - |t^-|)/2`.  Absolute, but
  biased by asymmetric illumination and coarse for one pair (envelope
  arrival times).  Assumes the same wave train on both sides: failed on
  the RHUM-RUM OBS network (offsets of seconds), use only as a check.
- **jumps** (:func:`lag_td`, :func:`detect_steps`): daily correlations
  against a reference by time-domain lag, then step detection.  Stacks
  spanning a jump underestimate it.

The per-pair :math:`\\Delta_{ij}` are then inverted for station clock errors
(:func:`invert_network`), with reference stations (GPS-timed land stations)
held at zero.

Shifts are measured by the slope of the cross-spectrum phase over a band
(as in MWCS, Clarke et al. 2011), which is accurate to a small fraction of a
sample.  The network inversion follows OCloC (Naranjo et al. 2024,
Apache-2.0) and the descriptions in Gouédard et al. (2014) and Hable et al.
(2018).
"""

import logging

import numpy as np
import pandas as pd

logger = logging.getLogger("msnoise.clock")

__all__ = ["phase_delay", "lapse_shift", "symmetry_shift", "invert_network",
           "lag_td", "detect_steps", "check_references",
           "invert_epochs", "fit_drift", "pair_shifts"]


def _taper(n, frac=0.1):
    w = np.ones(n)
    m = max(1, int(frac * n))
    ramp = 0.5 * (1 - np.cos(np.pi * np.arange(m) / m))
    w[:m] = ramp
    w[-m:] = ramp[::-1]
    return w


def phase_delay(cur, ref, fs, fmin, fmax, smooth=5, iterations=30):
    """Delay of *cur* with respect to *ref* (s, positive: *cur* is late).

    Cross-spectrum phase slope fitted through the origin over [fmin, fmax],
    weighted by coherence (MWCS formula, Clarke et al. 2011).

    A single fit is biased towards zero: incoherent frequency bins have
    random phases that add to the denominator of the slope but not to its
    numerator (40 % low on 10-day stacks of a 0.7-coherence pair).  The
    estimate is therefore iterated: *cur* is shifted back by the current
    delay and the residual slope added, which converges geometrically.

    The error is the scatter of the phases about the line, propagated with the
    correlation of neighbouring frequency bins. NaN when [fmin, fmax] holds
    less than one independent value (band narrower than 2 to 3 / window
    length): nothing to measure the scatter with. The noise is taken as
    constant over the window; if it decays like the coda, the error is 0.7–0.85
    of the scatter.

    :param iterations: number of demodulation steps (1: single fit).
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
    sxx = np.convolve(np.abs(fa) ** 2, k, mode="same")
    syy = np.convolve(np.abs(fb) ** 2, k, mode="same")
    sel = (freq >= fmin) & (freq <= fmax)
    if sel.sum() < 3:
        return np.nan, np.nan, np.nan
    f = freq[sel]
    # cur late by d -> cross = A conj(B) = |.|e^{-i 2 pi f d}  -> phi = -2 pi f d
    x = -2 * np.pi * f
    d = 0.0
    for _ in range(max(1, int(iterations))):
        # remove the current delay before smoothing (Gauss-Newton on the
        # wrapped residual, as in MWCS): the residual slope is small
        sxy = np.convolve(cross * np.exp(2j * np.pi * freq * d), k, mode="same")
        coh = np.abs(sxy) / np.sqrt(sxx * syy + 1e-300)
        phi = np.angle(sxy[sel])
        c = np.clip(coh[sel], 1e-6, 0.999999)
        wgt = np.sqrt(c ** 2 / (1 - c ** 2))
        wgt = wgt / wgt.mean()
        dd = np.sum(wgt * x * phi) / np.sum(wgt * x * x)
        d += dd
        if abs(dd) < 1e-5 / fs:
            break
    resid = phi - dd * x
    # neighbouring bins are correlated (zero padding, taper, smoothing): F bins
    # per independent one, from the spectrum of the squared taper, once for the
    # noise and once for the reference it multiplies, seen through the smoothing
    rho = np.abs(np.fft.rfft(w ** 2, nfft)[:4 * smooth + 40]) ** 2
    rho = np.concatenate([rho[:0:-1], rho])
    rho = np.convolve(np.convolve(rho, k), k)
    F = float(rho.sum() / rho.max())
    N = max(len(f) / F, 1.5)
    e = (np.sqrt(F * N / (N - 1) * np.sum((wgt * x * resid) ** 2))
         / np.sum(wgt * x * x)) if len(f) >= F else np.nan
    return float(d), float(e), float(c.mean())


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


def _bandpass(x, fs, fmin, fmax):
    X = np.fft.rfft(x)
    f = np.fft.rfftfreq(len(x), 1.0 / fs)
    X[(f < fmin) | (f > fmax)] = 0
    return np.fft.irfft(X, len(x))


def _peak_time(env, t):
    """Time of the envelope maximum, refined by a parabola through 3 samples."""
    k = int(np.argmax(env))
    if 0 < k < len(env) - 1:
        y0, y1, y2 = env[k - 1], env[k], env[k + 1]
        den = y0 - 2 * y1 + y2
        off = 0.5 * (y0 - y2) / den if den != 0 else 0.0
        return t[k] + off * (t[1] - t[0])
    return t[k]


def _centroid(env, t, half):
    """Energy centroid of *env* within *half* seconds of its maximum."""
    tm = t[int(np.argmax(env))]
    sel = np.abs(t - tm) <= half
    return float(np.sum(env[sel] * t[sel]) / np.sum(env[sel]))


def symmetry_shift(ccf, taxis, fs, fmin, fmax, tmin, tmax, method="envelope"):
    """Absolute clock shift :math:`\\Delta` from the causal/acausal symmetry.

    The causal arrival sits at :math:`T + \\Delta`, the acausal one at
    :math:`-T + \\Delta`, so :math:`\\Delta = (t^+ - |t^-|)/2`.

    - ``method="envelope"`` (default; after Naranjo et al. 2024, who use the
      envelopes to choose the windows, then correlate the waveforms):
      arrival times are the energy centroids around the maxima of the smoothed band-passed
      envelopes on each side.  It does not
      compare waveforms, so it works when the two sides carry different
      signals (one-sided sources, water-coupled modes on OBS pairs).
    - ``method="phase"``: phase-slope delay between the causal window and the
      time-reversed acausal window.  Only valid when the two sides have the
      same waveform; on ocean-bottom pairs it is insensitive (it missed
      drifts and a 1 s jump on RHUM-RUM).

    :returns: ``(delta, err, snr)`` -- for ``"envelope"`` the third value is
        the smaller side's envelope peak over its median (a quality measure).
    """
    taxis = np.asarray(taxis, float)
    ccf = np.asarray(ccf, float)
    pos, neg = _side_slices(taxis, tmin, tmax)
    if method == "phase":
        causal = ccf[pos]
        acausal_rev = ccf[neg][::-1]
        n = min(len(causal), len(acausal_rev))
        d, e, c = phase_delay(causal[:n], acausal_rev[:n], fs, fmin, fmax)
        return 0.5 * d, 0.5 * e, c
    from scipy.signal import hilbert
    x = _bandpass(ccf - ccf.mean(), fs, fmin, fmax)
    env = np.abs(hilbert(x)) ** 2
    # smooth the energy envelope over one period of fmin, then take the
    # energy centroid within one period of fmin around its maximum
    k = max(1, int(round(fs / fmin))) | 1          # odd: no half-sample shift
    env = np.convolve(env, np.ones(k) / k, mode="same")
    tp = _centroid(env[pos], taxis[pos], 1.0 / fmin)
    tn = _centroid(env[neg], taxis[neg], 1.0 / fmin)
    snr_p = env[pos].max() / (np.median(env[pos]) + 1e-300)
    snr_n = env[neg].max() / (np.median(env[neg]) + 1e-300)
    snr = min(snr_p, snr_n)
    delta = 0.5 * (tp - abs(tn))
    # timing error of an envelope peak ~ a quarter period / SNR
    err = 0.25 / (0.5 * (fmin + fmax)) / max(snr, 1.0)
    return float(delta), float(err), float(snr)


def lag_td(cur, ref, fs, max_lag=3.0, up=10, window=None):
    """Delay of *cur* against *ref* (s): maximum of the time-domain cross-correlation.

    FFT resampling by *up*, no phase fitting.  Robust for large shifts and for waveform changes (use it for clock
    jumps); *window* is an optional boolean mask applied to both traces.
    :returns: ``(delay, peak_correlation)``
    """
    from scipy.signal import correlate, resample
    a = np.asarray(ref, float)
    b = np.asarray(cur, float)
    if window is not None:
        a = np.where(window, a, 0.0)
        b = np.where(window, b, 0.0)
    if not (np.any(a) and np.any(b)):
        return np.nan, np.nan
    a = resample(a, len(a) * up)
    b = resample(b, len(b) * up)
    cc = correlate(b, a, mode="full")
    lags = np.arange(-len(a) + 1, len(a)) / (up * fs)
    sel = np.abs(lags) <= max_lag
    k = int(np.argmax(cc[sel]))
    peak = cc[sel][k] / np.sqrt(np.sum(a * a) * np.sum(b * b))
    return float(lags[sel][k]), float(peak)


def detect_steps(series, threshold, min_side=5, max_steps=5, nmad=6.0):
    """Steps in a (daily) clock series.

    Candidate steps are the differences between the medians of *min_side*
    values after and before each sample; the strongest is accepted if it
    exceeds both *threshold* (s) and *nmad* times the robust day-to-day
    scatter, then the search repeats within the segments.  Finally the sizes
    are measured by one robust fit, an offset per segment and a common drift
    (a drifting clock changed the size of the steps), and steps below
    *threshold* are dropped.

    :returns: list of ``(time, size)``, time being the first sample after
        the step.
    """
    s = series.dropna()
    y = s.values.astype(float)
    if len(y) < 2 * min_side:
        return []
    d = np.diff(y)
    noise = 1.4826 * np.median(np.abs(d - np.median(d))) / np.sqrt(2)
    thr = max(threshold, nmad * noise / np.sqrt(min_side))
    cuts = []
    for _ in range(max_steps):
        best = None
        for k in range(min_side, len(y) - min_side + 1):
            if k in cuts:
                continue
            lo = max([0] + [c for c in cuts if c < k])
            hi = min([len(y)] + [c for c in cuts if c > k])
            if k - lo < min_side or hi - k < min_side:
                continue
            step = np.median(y[k:k + min_side]) - np.median(y[k - min_side:k])
            if abs(step) > thr and (best is None or abs(step) > abs(best[1])):
                best = (k, step)
        if best is None:
            break
        # refine: medians tie when the window holds one sample of the other
        # side; means do not
        k0 = best[0]
        lo = max([0] + [c for c in cuts if c < k0])
        hi = min([len(y)] + [c for c in cuts if c > k0])
        cand = [k for k in range(max(lo + min_side, k0 - min_side),
                                 min(hi - min_side, k0 + min_side) + 1)] or [k0]
        kbest = max(cand, key=lambda k: abs(np.mean(y[k:min(hi, k + min_side)])
                                            - np.mean(y[max(lo, k - min_side):k])))
        cuts.append(kbest)
    # re-measure the steps (offsets of the segments, common drift) and
    # drop the weakest one below threshold until all remain (a transient
    # excursion gives two opposite steps that vanish together)
    cuts = sorted(cuts)
    td = (s.index - s.index[0]) / pd.Timedelta("1D")
    while cuts:
        seg = np.searchsorted(cuts, np.arange(len(y)), side="right")
        G = np.column_stack([np.asarray(td, float)] + [seg == j for j in range(len(cuts) + 1)])
        offsets = _huber_lstsq(G.astype(float), y, np.ones(len(y)))[0][1:]
        sizes = [float(v) for v in np.diff(offsets)]
        weak = int(np.argmin(np.abs(sizes)))
        if abs(sizes[weak]) < thr:
            cuts.pop(weak)
            continue
        # a short excursion (two opposite steps less than 2*min_side apart
        # that cancel) is not a clock jump
        pair = next((i_ for i_ in range(len(cuts) - 1)
                     if cuts[i_ + 1] - cuts[i_] < 2 * min_side
                     and sizes[i_] * sizes[i_ + 1] < 0
                     and abs(sizes[i_] + sizes[i_ + 1])
                     < 0.5 * max(abs(sizes[i_]), abs(sizes[i_ + 1]))), None)
        if pair is None:
            break
        del cuts[pair:pair + 2]
    return [(s.index[k], sz) for k, sz in zip(cuts, sizes)] if cuts else []


def check_references(obs, references, stations=None, max_drift=1e-4, min_coh=0.0):
    """Consistency of the reference stations, by majority.

    Every pair of references is compared: one is held at zero, the other
    freed, using all observations, and the freed one's clock series is
    fitted.  A reference is accepted when it agrees (drift within
    *max_drift*, s/day) with at least half of the other references.
    (RHUM-RUM: MAID drifted 0.57 ms/day against ETAN, SGIL and STPI, which
    agree within 0.02 ms/day.)

    :returns: DataFrame (index station) with ``median_drift_s_per_day``,
        ``n_agree``, ``n_other`` and ``ok``.
    """
    references = list(references)
    stations = list(stations) if stations is not None else \
        sorted(set(obs.sta1) | set(obs.sta2))
    if len(references) < 2:
        return pd.DataFrame(columns=["median_drift_s_per_day", "n_agree", "n_other", "ok"])
    drift = {}
    for a in references:
        d, s = invert_epochs(obs, stations, reference=[a], min_coh=min_coh)
        for b in references:
            if b != a:
                drift[(a, b)] = fit_drift(d[b], s[b])["drift_s_per_day"]
    rows = {}
    for r in references:
        vals = [drift[(o, r)] for o in references if o != r]
        agree = sum(np.isfinite(v) and abs(v) <= max_drift for v in vals)
        rows[r] = {"median_drift_s_per_day": float(np.nanmedian(vals)),
                   "n_agree": int(agree), "n_other": len(vals),
                   "ok": bool(agree >= len(vals) / 2.0)}
    return pd.DataFrame.from_dict(rows, orient="index")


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
    out = pd.DataFrame(rows, index=idx, columns=cols)
    if out["shift"].notna().any() and out["err"].isna().all():
        logger.warning(f"clock: {fmin}-{fmax} Hz is too narrow for {tmin}-{tmax} s of lag: "
                       "no error, the shifts are ignored by the network inversion")
    return out


def _linked(sta1, sta2, reference):
    """Stations joined to a *reference* station by a chain of pairs."""
    known, pairs = set(reference), set(zip(sta1, sta2))
    while True:
        new = {b if a in known else a for a, b in pairs if (a in known) != (b in known)}
        if not new:
            return known
        known |= new


def invert_epochs(obs, stations, reference=None, min_coh=0.0):
    """Station clock errors per epoch from pair shifts.

    Solves, for every epoch independently, :math:`d_{ij} = \\delta_j - \\delta_i`
    by weighted least squares (weights :math:`1/\\sigma^2`).  With
    *reference* stations their :math:`\\delta` is fixed to 0; without, the
    minimum-norm solution (mean zero) is returned, which synchronises the
    network but not to UTC. A station that no chain of pairs joins to a
    reference at an epoch is NaN there: its clock is not measured.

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
    lost = {}
    for t, g in o.groupby("time"):
        if reference:
            linked = _linked(g.sta1, g.sta2, reference)
            for s in set(g.sta1) | set(g.sta2):
                if s not in linked:
                    lost[s] = lost.get(s, 0) + 1
            g = g[g.sta1.isin(linked) & g.sta2.isin(linked)]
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
    if lost:
        logger.warning("clock: no pair joins these stations to a reference (epochs "
                       "left NaN): %s", ", ".join(f"{s} ({n})" for s, n in sorted(lost.items())))
    if not out:
        empty = pd.DataFrame(columns=stations, dtype=float)
        return empty, empty.copy()
    return (pd.DataFrame.from_dict(out, orient="index")[stations].sort_index(),
            pd.DataFrame.from_dict(sig, orient="index")[stations].sort_index())


def invert_network(obs, stations, reference=None, t0=None, min_coh=0.0,
                   nboot=0, seed=0):
    """Linear clock model :math:`\\delta_i(t) = a_i (t - t_0) + b_i`, all stations at once.

    Naranjo et al. (2024), eq. 5-6; weighted least squares. With *reference*,
    stations that no chain of pairs joins to one are NaN.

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
    apart = set()
    if reference:
        linked = _linked(o.sta1, o.sta2, reference)
        apart = set(stations) - linked
        o = o[o.sta1.isin(linked) & o.sta2.isin(linked)]
    t = pd.to_datetime(o["time"])
    t0 = pd.Timestamp(t0) if t0 is not None else t.min()
    o["tday"] = (t - t0).dt.total_seconds() / 86400.0
    unk = [s for s in stations if s not in reference and s not in apart]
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
    for s in sorted(apart):
        res.loc[s] = np.nan
    res.index.name = "station"
    return res


def _huber_lstsq(G, y, w0, k=1.345, niter=20):
    """Weighted least squares with Huber reweighting (IRLS).

    *w0* multiplies the residuals (1/σ): the weights are its square.
    """
    x = np.linalg.lstsq(G * w0[:, None], y * w0, rcond=None)[0]
    for _ in range(niter):
        r = (y - G @ x) * w0
        sc = 1.4826 * np.median(np.abs(r - np.median(r))) + 1e-12
        u = np.abs(r) / (k * sc)
        w = w0 / np.sqrt(np.maximum(u, 1.0))
        x_new = np.linalg.lstsq(G * w[:, None], y * w, rcond=None)[0]
        if np.allclose(x_new, x, atol=1e-9):
            x = x_new
            break
        x = x_new
    return x, y - G @ x


def fit_drift(series, sigma=None, jump_threshold=None, min_side=3, max_jumps=3,
              jumps=None):
    """Robust linear fit of one station's clock series, with jump detection.

    Huber-reweighted least squares (single bad epochs do not tilt the
    drift).  Jumps: a step is accepted where the medians of the *min_side*
    detrended epochs before and after differ by more than *jump_threshold*
    (s); the strongest is taken first, up to *max_jumps*.  Each segment gets
    its own offset; the drift is shared.

    :param series: pandas Series (datetime index) of clock errors (s).
    :param jumps: known jump times (e.g. from :func:`detect_steps` on daily
        correlations, which locate them to the day); the series is split
        there and no detection is run.  Epochs whose stack straddles a jump
        should be removed by the caller.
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
    found = []

    def design(seg):
        nseg = seg.max() + 1
        G = np.zeros((len(s), 1 + nseg))
        G[:, 0] = td
        G[np.arange(len(s)), 1 + seg] = 1.0
        return G
    if jumps:
        for tj in sorted(pd.to_datetime(list(jumps))):
            seg[s.index >= tj] += 1
        # drop empty segments (jumps outside the series or between epochs)
        seg = np.unique(seg, return_inverse=True)[1]
        jump_threshold = None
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
    if seg.max() > 0:
        # sizes of the jumps from the fitted segment offsets
        for j in range(1, seg.max() + 1):
            k = int(np.flatnonzero(seg == j)[0])
            found.append((s.index[k], float(x[1 + j] - x[j])))
    mad = 1.4826 * np.median(np.abs(res - np.median(res)))
    return {"drift_s_per_day": float(x[0]), "offset_s": float(x[1]),
            "jumps": found, "residual_std": float(mad)}
