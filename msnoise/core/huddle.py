"""Huddle tests: self-noise, orientation, relative gain and response of co-located sensors.

N sensors record the same ground motion side by side (same model with the same
or different gains, other brands, a short-period reference...).  Per component,
the output of sensor *i* is modelled as

.. math::

    X_i(f) = H_i(f)\\,S(f) + n_i(f)

with :math:`S` the common ground motion, :math:`H_i` the sensor response and
:math:`n_i` its self-noise (sensor + digitizer, incoherent between sensors).
With the cross-spectra :math:`P_{ij} = \\langle X_i^* X_j \\rangle`:

- **self-noise** (Sleeman, van Wettum & Trampert 2006, BSSA 96(1)):
  :math:`N_{ii} = P_{ii} - P_{ji} P_{ik} / P_{jk}` for any two other sensors
  *j*, *k*; no assumption on the responses.  With N > 3 sensors every pair
  (*j*, *k*) gives an estimate: :func:`selfnoise` returns their median
  (``"triplets"``) or fits all sensors at once with a one-factor model
  :math:`P = g g^H + \\mathrm{diag}(n)` (``"factor"``, experimental: a few
  % low in tests, and slower).  ``"coherence"``
  (two sensors) is a cross-check: a band
  where two- and three-sensor estimates disagree points at a problem in the
  test (Tasič 2020).
- **relative response**: :math:`H_i / H_j = P_{ki} / P_{kj}` (any *k* ≠ *i*,
  *j*), or :math:`g_i / g_j` from the factor model.
- **relative gain**: the relative response amplitude in the microseism band
  (4–8 s by default; Ringler et al. 2015, J. Seismol. 19; Ringler et al.
  2021, PAGEOPH 178), and the plain PSD ratio for comparison.
- **orientation**: relative azimuth of each sensor's horizontals against the
  reference sensor, least squares on band-passed traces (4–8 s; Ringler et
  al. 2021).  Misalignment leaks the coherent signal into the self-noise
  (Gerner & Bokelmann 2013): horizontals are rotated before the estimates.
- **poles and zeros** (:func:`fit_paz`): the relative response times the
  reference's nominal response is fitted by perturbing the nominal poles and
  zeros (gain, long-period corner frequency and damping by default): coarse
  grid search, then non-linear least squares, with 99 % intervals from the
  Jacobian (Ringler et al. 2012, BSSA 102(2)).  :func:`batch_stats` compares
  the sensors of a batch.

Practice (Ringler & Hutt 2010; Ringler et al. 2021): several days, 4 h
windows with 50 % overlap, percentiles over windows, results compared with
the NLNM.  Coherent noise (tilt, temperature, pressure) is not self-noise but
is counted as such; a low coherence makes the estimates unreliable.
"""
from __future__ import annotations

import itertools
import logging
import warnings

import numpy as np

__all__ = [
    "cross_spectra", "fsmooth", "sleeman", "orientation", "rotate_horizontals", "selfnoise",
    "relative_response", "relative_gain", "coherence", "paz_response",
    "fit_paz", "batch_stats", "smooth_octave", "huddle",
]

log = logging.getLogger("msnoise.huddle")


# ----------------------------------------------------------------- spectra --
def cross_spectra(data, fs, window=14400.0, overlap=0.5, nperseg=None):
    """Cross-spectral matrices per window.

    :param data: array (n_sensors, n_samples), same start and rate.  NaN
        samples (gaps) make the windows that contain them NaN.
    :param window: window length (s); each window is a Welch average of
        sub-segments of *nperseg* samples (default window / 4, 50 % overlap,
        Hann, linear detrend).
    :returns: ``f`` (Hz), ``P`` complex (n_windows, n_freq, n, n), one-sided
        density with ``P[..., i, j] = <conj(X_i) X_j>``, and the window start
        offsets (s).
    """
    from scipy.signal import detrend, get_window
    x = np.asarray(data, float)
    n, npts = x.shape
    nwin = int(round(window * fs))
    if nwin > npts:
        nwin = npts
    step = max(1, int(round(nwin * (1 - overlap))))
    nseg = int(nperseg or nwin // 4)
    sstep = max(1, nseg // 2)
    w = get_window("hann", nseg)
    scale = 1.0 / (fs * (w ** 2).sum())
    f = np.fft.rfftfreq(nseg, 1.0 / fs)
    starts = list(range(0, npts - nwin + 1, step))
    P = np.full((len(starts), f.size, n, n), np.nan + 0j)
    for k, s0 in enumerate(starts):
        seg = x[:, s0:s0 + nwin]
        if not np.all(np.isfinite(seg)):
            continue
        acc = np.zeros((f.size, n, n), complex)
        m = 0
        for t0 in range(0, nwin - nseg + 1, sstep):
            X = np.fft.rfft(detrend(seg[:, t0:t0 + nseg], axis=1) * w, axis=1)
            acc += np.einsum("if,jf->fij", X.conj(), X)
            m += 1
        acc *= scale / max(m, 1)
        if nseg % 2 == 0:
            acc[1:-1] *= 2.0
        else:
            acc[1:] *= 2.0
        P[k] = acc
    return f, P, np.array(starts) / fs


def coherence(P):
    """Magnitude-squared coherence :math:`|P_{ij}|^2 / (P_{ii} P_{jj})`."""
    d = np.real(np.diagonal(P, axis1=-2, axis2=-1))
    return np.abs(P) ** 2 / (d[..., :, None] * d[..., None, :])


# ------------------------------------------------------------- self-noise --
def sleeman(P, i, j, k):
    """Sleeman et al. (2006) self-noise of sensor *i* from the triplet (i, j, k).

    :math:`N_{ii} = P_{ii} - P_{ji} P_{ik} / P_{jk}` (real part).
    """
    P = np.asarray(P)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.real(P[..., i, i]) - np.real(P[..., j, i] * P[..., i, k] / P[..., j, k])


def selfnoise(P, method="sleeman", mask=True):
    """Self-noise PSD of every sensor (same units as *P*).

    :param P: (..., n, n) cross-spectra (one window or many).
    :param method: ``"sleeman"`` (Sleeman et al. 2006: exact three-channel
        estimate for n = 3, median over all triplets containing the sensor
        for n > 3; alias ``"triplets"``), ``"factor"`` (one-factor model,
        all sensors at once; n ≥ 3) or ``"coherence"`` (two sensors:
        :math:`P_{ii}\\,(1 - |P_{ij}| / \\sqrt{P_{ii} P_{jj}})`, median over
        the other sensors; the mean noise of the two, in units of sensor *i*,
        where it is well below the signal, each one's own where it is far
        above). At one frequency any gain and phase between the sensors
        cancel, unlike in
        :math:`P_{ii} - \\mathrm{Re}\\,P_{ij}` (Holcomb 1989), where a gain
        difference of 1 % leaves 1 % of the ground motion in the noise.
    :param mask: non-physical (≤ 0) values → NaN.  Use False before taking
        quantiles over windows (masking first biases them high).
    :returns: (..., n) real.
    """
    P = np.asarray(P)
    n = P.shape[-1]
    d = np.real(np.diagonal(P, axis1=-2, axis2=-1))
    out = np.full(d.shape, np.nan)
    if method in ("sleeman", "triplets"):
        if n < 3:
            raise ValueError("Sleeman's method needs at least 3 sensors")
        for i in range(n):
            est = [sleeman(P, i, j, k)
                   for j, k in itertools.combinations([s for s in range(n) if s != i], 2)]
            if len(est) == 1:
                out[..., i] = est[0]
            else:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", RuntimeWarning)
                    out[..., i] = np.nanmedian(np.stack(est, -1), -1)
    elif method == "factor":
        if n < 3:
            raise ValueError("the factor model needs at least 3 sensors")
        out = _factor(P)[1]
    elif method == "coherence":
        for i in range(n):
            with np.errstate(invalid="ignore", divide="ignore"):
                est = [d[..., i] * (1 - np.abs(P[..., i, j]) / np.sqrt(d[..., i] * d[..., j]))
                       for j in range(n) if j != i]
            out[..., i] = np.nanmedian(np.stack(est, -1), -1)
    else:
        raise ValueError(f"unknown method {method!r}")
    if mask:
        with np.errstate(invalid="ignore"):
            out[~(out > 0)] = np.nan
    return out


def _factor(P, niter=30, tol=1e-6):
    """One-factor model ``P = a a^H + diag(noise)`` per (..., f).

    Principal-factor iterations (leading eigenpair of ``P - diag(noise)``),
    started from the Sleeman estimate, vectorised over all leading axes.
    Returns ``g`` (..., n) with ``g ∝ H`` (phase of sensor 0 removed) and
    ``noise``.
    """
    P = np.asarray(P)
    shp = P.shape[:-2]
    n = P.shape[-1]
    M = P.reshape(-1, n, n)
    ok = np.all(np.isfinite(M.reshape(M.shape[0], -1)), 1)
    G = np.full((M.shape[0], n), np.nan + 0j)
    N = np.full((M.shape[0], n), np.nan)
    if not ok.any():
        return G.reshape(shp + (n,)), N.reshape(shp + (n,))
    M = M[ok]
    M = 0.5 * (M + np.conj(np.swapaxes(M, -1, -2)))
    d = np.real(np.diagonal(M, axis1=-2, axis2=-1))
    with np.errstate(all="ignore"):
        noise = selfnoise(M, "sleeman", mask=True)
    noise = np.where(np.isfinite(noise), noise, 0.1 * d)
    floor = 1e-9 * d.max(-1, keepdims=True)
    idx = np.arange(n)
    for _ in range(niter):
        R = M.copy()
        R[:, idx, idx] = d - noise
        lam, vec = np.linalg.eigh(R)
        a = np.sqrt(np.maximum(lam[:, -1], 0.0))[:, None] * vec[:, :, -1]
        new = np.maximum(d - np.abs(a) ** 2, floor)
        done = np.max(np.abs(new - noise) / d) < tol
        noise = new
        if done:
            break
    # P_ij = <X_i^* X_j> = conj(H_i) H_j S: the eigenvector holds conj(H_i)
    g = np.conj(a)
    g = g * np.exp(-1j * np.angle(g[:, :1]))
    G[ok], N[ok] = g, noise
    return G.reshape(shp + (n,)), N.reshape(shp + (n,))


def fsmooth(f, P, frac=1 / 8.0, axis=-3):
    """Fractional-octave average of (cross-)spectra along the frequency axis.

    Averaging the cross-spectra *before* the ratios of :func:`selfnoise` and
    :func:`relative_response` adds degrees of freedom: estimates from few
    averages are biased low (a ratio of noisy spectra).
    """
    if not frac:
        return P
    f = np.asarray(f, float)
    x = np.moveaxis(np.asarray(P), axis, 0)
    out = np.full(x.shape, np.nan, dtype=x.dtype)
    fac = 2 ** (frac / 2)
    for k, fk in enumerate(f):
        if fk <= 0:
            continue
        sel = (f >= fk / fac) & (f <= fk * fac)
        out[k] = x[sel].mean(0)
    return np.moveaxis(out, 0, axis)


def fsmooth_bins(f, frac=1 / 8.0):
    """Number of frequency bins averaged by :func:`fsmooth` at each frequency."""
    f = np.asarray(f, float)
    if not frac:
        return np.ones(f.size, int)
    fac = 2 ** (frac / 2)
    return np.array([((f >= fk / fac) & (f <= fk * fac)).sum() if fk > 0 else 0 for fk in f])


# ------------------------------------------------------ relative response --
def relative_response(P, ref=0, method="sleeman"):
    """Relative response :math:`H_i / H_{ref}` (complex, (..., n)).

    ``"sleeman"``: median (real and imaginary parts) of
    :math:`P_{ki} / P_{k,ref}` over the third sensors *k*; ``"factor"``:
    :math:`g_i / g_{ref}`.  With two sensors, :math:`P_{ref,i} / P_{ref,ref}`
    (biased by the reference's self-noise).
    """
    P = np.asarray(P)
    n = P.shape[-1]
    out = np.full(P.shape[:-1], np.nan + 0j)
    if method == "factor" and n >= 3:
        g = _factor(P)[0]
        return g / g[..., ref:ref + 1]
    for i in range(n):
        if i == ref:
            out[..., i] = 1.0
            continue
        ks = [k for k in range(n) if k not in (i, ref)]
        if not ks:
            out[..., i] = P[..., ref, i] / P[..., ref, ref]
            continue
        r = np.stack([P[..., k, i] / P[..., k, ref] for k in ks], -1)
        out[..., i] = np.nanmedian(r.real, -1) + 1j * np.nanmedian(r.imag, -1)
    return out


def relative_gain(f, P, ref=0, band=(1 / 8.0, 1 / 4.0), method="sleeman"):
    """Relative gain of every sensor against *ref* in *band* (Hz).

    :returns: dict ``coherent`` (|H_i / H_ref| averaged over the band, per
        window, (n_windows, n)) and ``psd`` (sqrt of the PSD ratio, Ringler et
        al. 2015; includes the self-noise).
    """
    sel = (f >= band[0]) & (f <= band[1])
    h = relative_response(P[:, sel], ref=ref, method=method)
    d = np.real(np.diagonal(P[:, sel], axis1=-2, axis2=-1))
    return {"coherent": np.nanmean(np.abs(h), 1),
            "psd": np.sqrt(np.nanmean(d / d[..., ref:ref + 1], 1))}


# ------------------------------------------------------------- orientation --
def orientation(n_ref, e_ref, n_i, e_i, fs, band=(1 / 8.0, 1 / 4.0)):
    """Azimuth (degrees, clockwise) of sensor *i*'s north axis.

    Relative to the reference's north, least squares on band-passed traces.

    Sensor *i* with azimuth α records ``N_i = N cos α + E sin α``,
    ``E_i = -N sin α + E cos α``; :func:`rotate_horizontals` undoes it.

    :returns: (azimuth, correlation after rotation).
    """
    from scipy.signal import butter, sosfiltfilt
    sos = butter(4, band, btype="band", fs=fs, output="sos")
    a = [sosfiltfilt(sos, np.nan_to_num(np.asarray(x, float))) for x in (n_ref, e_ref, n_i, e_i)]
    nr, er, ni, ei = a
    alpha = np.arctan2(np.sum(er * ni - nr * ei), np.sum(nr * ni + er * ei))
    n2, e2 = rotate_horizontals(ni, ei, np.degrees(alpha))
    num = np.sum(nr * n2 + er * e2)
    den = np.sqrt(np.sum(nr ** 2 + er ** 2) * np.sum(n2 ** 2 + e2 ** 2))
    return float(np.degrees(alpha)), float(num / den)


def rotate_horizontals(n_i, e_i, azimuth):
    """North and east of a sensor whose north axis points at *azimuth* (deg)."""
    a = np.radians(azimuth)
    return n_i * np.cos(a) - e_i * np.sin(a), n_i * np.sin(a) + e_i * np.cos(a)


# ------------------------------------------------------------ poles/zeros --
def paz_response(f, zeros, poles, gain=1.0, norm_freq=1.0):
    """Response of a Laplace (rad/s) pole-zero model, ``gain`` at *norm_freq*."""
    s = 2j * np.pi * np.asarray(f, float)
    sn = 2j * np.pi * norm_freq

    def t(x):
        num = np.prod([x - z for z in zeros], axis=0) if len(zeros) else 1.0
        den = np.prod([x - p for p in poles], axis=0) if len(poles) else 1.0
        return num / den
    return gain * t(s) / np.abs(t(sn))


def _lp_pair(poles):
    """Index of the long-period conjugate pole pair (smallest |p|, Im > 0)."""
    cand = [(abs(p), k) for k, p in enumerate(poles) if p.imag > 0]
    if not cand:
        return None
    k = min(cand)[1]
    pc = poles[k].conjugate()
    j = min(range(len(poles)), key=lambda m: abs(poles[m] - pc) if m != k else np.inf)
    return k, j


def fit_paz(f, target, zeros, poles, weights=None, norm_freq=1.0,
            free=("gain", "f0", "h", "delay"), grid=11, span=0.3, gain0=None, n_eff=None):
    """Fit perturbations of nominal poles and zeros to a measured response.

    *target* is the complex response to fit (e.g. relative response times the
    reference's nominal response).  Free parameters: ``gain`` (factor at
    *norm_freq*), ``f0`` and ``h`` (corner frequency and damping of the
    long-period pole pair), ``delay`` (s, a time shift: timing or
    digitizer-filter delay not matched by the metadata); other poles and
    zeros stay nominal.  Misfit: log amplitude and phase, weighted.  Coarse
    grid search (±*span*) then :func:`scipy.optimize.least_squares` (Ringler
    et al. 2012); 99 % intervals from the Jacobian.

    :param gain0: nominal gain (default: median of |target| / |model|).
    :param n_eff: number of independent frequencies (smoothed spectra are
        correlated): the covariance is scaled by n / n_eff.
    :returns: dict of best values, ``ci99`` (half-widths), ``nominal`` values,
        ``rms`` and the fitted ``response``.
    """
    from scipy.optimize import least_squares
    f = np.asarray(f, float)
    target = np.asarray(target, complex)
    w = np.ones_like(f) if weights is None else np.asarray(weights, float)
    ok = np.isfinite(target) & (np.abs(target) > 0) & np.isfinite(w) & (w > 0)
    f, target, w = f[ok], target[ok], w[ok]
    poles = list(np.asarray(poles, complex))
    zeros = list(np.asarray(zeros, complex))
    lp = _lp_pair(poles)
    p0 = poles[lp[0]] if lp else None
    f0n = abs(p0) / (2 * np.pi) if lp else np.nan
    hn = -p0.real / abs(p0) if lp else np.nan
    base = paz_response(f, zeros, poles, 1.0, norm_freq)
    g0 = float(np.median(np.abs(target) / np.abs(base))) if gain0 is None else float(gain0)
    nominal = {"gain": g0, "f0": f0n, "h": hn, "delay": 0.0}
    free = [p for p in free if p in ("gain", "delay") or lp]
    if "delay" in free:
        # starting delay from the phase slope (unwrapped)
        ph = np.unwrap(np.angle(target / base))
        slope = np.polyfit(2 * np.pi * f, ph, 1, w=np.sqrt(w))[0]
        nominal_start = {"delay": -slope}
    else:
        nominal_start = {}

    def model(x):
        v = dict(nominal)
        v.update(zip(free, x))
        pp = list(poles)
        if lp:
            w0 = 2 * np.pi * v["f0"]
            hh = v["h"]
            p = w0 * (-hh + 1j * np.sqrt(max(1 - hh ** 2, 0.0))) if hh < 1 else complex(-w0 * hh, 0)
            pp[lp[0]], pp[lp[1]] = p, p.conjugate()
        return paz_response(f, zeros, pp, v["gain"], norm_freq) \
            * np.exp(-2j * np.pi * f * v["delay"])

    sw = np.sqrt(w)

    def resid(x):
        r = np.log(model(x) / target)
        return np.concatenate([sw * r.real, sw * np.angle(np.exp(1j * r.imag))])

    x0 = np.array([nominal_start.get(p, nominal[p]) for p in free])
    shape = [k for k, p in enumerate(free) if p in ("f0", "h")]
    if grid and shape:
        axes = [np.linspace(x0[k] * (1 - span), min(x0[k] * (1 + span), 0.999) if p == "h"
                            else x0[k] * (1 + span), grid) if k in shape else [x0[k]]
                for k, p in enumerate(free)]
        x0 = np.array(min(itertools.product(*axes),
                          key=lambda x: np.sum(resid(np.array(x)) ** 2)))
    lo = [{"h": 1e-3, "delay": -np.inf}.get(p, 0.0) for p in free]
    hi = [{"h": 0.999}.get(p, np.inf) for p in free]
    sol = least_squares(resid, x0, bounds=(lo, hi), x_scale="jac")
    J = sol.jac
    dof = max(1, sol.fun.size - len(free))
    s2 = np.sum(sol.fun ** 2) / dof
    try:
        cov = np.linalg.inv(J.T @ J) * s2
        if n_eff:
            cov *= max(1.0, f.size / float(n_eff))
        ci = 2.576 * np.sqrt(np.diag(cov))
    except np.linalg.LinAlgError:
        ci = np.full(len(free), np.nan)
    out = dict(nominal)
    out.update(zip(free, sol.x))
    out["ci99"] = dict(zip(free, ci))
    out["nominal"] = nominal
    out["rms"] = float(np.sqrt(s2))
    out["response"] = model(sol.x)
    out["f"] = f
    return out


def batch_stats(table, params=("gain", "f0", "h"), z=3.0, min_rel=0.005):
    """Statistics of fitted parameters over a batch of sensors.

    :param table: DataFrame, one row per sensor (and component), columns
        *params*.
    :returns: (summary DataFrame: mean, std, median, robust sigma (1.4826
        MAD), relative spread; table with robust z-scores and an ``outlier``
        flag: |z| > *z* on any parameter).  The robust sigma used for z has a
        floor of *min_rel* × |median| (identical sensors: no flag from
        sub-per-mille scatter).
    """
    import pandas as pd
    t = table.copy()
    rows = {}
    flag = np.zeros(len(t), bool)
    for p in params:
        if p not in t:
            continue
        x = t[p].astype(float)
        med = x.median()
        rs = 1.4826 * (x - med).abs().median()
        rows[p] = {"mean": x.mean(), "std": x.std(), "median": med, "robust_sigma": rs,
                   "rel_spread": rs / abs(med) if med else np.nan, "n": int(x.notna().sum())}
        rz = max(rs, min_rel * abs(med))
        zz = (x - med) / rz if rz > 0 else x * 0.0
        t[f"z_{p}"] = zz
        flag |= (zz.abs() > z).fillna(False).values
    t["outlier"] = flag
    return pd.DataFrame(rows).T, t


# ---------------------------------------------------------------- helpers --
def smooth_octave(f, x, frac=1 / 8.0):
    """Running mean over ±*frac*/2 octave (NaN-aware), along the last axis."""
    f = np.asarray(f, float)
    x = np.asarray(x, float)
    out = np.full(x.shape, np.nan)
    fac = 2 ** (frac / 2)
    for k, fk in enumerate(f):
        if fk <= 0:
            continue
        sel = (f >= fk / fac) & (f <= fk * fac)
        with np.errstate(all="ignore"):
            out[..., k] = np.nanmean(x[..., sel], -1)
    return out


def _sensor_id(tr):
    s = tr.stats
    return f"{s.network}.{s.station}.{s.location}"


def _to_zne(st, inventory):
    """Channels 1/2 → N/E with the inventory azimuths (per sensor).

    Data must be float arrays with NaN in the gaps (a masked gap in one
    channel would otherwise leak wrong samples into the rotated ones).
    """
    out = st.copy()
    ids = sorted({_sensor_id(tr) for tr in out})
    for sid in ids:
        sub = out.select(id=sid + ".*")
        if any(tr.stats.channel[-1] in "12" for tr in sub) and inventory is not None:
            try:
                sub.rotate("->ZNE", inventory=inventory)
            except Exception as exc:  # noqa: BLE001
                log.warning(f"{sid}: no rotation to ZNE ({exc}); 1/2 kept as N/E")
    for tr in out:
        c = tr.stats.channel
        if c[-1] in "12":
            tr.stats.channel = c[:-1] + ("N" if c[-1] == "1" else "E")
    return out


def _response(inventory, tr_id, t, f, output="ACC"):
    try:
        resp = inventory.get_response(tr_id, t)
        return resp.get_evalresp_response_for_frequencies(f, output=output)
    except Exception:  # noqa: BLE001
        return None


def _delay(x, dt, fs):
    """*x* delayed by *dt* seconds (fractional, frequency domain; NaN kept)."""
    bad = ~np.isfinite(x)
    y = np.where(bad, 0.0, x)
    n = y.size
    Y = np.fft.rfft(y, 2 * n)
    f = np.fft.rfftfreq(2 * n, 1.0 / fs)
    y = np.fft.irfft(Y * np.exp(-2j * np.pi * f * dt), 2 * n)[:n]
    if bad.any():
        y[bad] = np.nan
    return y


def _bandpass(x, fs, band):
    from scipy.signal import butter, sosfiltfilt
    sos = butter(4, band, btype="band", fs=fs, output="sos")
    x = np.asarray(x, float)
    ok = np.isfinite(x)
    y = sosfiltfilt(sos, np.where(ok, x - np.nanmean(x), 0.0))
    y[~ok] = np.nan
    return y


def _polarity(x_ref, x, fs, band):
    """+1 / -1: sign of the zero-lag correlation in *band*."""
    a, b = _bandpass(x_ref, fs, band), _bandpass(x, fs, band)
    ok = np.isfinite(a) & np.isfinite(b)
    return 1 if np.sum(a[ok] * b[ok]) >= 0 else -1


# -------------------------------------------------------------- top level --
def huddle(st, inventory=None, ref=None, window=14400.0, overlap=0.5, nperseg=None,
           components="ZNE", band=(1 / 8.0, 1 / 4.0), align=True,
           method="sleeman", quantiles=(0.05, 0.5, 0.95), smooth=1 / 8.0,
           min_bins=3):
    """Huddle-test analysis of co-located sensors.

    :param st: Stream with the sensors (``NET.STA.LOC`` each), same sampling
        rate; channels Z/N/E or Z/1/2 (rotated with *inventory*).  Traces are
        cut to the common time span; sub-sample start offsets are corrected
        by a fractional shift; gaps → NaN windows (dropped).
    :param inventory: responses (optional): PSDs and self-noise in
        acceleration (dB re 1 (m/s²)²/Hz) instead of counts.
    :param ref: reference sensor id (default: the first sensor).  Horizontals
        are oriented against it; relative responses and gains are against it
        (or, for a component it lacks, against the first sensor that has it:
        ``rel_reference``).
    :param band: microseism band (Hz) for orientation, polarity and relative
        gain.
    :param method: self-noise and relative-response method
        (:func:`selfnoise`).  Components recorded by only two sensors use
        the coherence, their mean noise (a warning is logged).
    :param smooth: fractional-octave averaging of the cross-spectra before
        the estimates (adds degrees of freedom; per-window estimates from few
        averages are biased low).
    :param min_bins: per-window quantiles are NaN where the smoothing averages
        fewer bins (lowest frequencies: still biased low there).
    :returns: xarray Dataset with ``psd``, ``selfnoise`` (quantiles of the
        per-window estimates, counts²/Hz or (m/s²)²/Hz), ``selfnoise_mean``
        (from the cross-spectra averaged over all windows: the least biased
        curve), ``*_db``, ``coherence`` (median over windows, mean over the
        other sensors), ``rel_real``/``rel_imag`` (complex median relative
        response) with ``rel_amp``/``rel_phase``, ``gain_coherent``/
        ``gain_psd`` (median and 2.5/97.5 % over windows), ``azimuth``
        (relative to the reference, after the inventory azimuths),
        ``polarity`` (±1 per sensor and component, data flipped before the
        estimates when -1) and ``start_offset`` (s, corrected).
    """
    prep = _prepare(st, inventory, ref, components, align, band)
    st, fs, t0, t1, sensors, data = prep["st"], prep["fs"], prep["t0"], prep["t1"], \
        prep["sensors"], prep["data"]
    res = {}
    f = None
    for c in components:
        have = [s for s in sensors if data.get((s, c)) is not None]
        if len(have) < 2:
            continue
        out = _estimate(np.vstack([data[(s, c)] for s in have]), fs, window, overlap,
                        nperseg, smooth, method, band)
        if out is None:
            continue
        f = out.pop("f")
        res[c] = dict(out, sensors=have)
        if have[0] != sensors[0]:
            log.warning(f"{c}: reference {sensors[0]} lacks this component; relative "
                        f"responses and gains against {have[0]}")
        if len(have) == 2:
            g = np.nanmedian(out["gain"]["coherent"][:, 1])
            log.warning(f"{c}: only two sensors, self-noise from their coherence: the mean "
                        f"noise of the two, not each one's (relative gain {g:.3f})")
    if f is None:
        raise ValueError("not enough sensors with a common component")
    attrs = dict(reference=sensors[0], method=method, window_s=window,
                 smooth_octave=smooth or 0.0, min_bins=min_bins, overlap=overlap,
                 band_hz=list(band), starttime=str(t0), endtime=str(t1))
    ds = _assemble(res, f, st, inventory, sensors, components, quantiles, prep, attrs)
    nb = fsmooth_bins(f, smooth)
    low = nb < min_bins
    for k in ("selfnoise", "selfnoise_db"):
        ds[k] = ds[k].where(~xr_mask(ds, low))
    return ds


def xr_mask(ds, mask):
    """DataArray of *mask* along ``ds.frequency``."""
    import xarray as xr
    return xr.DataArray(np.asarray(mask, bool), coords={"frequency": ds.frequency},
                        dims="frequency")


def _prepare(st, inventory, ref, components, align, band):
    """Data ready for the estimates.

    Float/NaN data, N/E, common span with sub-sample alignment, reference
    first, horizontals oriented to the reference, polarities.
    """
    st = st.copy().merge(fill_value=None)
    for tr in st:
        tr.data = np.ma.filled(np.ma.masked_invalid(np.ma.asarray(tr.data, float)), np.nan)
    st = _to_zne(st, inventory)
    fs = {tr.stats.sampling_rate for tr in st}
    if len(fs) != 1:
        raise ValueError(f"mixed sampling rates {sorted(fs)}: resample first")
    fs = fs.pop()
    t0 = max(tr.stats.starttime for tr in st)
    t1 = min(tr.stats.endtime for tr in st)
    st.trim(t0, t1)    # nearest sample: offsets within ± half a sample
    sensors = sorted({_sensor_id(tr) for tr in st})
    ref = ref or sensors[0]
    if ref not in sensors:
        raise ValueError(f"reference {ref} not in the stream")
    sensors = [ref] + [s for s in sensors if s != ref]
    offset = {s: 0.0 for s in sensors}
    for tr in st:
        dt = float(tr.stats.starttime - t0)
        if abs(dt) > 0.01 / fs:
            tr.data = _delay(np.asarray(tr.data, float), dt, fs)
            offset[_sensor_id(tr)] = max(offset[_sensor_id(tr)], dt, key=abs)
            log.info(f"{tr.id}: starts {dt:.4f} s after the common start; shifted")
        tr.stats.starttime = t0
    npts = min(tr.stats.npts for tr in st)
    data = {}
    for s in sensors:
        for c in components:
            sel = st.select(id=f"{s}.??{c}")
            if sel:
                data[(s, c)] = np.asarray(sel[0].data, float)[:npts]
    pol = {(s, c): 1 for s in sensors for c in components}
    azim, corr = _align(data, sensors, components, fs, band, align, pol)
    _polarities(data, sensors, components, fs, band, align, corr, pol)
    return dict(st=st, fs=fs, t0=t0, t1=t1, sensors=sensors, data=data, azim=azim,
                corr=corr, pol=pol, offset=offset)


def _align(data, sensors, components, fs, band, align, pol):
    """Orient every sensor's horizontals to the reference's (in place)."""
    azim = {s: 0.0 for s in sensors}
    corr = {s: np.nan for s in sensors}
    if align and (sensors[0], "N") in data and (sensors[0], "E") in data:
        for s in sensors[1:]:
            if (s, "N") not in data or (s, "E") not in data:
                continue
            nr, er, ni, ei = data[(sensors[0], "N")], data[(sensors[0], "E")], data[(s, "N")], data[(s, "E")]
            a1, c1 = orientation(nr, er, ni, ei, fs, band)
            a2, c2 = orientation(nr, er, ni, -ei, fs, band)
            if c2 > c1 + 0.1:     # one horizontal reversed (left-handed set)
                ei, (a1, c1) = -ei, (a2, c2)
                pol[(s, "E")] = -1
                log.warning(f"{s}: E (or 2) reversed against N: flipped")
            azim[s], corr[s] = a1, c1
            if abs(a1) > 90:
                log.warning(f"{s}: azimuth {a1:.1f}° against {sensors[0]}: installed backwards "
                            f"or both horizontals reversed (rotated by the azimuth)")
            data[(s, "N")], data[(s, "E")] = rotate_horizontals(ni, ei, a1)
    elif align and any(c in components for c in "NE"):
        log.warning(f"reference {sensors[0]} has no N and E: horizontals not oriented")
    return azim, corr


def _polarities(data, sensors, components, fs, band, align, corr, pol):
    """Flip reversed channels against the component reference (in place)."""
    for c in components:
        have = [s for s in sensors if (s, c) in data]
        for s in have[1:]:
            if c in "NE" and align and corr[s] == corr[s]:
                continue    # horizontals: sign handled by the orientation
            p = _polarity(data[(have[0], c)], data[(s, c)], fs, band)
            if p < 0:
                data[(s, c)] = -data[(s, c)]
                pol[(s, c)] = -pol[(s, c)]
                log.warning(f"{s} {c}: reversed polarity against {have[0]}: flipped")


def _noise_equalised(f, P, smooth, method):
    """Self-noise from cross-spectra smoothed over *smooth* octaves: per
    window, and from their mean.

    Sleeman's ratio cancels the ground motion at one frequency. Averaged over
    a band where the sensors' responses differ (another corner, a few ms of
    delay), part of it stays: up to 40 dB above the self-noise under the
    microseism. The channels are brought to the response of the first one
    before the average, and the noise back to their own after. With two sensors
    the response is known less well: between a 120 s and a 30 s sensor, 50 dB
    of ground motion above the noise, the noise at 20–100 s is still 9 dB too high;
    a delay of 50 ms adds 21 dB under a strong microseism.
    """
    r = relative_response(P.mean(0), 0)                    # (f, n), unsmoothed
    r = np.where(np.isfinite(r) & (np.abs(r) > 0), r, 1.0)
    Q = fsmooth(f, P / (np.conj(r)[:, :, None] * r[:, None, :]), smooth)
    back = np.abs(r) ** 2
    return selfnoise(Q, method, mask=False) * back, selfnoise(Q.mean(0), method) * back


def _estimate(x, fs, window, overlap, nperseg, smooth, method, band):
    """Per-window estimates for one component (sensor 0 = reference)."""
    f, P, _ = cross_spectra(x, fs, window, overlap, nperseg)
    P = P[np.all(np.isfinite(P.reshape(P.shape[0], -1)), 1)]
    if not len(P):
        return None
    n = P.shape[-1]
    m = method if n >= 3 else "coherence"
    mr = method if n >= 3 else "sleeman"
    if smooth:
        noise = _noise_equalised(f, P, smooth, m)
        P = fsmooth(f, P, smooth)
    else:
        P = fsmooth(f, P, smooth)
        noise = selfnoise(P, m, mask=False), selfnoise(P.mean(0), m)
    coh = coherence(P)
    cohm = np.array([np.nanmedian(np.nanmean(np.delete(coh[..., i, :], i, -1), -1), 0)
                     for i in range(n)])
    return dict(f=f, psd=np.real(np.diagonal(P, axis1=-2, axis2=-1)),
                noise=noise[0], noise_mean=noise[1],
                coh=cohm, rr=relative_response(P, 0, mr),
                gain=relative_gain(f, P, 0, band, mr), nwin=len(P))


def _sensor_response(st, inventory, sid, c, t0, f):
    """|H|² (acceleration) of a sensor's component, or None."""
    tr = st.select(id=f"{sid}.??{c}")
    if inventory is None or not tr:
        return None
    ids = [tr[0].id]
    if c in "NE":   # original channel code 1/2 (renamed to N/E)
        ids.append(tr[0].id[:-1] + ("1" if c == "N" else "2"))
    for tid in ids:
        hr = _response(inventory, tid, t0, f)
        if hr is not None:
            r = np.abs(hr) ** 2
            r[f == 0] = np.nan
            return r
    return None


def _assemble(res, f, st, inventory, sensors, components, quantiles, prep, attrs):
    import xarray as xr
    q = np.asarray(quantiles)
    ns, nc = len(sensors), len(components)
    shape = (ns, nc, f.size)
    v = {k: np.full(shape + (q.size,), np.nan) for k in ("psd", "selfnoise")}
    v.update({k: np.full(shape, np.nan)
              for k in ("selfnoise_mean", "coherence", "rel_real", "rel_imag")})
    gc = np.full((ns, nc, 3), np.nan)
    gp = np.full((ns, nc, 3), np.nan)
    have_resp = np.zeros((ns, nc), bool)
    rel_ref = []
    t0 = st[0].stats.starttime
    for ci, c in enumerate(components):
        r = res.get(c)
        rel_ref.append(r["sensors"][0] if r else "")
        if r is None:
            continue
        for k, s in enumerate(r["sensors"]):
            si = sensors.index(s)
            hr = _sensor_response(st, inventory, s, c, t0, f)
            resp = np.ones(f.size) if hr is None else hr
            have_resp[si, ci] = hr is not None
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                v["psd"][si, ci] = np.nanquantile(r["psd"][:, :, k], q, 0).T / resp[:, None]
                # quantiles of the raw estimates, then non-physical values masked
                sq = np.nanquantile(r["noise"][:, :, k], q, 0).T
                sq[~(sq > 0)] = np.nan
                v["selfnoise"][si, ci] = sq / resp[:, None]
                v["selfnoise_mean"][si, ci] = r["noise_mean"][:, k] / resp
                v["coherence"][si, ci] = r["coh"][k]
                rel = r["rr"][:, :, k]
                v["rel_real"][si, ci] = np.nanmedian(rel.real, 0)
                v["rel_imag"][si, ci] = np.nanmedian(rel.imag, 0)
                gc[si, ci] = np.nanquantile(r["gain"]["coherent"][:, k], [0.5, 0.025, 0.975])
                gp[si, ci] = np.nanquantile(r["gain"]["psd"][:, k], [0.5, 0.025, 0.975])
    if inventory is not None and have_resp.any() and not have_resp[
            [sensors.index(s) for c in res for s in res[c]["sensors"]]].all():
        log.warning("responses missing for some channels: their PSDs stay in counts")
    dims = ("sensor", "component", "frequency")
    data_vars = {k: (dims + ("quantile",) if x.ndim == 4 else dims, x) for k, x in v.items()}
    rc = v["rel_real"] + 1j * v["rel_imag"]
    data_vars.update({
        "rel_amp": (dims, np.abs(rc)),
        "rel_phase": (dims, np.degrees(np.angle(rc))),
        "gain_coherent": (("sensor", "component", "stat"), gc),
        "gain_psd": (("sensor", "component", "stat"), gp),
        "azimuth": (("sensor",), np.array([prep["azim"][s] for s in sensors])),
        "azimuth_corr": (("sensor",), np.array([prep["corr"][s] for s in sensors])),
        "polarity": (("sensor", "component"),
                     np.array([[prep["pol"][(s, c)] for c in components] for s in sensors])),
        "start_offset": (("sensor",), np.array([prep["offset"][s] for s in sensors])),
        "has_response": (("sensor", "component"), have_resp),
        "rel_reference": (("component",), np.array(rel_ref, dtype=object))})
    attrs["units"] = "(m/s^2)^2/Hz" if have_resp.all() else "counts^2/Hz (or mixed)"
    ds = xr.Dataset(data_vars,
                    coords={"sensor": sensors, "component": list(components), "frequency": f,
                            "quantile": q, "stat": ["median", "p2.5", "p97.5"]},
                    attrs=attrs)
    with np.errstate(divide="ignore", invalid="ignore"):
        for k in ("selfnoise", "selfnoise_mean", "psd"):
            ds[f"{k}_db"] = 10 * np.log10(ds[k])
    return ds


def fit_batch(ds, inventory=None, paz=None, component="Z", fmin=None, fmax=None,
              coh_min=0.9, free=("gain", "f0", "h", "delay"), norm_freq=None,
              corner_margin=0.5):
    """Fit the poles and zeros of every sensor of a :func:`huddle` result.

    For sensor *i*, the measured response is its relative response times the
    reference's nominal response; it is divided by sensor *i*'s own nominal
    response and multiplied by the shape of its nominal poles and zeros, so
    the fit gives each sensor's deviation from its own nominal model (gain
    1, delay 0 when the metadata are right).  Sensors of different models
    are fitted on their own poles and zeros.

    :param inventory: responses of the sensors (``NET.STA.LOC`` + component
        channel): nominal full responses and the first pole-zero stage.
    :param paz: without *inventory*: ``(zeros, poles)`` common to all
        sensors, or a dict sensor → ``(zeros, poles)``; the nominal response
        is then the pole-zero shape itself.
    :param coh_min: frequencies with a lower coherence are left out; weights
        coherence / (1 - coherence).
    :param norm_freq: frequency (Hz) where ``gain`` is read; default: the
        geometric centre of the fitted band (a gain read outside the band
        trades off with the corner).
    :param corner_margin: the long-period corner is fitted only if it lies
        above *corner_margin* × the lowest fitted frequency; otherwise f0 and
        h stay nominal (``corner_fitted`` False): the data do not constrain
        them.
    :returns: (fits DataFrame, one row per sensor; ``(summary, flagged)`` from
        :func:`batch_stats`, or None).
    """
    import pandas as pd
    f = ds.frequency.values
    fpos = np.where(f > 0, f, np.nan)
    sel = np.isfinite(fpos)
    if fmin:
        sel &= f >= fmin
    if fmax:
        sel &= f <= fmax
    t0 = ds.attrs.get("starttime")

    def nominal(s):
        if inventory is not None:
            from obspy import UTCDateTime
            ch = _channel_for(inventory, s, component, UTCDateTime(t0) if t0 else None)
            if ch is None:
                return None
            resp = ch.response
            pz = resp.get_paz()
            full = resp.get_evalresp_response_for_frequencies(np.nan_to_num(fpos, nan=1e-6),
                                                              output="VEL")
            return list(pz.zeros), list(pz.poles), full
        zp = paz.get(s) if isinstance(paz, dict) else paz
        if zp is None:
            return None
        return list(zp[0]), list(zp[1]), paz_response(np.nan_to_num(fpos, nan=1e-6), zp[0],
                                                       zp[1], 1.0, 1.0)

    ref = str(ds.rel_reference.sel(component=component).item())
    nref = nominal(ref)
    if nref is None:
        raise ValueError(f"no nominal response for the reference {ref}")
    rows = {}
    for s in ds.sensor.values:
        s = str(s)
        nom = nominal(s)
        r = ds.sel(sensor=s, component=component)
        if nom is None or not np.isfinite(r.rel_amp.values).any():
            continue
        zeros, poles, full = nom
        rel = r.rel_real.values + 1j * r.rel_imag.values
        coh = r.coherence.values
        ok = sel & np.isfinite(rel) & (coh >= coh_min)
        if ok.sum() < 3 * len(free):
            continue
        nf = norm_freq or float(np.sqrt(f[ok].min() * f[ok].max()))
        shape = paz_response(f[ok], zeros, poles, 1.0, nf)
        target = rel[ok] * nref[2][ok] / full[ok] * shape
        w = coh[ok] / np.maximum(1 - coh[ok], 1e-6)
        lp = _lp_pair(list(np.asarray(poles, complex)))
        f0n = abs(poles[lp[0]]) / (2 * np.pi) if lp else np.nan
        corner = bool(lp) and f0n >= corner_margin * f[ok].min()
        fr = [p for p in free if corner or p not in ("f0", "h")]
        sm = float(ds.attrs.get("smooth_octave") or 0)
        neff = max(len(fr) + 1, np.log2(f[ok].max() / f[ok].min()) / sm) if sm else None
        fit = fit_paz(f[ok], target, zeros, poles, weights=w, norm_freq=nf, free=fr,
                      gain0=1.0, n_eff=neff)
        at_bound = any(p == "h" and (fit["h"] <= 1.01e-3 or fit["h"] >= 0.998) for p in fr)
        rows[s] = {**{p: fit[p] for p in ("gain", "f0", "h", "delay")},
                   "corner_fitted": corner, "at_bound": at_bound, "norm_freq": nf,
                   **{f"nominal_{p}": fit["nominal"][p] for p in ("f0", "h")},
                   **{f"ci99_{p}": fit["ci99"].get(p, np.nan) for p in free},
                   "rms": fit["rms"], "n_freq": int(ok.sum())}
    table = pd.DataFrame(rows).T
    if not len(table):
        return table, None
    params = [p for p in ("gain", "f0", "h") if p in free]
    # the reference is gain 1, delay 0 by construction: not part of the statistics
    others = table.drop(index=ref, errors="ignore")
    fitted = others[others["corner_fitted"].astype(bool) & ~others["at_bound"].astype(bool)]
    stats = batch_stats(others, ["gain"])
    if len(fitted) and any(p in params for p in ("f0", "h")):
        stats = (stats[0].combine_first(batch_stats(fitted, [p for p in params
                                                             if p != "gain"])[0]), stats[1])
    return table, stats


def _channel_for(inventory, sid, comp, t=None):
    """Channel of *inventory* for sensor ``NET.STA.LOC`` and component Z/N/E (1/2)."""
    net, sta, loc = sid.split(".")
    codes = {"Z": "Z", "N": "N1", "E": "E2"}.get(comp, comp)
    for c in codes:
        sub = inventory.select(network=net, station=sta, location=loc, channel=f"??{c}",
                               time=t)
        for n in sub:
            for s in n:
                for ch in s:
                    return ch
    return None
