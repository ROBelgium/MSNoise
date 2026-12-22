"""Time-series analysis of angles: directions (period 360°) and axes (180°).

Azimuths, polarisation, sensor orientation, H/V directions: the mean of 359°
and 1° is 0°, not 180°, and a wrap is not a step. These functions work on unit
vectors (phasors) e^{i·k·θ}, k = 360/*period*: axes (180°) are doubled, then
halved (Mardia & Jupp 2000; Fisher 1993). Angles in degrees; the convention
(compass azimuth or any other) is the caller's, except in the plots. Optional
*weights* (rectilinearity, coherence, power): weighted phasor means.

Statistics follow :mod:`msnoise.core.tsa`: aggregate first (``freq``), correct
for the lag-1 autocorrelation where possible, read p-values as indications.
"""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd

from .tsa import (_DAY_LEVEL, _CONTIGUOUS, _ar1_from_diff, _demean_segments, _inflation,
                  _lrv_prewhitened, _r1, _r1_adj,
                  _run_breaks, _segment,
                  as_series, groups)

__all__ = ["phasor", "angle", "wrap", "local_index", "circ_stats", "rayleigh", "debias_R",
           "circ_resample", "circ_rolling", "unwrap", "circ_tf", "circ_cycle_tf", "circ_cycle_table", "circ_day_hour_matrix",
           "watson_williams", "circ_group_test", "circ_compare_periods", "circ_trend",
           "circ_change_points", "circ_lin_corr", "circ_circ_corr", "circ_lagged_corr",
           "circ_periodogram"]


# basics

def _k(period):
    period = float(period)
    k = 360.0 / period if period > 0 else np.nan
    if not (k >= 1 and abs(k - round(k)) < 1e-9):
        raise ValueError(f"period must divide 360 (360: directions, 180: axes), not {period}")
    return float(round(k))


def _units(theta, period):
    """e^{i k θ} (k-space unit vectors) of angles *theta* in degrees."""
    return np.exp(1j * np.deg2rad(np.asarray(theta, float) * _k(period)))


def angle(z, period=360.0):
    """Angle in [0, *period*) of phasor(s) *z* (inverse of :func:`phasor`)."""
    a = np.asarray(np.rad2deg(np.angle(z)) / _k(period) % period)
    a = np.where(np.isclose(a, period, rtol=0, atol=1e-9 * period), 0.0, a)
    return a if a.ndim else float(a)


def wrap(d, period=360.0):
    """Signed angle difference in [−*period*/2, *period*/2)."""
    return (np.asarray(d, float) + period / 2) % period - period / 2


def _ser(obj):
    """As :func:`~msnoise.core.tsa.as_series`, keeping repeated times.

    The autumn hour after :func:`local_index`.
    """
    if not isinstance(obj, pd.Series):
        return as_series(obj)
    s = obj.copy()
    s.index = pd.DatetimeIndex(s.index)
    if s.index.tz is not None:
        s.index = s.index.tz_convert("UTC").tz_localize(None)
    return s.sort_index(kind="stable").astype(float)


def _weights(s, weights):
    if weights is None:
        return pd.Series(np.where(s.notna(), 1.0, np.nan), index=s.index)
    w = _ser(weights)
    if not w.index.equals(s.index):
        w = w[~w.index.duplicated()].reindex(s.index)
        ok = (w.notna() | s.isna()).mean() if len(s) else 1.0
        if ok < 0.9:
            warnings.warn(f"weights: only {ok:.0%} of the angles have a weight at their "
                          "time (local time vs UTC?)", stacklevel=3)
    if (w < 0).any():
        raise ValueError("weights must be ≥ 0")
    return w.where(s.notna())


def phasor(s, period=360.0, weights=None) -> pd.Series:
    """Complex Series w·e^{i k θ} of the angles *s* (degrees); NaN kept."""
    s = _ser(s)
    w = _weights(s, weights)
    return pd.Series(w.values * _units(s.values, period), index=s.index, name=s.name)


def local_index(s, time_zone="UTC"):
    """*s* with its naive-UTC index converted to local time *time_zone*.

    Values untouched (for angles: :func:`msnoise.core.tsa.to_local` averages
    linearly).
    """
    out = s.copy()
    if time_zone not in (None, "UTC"):
        out.index = (pd.DatetimeIndex(out.index).tz_localize("UTC")
                     .tz_convert(time_zone).tz_localize(None))
    return out


def _a1inv(R):
    """Concentration κ of a von Mises distribution with mean resultant length R.

    Fisher 1993, approximation.
    """
    R = float(R)
    if R < 0.53:
        return 2 * R + R ** 3 + 5 * R ** 5 / 6
    if R < 0.85:
        return -0.4 + 1.39 * R + 0.43 / (1 - R)
    d = R ** 3 - 4 * R ** 2 + 3 * R
    return 1 / d if R < 1 and d > 0 else np.inf


def debias_R(R, n_eff):
    """R with its small-sample bias removed from R².

    √max(0, (n R² − 1)/(n − 1)) ((n R² − 1)/(n − 1) is unbiased for ρ², the
    square of the population R; its clipped square root is not exactly unbiased
    for ρ; 0 for n ≤ 1). R of n random directions is about 1/√n, not 0.
    """
    R, n = np.asarray(R, float), np.asarray(n_eff, float)
    with np.errstate(invalid="ignore", divide="ignore"):
        v = np.where(n > 1, (n * R ** 2 - 1) / (n - 1), 0.0)
    out = np.sqrt(np.clip(v, 0, 1))
    return np.where(np.isfinite(R), out, np.nan)


def rayleigh(n, R):
    """p of the Rayleigh test of uniformity (no preferred direction).

    For *n* independent angles with mean resultant length *R* (Zar 2010
    approximation).
    """
    if n < 2:
        return np.nan
    Rn = n * R
    p = np.exp(np.sqrt(1 + 4 * n + 4 * (n ** 2 - Rn ** 2)) - (1 + 2 * n))
    return float(min(max(p, 0.0), 1.0))


def circ_stats(theta, period=360.0, weights=None) -> dict:
    """Circular summary statistics of the angles.

    Mean direction, mean resultant length R (0: uniform … 1: all equal),
    circular standard deviation √(−2 ln R)/k in degrees (unbounded as R → 0),
    κ, and the Rayleigh p (with the effective number of weights; assumes
    independence; conservative for few, very unequal weights).

    The mean direction is NaN when R < 1e-8 (no direction: e.g. 0° and 180°).
    For axial data (*period* 180) κ is that of the doubled angles. κ is the
    maximum-likelihood value without the small-sample correction of Fisher
    (1993, eq. 4.41): biased high for n < 15.
    """
    th = np.asarray(theta, float)
    w = np.ones_like(th) if weights is None else np.asarray(weights, float)
    m = np.isfinite(th) & np.isfinite(w)
    th, w = th[m], w[m]
    if (w < 0).any():
        raise ValueError("weights must be ≥ 0")
    n = len(th)
    if n == 0 or w.sum() <= 0:
        return {"mean": np.nan, "R": np.nan, "std": np.nan, "kappa": np.nan, "n": n,
                "n_eff": 0.0, "p_rayleigh": np.nan}
    z = np.sum(w * _units(th, period)) / w.sum()
    R = float(abs(z))
    n_eff = float(w.sum() ** 2 / (w ** 2).sum())
    R = 1.0 if R > 1 - 1e-12 else R                    # rounding of identical angles
    std = abs(float(np.rad2deg(np.sqrt(max(-2 * np.log(R), 0.0))) / _k(period))) \
        if R > 0 else np.inf
    return {"mean": angle(z, period) if R >= 1e-8 else np.nan, "R": R, "std": std, "kappa": _a1inv(R), "n": n,
            "n_eff": n_eff, "p_rayleigh": rayleigh(n_eff, R)}


# resampling, cycles

def circ_resample(s, freq="1D", period=360.0, weights=None, min_count=1) -> pd.DataFrame:
    """Weighted phasor mean of *s* per *freq* bin.

    ``mean`` (degrees), ``R`` (mean resultant length of the bin), ``n``
    (samples), ``w`` (sum of weights), ``n_eff`` (effective number of weighted
    samples, for :func:`debias_R`). Bins with fewer than *min_count* samples:
    NaN.
    """
    s = _ser(s)
    w = _weights(s, weights)
    z = pd.Series(w.values * _units(s.values, period), index=s.index)
    zs = z.resample(freq).sum(min_count=1)
    ws = w.resample(freq).sum(min_count=1)
    w2 = (w ** 2).resample(freq).sum(min_count=1)
    n = w.resample(freq).count()                       # angles with a weight
    with np.errstate(invalid="ignore", divide="ignore"):
        out = pd.DataFrame({"mean": angle(zs.values, period),
                            "R": np.minimum(np.abs(zs.values) / ws.values, 1.0), "n": n.values,
                            "w": ws.values,
                            "n_eff": ws.values ** 2 / w2.values}, index=zs.index)
    out.loc[(out["n"] < min_count) | ~(out["w"] > 0), ["mean", "R"]] = np.nan
    return out


def circ_rolling(s, window, period=360.0, weights=None, min_count=1, center=True) -> pd.DataFrame:
    """Rolling weighted phasor mean of *s*: ``mean`` (degrees), ``R``, ``n``.

    *window*: a number of samples or a time span (``"15D"``, time windows are
    trailing as in pandas: *center* applies to sample windows only). Windows
    with fewer than *min_count* angles: NaN.
    """
    s = _ser(s)
    w = _weights(s, weights)
    z = w.values * _units(s.values, period)
    re = pd.Series(np.real(z), index=s.index)
    im = pd.Series(np.imag(z), index=s.index)
    kw = dict(min_periods=1)
    if not isinstance(window, str):
        kw["center"] = center
    n = w.rolling(window, **kw).count()                # angles with a weight
    zs = re.rolling(window, **kw).sum() + 1j * im.rolling(window, **kw).sum()
    ws = w.rolling(window, **kw).sum()
    with np.errstate(invalid="ignore", divide="ignore"):
        out = pd.DataFrame({"mean": angle(zs.values, period),
                            "R": np.minimum(np.abs(zs.values) / ws.values, 1.0),
                            "n": n.values}, index=s.index)
    out.loc[(out["n"] < min_count) | ~(ws.values > 0), ["mean", "R"]] = np.nan
    return out


def unwrap(s, period=360.0, start=None):
    """Phasor walker: the angles *s* as a continuous track (no wrap).

    The cumulative sum of the wrapped steps. *start*: value of the first angle
    (default: as given, in [0, *period*)). NaN are skipped (the step is taken
    over the gap). Take ``% period`` to go back.

    For display only, and valid only when the true steps between samples are
    well below *period*/2: a noise step beyond *period*/2 becomes a false
    ±*period* jump, so the track of a noisy series is a random walk. Warns
    when more than 2 % of the steps exceed *period*/4. For a rotation rate use
    :func:`circ_trend`, not a line fitted to this track."""
    s = _ser(s)
    v = s.dropna()
    if v.empty:
        return s.copy()
    steps = wrap(np.diff(v.values), period)
    if len(steps) and np.mean(np.abs(steps) > period / 4) > 0.02:
        warnings.warn(f"unwrap: {100 * np.mean(np.abs(steps) > period / 4):.0f} % of the "
                      f"steps exceed period/4: the track may contain false ±period jumps "
                      f"(use circ_trend for rates)", stacklevel=2)
    first = float(v.iloc[0] % period) if start is None else float(start)
    out = pd.Series(first + np.concatenate([[0.0], np.cumsum(steps)]), index=v.index,
                    name=s.name)
    return out.reindex(s.index) if s.index.is_unique else out


def circ_tf(df, freq="1D", period=360.0, weights=None, debias=False):
    """``(mean, R)`` per *freq* bin of a time × frequency table of angles.

    Time × frequency angles *df* (columns: frequencies) → ``(mean, R)``
    DataFrames per *freq* bin and column (*weights*: same shape or None;
    *debias*: R corrected for few samples, :func:`debias_R`).
    """
    means, Rs = {}, {}
    for c in df.columns:
        w = None if weights is None else weights[c]
        r = circ_resample(df[c], freq, period, w)
        means[c] = r["mean"]
        Rs[c] = pd.Series(debias_R(r["R"], r["n_eff"]), index=r.index) if debias else r["R"]
    return pd.DataFrame(means), pd.DataFrame(Rs)


def circ_cycle_tf(df, by="hour", period=360.0, weights=None, debias=False):
    """``(mean, R)`` of a time × frequency table of angles *df* per *by* group.

    Groups (rows) × frequencies (columns); convert to local time first.
    """
    means, Rs = {}, {}
    for c in df.columns:
        m, R = circ_cycle_table(df[c], by, None, period,
                                None if weights is None else weights[c], debias)
        means[c], Rs[c] = m["mean"], R["R"]
    return pd.DataFrame(means), pd.DataFrame(Rs)


def _grouped(s, keys, period, weights, debias=False):
    s = _ser(s)
    w = _weights(s, weights)
    z = w.values * _units(s.values, period)
    df = pd.DataFrame({"zr": z.real, "zi": z.imag, "w": w.values, "w2": w.values ** 2},
                      index=s.index)
    for name, g in keys.items():
        df[name] = groups(s.index, g).values
    df = df.dropna(subset=["w"])
    g = df.groupby(list(keys), observed=True)[["zr", "zi", "w", "w2"]].sum()
    zz = g["zr"].values + 1j * g["zi"].values
    ok = g["w"].values > 0
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = pd.Series(np.where(ok, angle(zz, period), np.nan), index=g.index)
        R = pd.Series(np.where(ok, np.abs(zz) / g["w"].values, np.nan), index=g.index)
        ne = pd.Series(np.where(ok, g["w"].values ** 2 / g["w2"].values, 0.0), index=g.index)
    if debias:
        R = pd.Series(debias_R(R.values, ne.values), index=g.index)
    return mean, R


def circ_cycle_table(s, rows="halfhour", cols="weekday", period=360.0, weights=None,
                     debias=False):
    """``(mean, R)`` tables of *rows* × *cols* groups (the circular clock plot).

    *cols* ``None``: one column; *debias*: R corrected for few samples
    (:func:`debias_R`). Convert to local time first with :func:`local_index`.
    """
    keys = {"r": rows} if cols is None else {"r": rows, "c": cols}
    mean, R = _grouped(s, keys, period, weights, debias)
    if cols is None:
        return mean.to_frame("mean"), R.to_frame("R")
    return mean.unstack("c"), R.unstack("c")


def circ_day_hour_matrix(s, freq="1h", period=360.0, weights=None, smooth=1, debias=False):
    """``(mean, R)``: days × time of day of *freq* bins (circular grid map).

    ``(mean, R)``: days (rows) × time of day in hours (columns) of *freq* bins
    (the circular grid map); *smooth*: phasors summed over that many days
    (centred), per time of day; *debias*: R corrected for few samples.
    """
    s = _ser(s)
    w = _weights(s, weights)
    z = pd.Series(w.values * _units(s.values, period), index=s.index)
    zs, ws = z.resample(freq).sum(min_count=1), w.resample(freq).sum(min_count=1)
    days = pd.DatetimeIndex(zs.index.normalize())
    tod = zs.index.hour + zs.index.minute / 60.0
    full = pd.date_range(days.min(), days.max(), freq="1D")
    tabs = []
    w2 = (w ** 2).resample(freq).sum(min_count=1)
    for v in (zs.values.real, zs.values.imag, ws.values, w2.values):
        m = pd.DataFrame({"v": v, "day": days, "t": tod}).pivot_table(
            index="day", columns="t", values="v", aggfunc="sum", dropna=False).reindex(full)
        if smooth and smooth > 1:
            m = m.rolling(int(smooth), center=True, min_periods=1).sum()
        tabs.append(m)
    zz = tabs[0].values + 1j * tabs[1].values
    with np.errstate(invalid="ignore", divide="ignore"):
        R = np.abs(zz) / tabs[2].values
    mean = pd.DataFrame(angle(zz, period), index=full, columns=tabs[0].columns)
    mean = mean.where(np.isfinite(R) & (tabs[2].values > 0))
    if debias:
        with np.errstate(invalid="ignore", divide="ignore"):
            R = debias_R(R, tabs[2].values ** 2 / tabs[3].values)
    return mean, pd.DataFrame(R, index=full, columns=tabs[0].columns).where(mean.notna())


# tests

#: smallest pooled concentration for which :func:`watson_williams` gives a p
WW_KAPPA_MIN = 2.0


def watson_williams(samples, period=360.0):
    """Watson–Williams F test of equal mean directions of the *samples*.

    *samples*: sequences of angles (Watson & Williams 1956). Assumes von Mises
    samples of equal concentration κ, and its F approximation holds only for
    concentrated samples (Mardia & Jupp 2000, §7.3). For dispersed samples it
    rejects far too often: on uniform data the between-group term grows like
    √n, and so does the correction 1 + 3/(8κ̂). *p* is NaN (with a warning)
    when the pooled κ̂ < 2 (the threshold of R's ``circular`` for two groups;
    used here for any number of groups).

    :returns: ``(F, p, kappa)``.
    """
    from scipy import stats
    u = [_units(np.asarray(x, float)[np.isfinite(x)], period) for x in samples]
    u = [x for x in u if len(x)]
    kg, N = len(u), sum(len(x) for x in u)
    if kg < 2 or N <= kg:
        raise ValueError("watson_williams: two groups and more samples than groups needed")
    Rj = sum(abs(x.sum()) for x in u)
    R = abs(np.concatenate(u).sum())
    # N − ΣR_j as Σ_j Σ_i 2 sin²((θ_i − θ̄_j)/2) (no cancellation when R ≈ 1)
    within = sum(float(np.sum(2 * np.sin(np.angle(x * np.conj(x.sum())) / 2) ** 2))
                 for x in u)
    rw = Rj / N
    kappa = _a1inv(rw)
    beta = 1 + 3 / (8 * kappa) if kappa > 0 else np.inf
    F = beta * (N - kg) * (Rj - R) / ((kg - 1) * within) if within > 0 else np.inf
    if not kappa >= WW_KAPPA_MIN:
        warnings.warn(f"watson_williams: κ = {kappa:.2f} < {WW_KAPPA_MIN:g}: the samples are "
                      "too dispersed for the test, p = NaN", stacklevel=3)
        return float(F), np.nan, float(kappa)
    return float(F), float(stats.f.sf(F, kg - 1, N - kg)), float(kappa)


def _bin_units(s, freq, period, weights):
    """Unit vectors (k-space) of the *freq* phasor means of *s*.

    Bins with data; *freq* None: the raw angles, *weights* not used.
    """
    if freq:
        r = circ_resample(s, freq, period, weights).dropna(subset=["mean"])
        return pd.Series(_units(r["mean"].values, period), index=r.index)
    s = _ser(s).dropna()
    return pd.Series(_units(s.values, period), index=s.index)


def _persistence(u, phi_max=0.95):
    """AR(1) φ of a unit-vector series (max over its cos and sin)."""
    if len(u) < 4:
        return 0.0
    return max(_ar1_from_diff(u.values.real, phi_max)[1], _ar1_from_diff(u.values.imag, phi_max)[1])


_BLOCK_OF = {"weekday": "W", "weekend": "W", "hour_of_week": "W",
             "month": "Y", "week": "Y", "doy": "Y",
             "hour": "D", "halfhour": "D", "daynight": "D"}


def _group_sums(v, G, q):
    """Per-row group sums of *v* (and of v²) for label matrix *G* ``(P, N)``."""
    P = G.shape[0]
    off = (G + q * np.arange(P)[:, None]).ravel()

    def gs(x):
        return (np.bincount(off, np.tile(x.real, P), P * q)
                + 1j * np.bincount(off, np.tile(x.imag, P), P * q)).reshape(P, q)
    n = np.bincount(off, minlength=P * q).reshape(P, q).astype(float)
    return gs(v), gs(v * v), n


def _sum_r(v, G, q):
    """Σ_j |Σ_{i∈j} v_i| for each row of *G*."""
    return np.abs(_group_sums(v, G, q)[0]).sum(axis=1)


def _fisher_yr(v, G, q):
    """Fisher's (1993, §5.3.5) heterogeneous-concentration statistic Y_r for each row of *G*.

    2 (Σ w_j − |Σ w_j ê_j|), w_j = 1/σ̂_j² with σ̂_j² the squared standard
    error of the mean direction of group j.
    """
    Z1, Z2, n = _group_sums(v, G, q)
    with np.errstate(invalid="ignore", divide="ignore"):
        R = np.abs(Z1) / n
        e = Z1 / np.abs(Z1)
        rho2 = np.real(Z2 / n * np.conj(e) ** 2)
        var = (1 - rho2) / (2 * n * R ** 2)
        w = np.minimum(np.where((n >= 2) & (var > 0), 1 / var, 0.0), 1e12)
    return 2 * (w.sum(1) - np.abs((w * np.nan_to_num(e)).sum(1)))


def _n_within_perms(g, blocks):
    """log of the number of distinct label arrangements within blocks."""
    from scipy.special import gammaln
    tot = 0.0
    for b in np.unique(blocks):
        cnt = np.bincount(g[blocks == b])
        tot += gammaln(cnt.sum() + 1) - gammaln(cnt + 1).sum()
    return tot


def circ_group_test(s, by="month", period=360.0, weights=None, freq="auto", n_perm=999,
                    seed=0):
    """Permutation test: are the directions of the *by* groups different?

    Are the directions of the *by* groups different? Permutation test on the
    mean direction of each run of consecutive *freq* bins in the same group
    (``freq="auto"``: daily for day-level groups, hourly otherwise), with the
    labels permuted among the runs of the same block only: the calendar week
    for ``weekday``, ``weekend``, ``hour_of_week``; the year for ``month``,
    ``week``, ``doy``; the day for ``hour``, ``halfhour``, ``daynight``. A run
    belongs to the block of its first bin.

    Statistic: Fisher's studentized Y_r (1993, §5.3.5) when every group has at
    least 10 runs (a test of the mean directions); otherwise the sum of the
    group resultant lengths ΣR_j, which also reacts to a difference in
    concentration alone (``statistic`` says which). Needs no concentration
    assumption and holds its size for uniform data and for autocorrelated
    series (conservative for persistent ones); replaces Watson–Williams,
    which is not valid for dispersed run directions.

    *p* is NaN with ``reason`` when no block holds two groups or when fewer
    than 20 distinct permutations exist.

    :returns: dict ``stat``, ``statistic``, ``p``, ``reason``, ``n_perm``,
        ``n`` (runs), ``n_groups``, ``n_blocks``, ``groups`` (DataFrame:
        ``mean``, ``R``, ``n``, ``p_rayleigh`` per group; the Rayleigh p of
        each group assumes independent runs).
    """
    if by not in _BLOCK_OF:
        raise ValueError(f"circ_group_test: no block for by={by!r}")
    if freq == "auto":
        freq = "1D" if by in _DAY_LEVEL else ("30min" if by == "halfhour" else "1h")
    u = _bin_units(s, freq, period, weights)
    lab = groups(u.index, by).values
    if by in _CONTIGUOUS and len(u) and u.index[-1] - u.index[0] < pd.Timedelta("730D"):
        warnings.warn(f"{by} groups from less than two years: a group effect cannot be "
                      "told apart from the evolution of the series", stacklevel=2)
    lab_s = pd.Series(lab).astype(str).values
    rid = np.concatenate([[0], np.cumsum(_run_breaks(u.index, lab_s))])
    zm = pd.Series(u.values).groupby(rid).mean()
    first = pd.Series(np.arange(len(rid))).groupby(rid).first().values
    keep = np.abs(zm.values) > 0
    um = pd.Series(zm.values[keep] / np.abs(zm.values[keep]), index=u.index[first[keep]])
    g = np.asarray(lab[first[keep]])
    counts = pd.Series(g).value_counts()
    ok = np.isin(g, counts.index[counts >= 2])
    um, g = um[ok], g[ok]
    names = list(pd.unique(g))
    if len(names) < 2:
        raise ValueError("circ_group_test: fewer than two groups with two runs")
    code = np.array([names.index(x) for x in g])
    blocks = um.index.to_period(_BLOCK_OF[by]).astype(str).values
    v, q = um.values, len(names)
    rows = {}
    for k in names:
        x = v[g == k]
        z = x.mean()
        rows[k] = {"mean": angle(z, period), "R": float(abs(z)), "n": len(x),
                   "p_rayleigh": rayleigh(len(x), abs(z))}
    nmin = int(min(r["n"] for r in rows.values()))
    statistic = "Y_r" if nmin >= 10 else "sum_R"
    fn = _fisher_yr if statistic == "Y_r" else _sum_r
    obs = float(fn(v, code[None, :], q)[0])
    n_blocks_mixed = sum(len(set(code[blocks == b])) >= 2 for b in np.unique(blocks))
    reason = None
    if n_blocks_mixed < 1:
        reason = "no block holds two groups: labels cannot be permuted"
    elif _n_within_perms(code, blocks) < np.log(20):
        reason = "fewer than 20 distinct permutations: too few runs for a permutation p"
    p = np.nan
    if reason is None:
        if _persistence(pd.Series(u.values)) > 0.5 and len(um) > 0.9 * len(u):
            warnings.warn("circ_group_test: persistent series: the permutation p is "
                          "conservative", stacklevel=2)
        rng = np.random.default_rng(seed)
        G = np.empty((n_perm, len(code)), int)
        for b in np.unique(blocks):
            idx = np.flatnonzero(blocks == b)
            G[:, idx] = code[idx][np.argsort(rng.random((n_perm, len(idx))), axis=1)]
        null = np.concatenate([fn(v, G[i:i + 200], q) for i in range(0, n_perm, 200)])
        p = float((1 + np.sum(null >= obs - 1e-9 * abs(obs))) / (n_perm + 1))
    return {"stat": obs, "statistic": statistic, "p": p, "reason": reason,
            "n_perm": n_perm, "n": len(v), "n_groups": q,
            "n_blocks": int(len(np.unique(blocks))),
            "groups": pd.DataFrame(rows).T}


def _se_mean_dir(u, f=1.0):
    """Standard error (radians, k-space) of the mean direction of unit vectors *u*.

    √((1 − R₂) / (2 n R²)) (Fisher 1993), with n divided by *f*.
    """
    n = len(u) / f
    z = u.mean()
    R = abs(z)
    if R == 0 or n <= 1:
        return np.inf
    R2 = np.mean(np.cos(2 * np.angle(u * np.conj(z))))
    return float(np.sqrt(max(1 - R2, 0.0) / (2 * n * R ** 2)))


def _block_idx(n, n_boot, block, rng):
    """Circular block bootstrap indices (Politis & Romano 1992).

    Blocks may wrap around the end, so every value is drawn equally often.
    """
    nb = int(np.ceil(n / block))
    starts = rng.integers(0, n, size=(n_boot, nb))
    idx = (starts[:, :, None] + np.arange(block)[None, None, :]) % n
    return idx.reshape(n_boot, -1)[:, :n]


def _auto_block(parts, n):
    """Block length for the circular block bootstrap.

    At least n^(1/3) and 2 (1 + r1)/(1 − r1) (twice the decorrelation length of
    an AR(1) series).
    """
    r1 = max(max(_r1(u.real), _r1(u.imag)) for u in parts)
    r = min(max(r1, 0.0), 0.95)
    b = int(np.ceil(max(n ** (1 / 3), 2 * (1 + r) / (1 - r) if r1 > 0 else 1)))
    return b, r1


def circ_compare_periods(s, a, b, period=360.0, weights=None, freq="1D", n_boot=2000,
                         block="auto", seed=0):
    """Mean direction of period *b* against period *a*, with a 95 % interval.

    Periods as ``(start, end)``, on *freq* phasor means: ``change`` (signed, in
    [−period/2, period/2)); the interval is the wider of a circular block
    bootstrap (blocks of at most n/3; skipped with a warning when the periods
    are too short) and the analytic standard error of the mean directions
    (Fisher 1993) with n reduced for the bias-corrected lag-1 autocorrelation.
    Also the mean resultant lengths, and *p* (two-sided, normal) of a zero
    change with the standard error read from the interval on the side of zero,
    so that p < 0.05 exactly when 0 is outside ``ci95``.

    A period without a preferred direction has no mean direction to compare:
    when the Rayleigh test of either period (n reduced for the lag-1
    autocorrelation) gives p ≥ 0.05, ``change``, ``ci95`` and ``p`` are NaN
    and ``reason`` says why (``mean_a``, ``mean_b``, ``R_a``, ``R_b`` are
    still given).
    """
    from scipy import stats
    u = _bin_units(s, freq, period, weights)
    ua, ub = u.loc[a[0]:a[1]].values, u.loc[b[0]:b[1]].values
    if len(ua) < 2 or len(ub) < 2:
        raise ValueError("circ_compare_periods: fewer than two values in a period")
    za, zb = ua.mean(), ub.mean()
    ma, mb = angle(za, period), angle(zb, period)
    out = {"mean_a": ma, "mean_b": mb, "R_a": float(abs(za)), "R_b": float(abs(zb)),
           "n_a": len(ua), "n_b": len(ub)}
    reason = None
    for name, x, z in (("a", ua, za), ("b", ub, zb)):
        f_x = _inflation(max(_r1_adj(x.real), _r1_adj(x.imag)))
        out[f"p_rayleigh_{name}"] = pr = rayleigh(len(x) / f_x, abs(z))
        if reason is None and not pr < 0.05:
            reason = (f"period {name} has no detectable mean direction (Rayleigh p = "
                      f"{pr:.2g}, n_eff = {len(x) / f_x:.0f})")
    if reason is not None:
        out.update(change=np.nan, ci95=(np.nan, np.nan), p=np.nan, reason=reason,
                   r1=np.nan, block=None)
        return out
    change = float(wrap(mb - ma, period))
    n = min(len(ua), len(ub))
    if block == "auto":
        block, r1 = _auto_block([ua, ub], n)
    else:
        r1 = max(_r1(ua.real), _r1(ua.imag), _r1(ub.real), _r1(ub.imag))
    # analytic: standard error of each mean direction (Fisher 1993), n / f
    se = np.sqrt(sum(_se_mean_dir(x, _inflation(max(_r1_adj(x.real), _r1_adj(x.imag))))
                     ** 2 for x in (ua, ub)))
    half = 1.96 * np.rad2deg(se) / _k(period)
    lo, hi = change - half, change + half
    cap = n // 3
    if cap < 1 or block > cap:
        warnings.warn(f"circ_compare_periods: blocks of {block} values needed, at most {cap} "
                      "fit: analytic interval only", stacklevel=2)
    else:
        rng = np.random.default_rng(seed)
        ba = ua[_block_idx(len(ua), n_boot, block, rng)].mean(axis=1)
        bb = ub[_block_idx(len(ub), n_boot, block, rng)].mean(axis=1)
        dev = wrap(wrap(angle(bb, period) - angle(ba, period), period) - change, period)
        blo, bhi = change + np.percentile(dev, [2.5, 97.5])
        lo, hi = min(lo, blo), max(hi, bhi)
    # standard error from the interval, on the side of zero (it may be asymmetric)
    half0 = (change - lo) if change >= 0 else (hi - change)
    p = float(2 * stats.norm.sf(abs(change) / (half0 / 1.96))) if half0 > 0 else 0.0
    out.update(change=change, ci95=(float(lo), float(hi)), p=p, reason=None,
               r1=float(r1), block=block)
    return out


# rotation rate, breaks

def _grid(u, step):
    t = ((u.index - u.index[0]) / step).values
    k = np.rint(t).astype(np.int64)
    if not np.allclose(k, t, rtol=0, atol=1e-6):
        raise ValueError("irregular times: use freq= to bin them")
    return k


def _best_rate(k, u, max_w=None):
    """ω (rad per step, k-space) maximising |Σ u e^{−iωk}|: FFT grid, refined."""
    from scipy.optimize import minimize_scalar
    M = 1 << int(np.ceil(np.log2(16 * (k.max() + 1))))
    g = np.zeros(M, complex)
    np.add.at(g, k, u)
    F = np.abs(np.fft.fft(g))
    w = 2 * np.pi * np.fft.fftfreq(M)
    if max_w is not None:
        F = np.where(np.abs(w) <= max_w, F, -1)
    j = int(np.argmax(F))
    d = 2 * np.pi / M

    def cost(om):
        return -abs(np.sum(u * np.exp(-1j * om * k)))
    lo, hi = w[j] - d, w[j] + d
    if max_w is not None:
        lo, hi = max(lo, -max_w), min(hi, max_w)
    res = minimize_scalar(cost, bounds=(lo, hi), method="bounded",
                          options={"xatol": d * 1e-4})
    return float(res.x)


def circ_trend(s, period=360.0, weights=None, freq="1D", max_rate=None, n_boot=500,
               block="auto", seed=0):
    """Steady rotation θ(t) = θ0 + rate·t (mod *period*) of the angles.

    Fitted on the *freq* phasor means by maximising the resultant length of the
    rotated phasors (least circular distance; a 16× oversampled FFT grid then a
    local refinement, any number of turns; *max_rate*: largest absolute rate in
    degrees per day searched, default the Nyquist rate of *freq*). 95 %
    interval: the wider of a circular block bootstrap (capped at n/3 values per
    block) and the linearised standard error of the rate (n reduced for the
    lag-1 autocorrelation).

    :returns: dict ``rate_per_day``, ``ci95``, ``start`` (θ0, first bin), ``R``
        (detrended phasors), ``R0`` (no rotation), ``n``, ``block``.
    """
    kk = _k(period)
    u = _bin_units(s, freq, period, weights)
    if len(u) < 4:
        raise ValueError("circ_trend: fewer than four values")
    try:
        step = pd.Timedelta(freq) if freq else u.index.to_series().diff().median()
    except ValueError:
        raise ValueError(f"circ_trend: freq must be a fixed duration ('1D', '6h'), not {freq!r}")
    k = _grid(u, step)
    per_day = pd.Timedelta("1D") / step                       # steps per day
    max_w = None if max_rate is None else np.deg2rad(max_rate * kk) / per_day
    uv = u.values
    om = _best_rate(k, uv, max_w)
    zr = np.sum(uv * np.exp(-1j * om * k))
    to_rate = lambda o: float(np.rad2deg(o) / kk * per_day)   # noqa: E731
    rate = to_rate(om)
    n = len(uv)
    if block == "auto":                       # persistence of the detrended phasors
        block, _ = _auto_block([uv * np.exp(-1j * om * k)], n)
    # linearised SE: the estimating equation Σ t sin δ = 0, δ the residual angles
    res = uv * np.exp(-1j * om * k) * np.conj(zr / abs(zr)) if abs(zr) > 0 else uv
    dl = np.angle(res)
    tc = k - k.mean()
    f = _inflation(max(_r1_adj(res.real), _r1_adj(res.imag), _r1_adj(dl)))
    den = np.sum(np.cos(dl) * tc ** 2)
    half = 1.96 * abs(to_rate(np.sqrt(f * np.sum(tc ** 2 * np.sin(dl) ** 2)) / den)) \
        if den > 0 else np.nan
    lo, hi = rate - half, rate + half
    if block <= n // 3:
        rng = np.random.default_rng(seed)
        idx = _block_idx(n, n_boot, block, rng)
        rates = np.array([to_rate(_best_rate(k[i], uv[i], max_w)) for i in idx])
        blo, bhi = rate + np.percentile(rates - rate, [2.5, 97.5])
        lo, hi = (blo, bhi) if not np.isfinite(half) else (min(lo, blo), max(hi, bhi))
    else:
        warnings.warn("circ_trend: series short for its autocorrelation: linearised "
                      "interval only", stacklevel=2)
    return {"rate_per_day": rate, "ci95": (float(lo), float(hi)),
            "start": angle(zr, period), "R": float(abs(zr) / n),
            "R0": float(abs(uv.sum()) / n), "n": n, "block": block}


def circ_change_points(s, period=360.0, weights=None, freq="1D", min_size=7, penalty="bic"):
    """Changes of the mean direction.

    Changes of the mean of the unit vectors (cos kθ, sin kθ) of the *freq*
    phasor means, exact optimal partitioning (as
    :func:`msnoise.core.tsa.change_points`: a liberal first pass, then a
    penalty from the long-run variance of the residuals of the two components,
    summed). Seasonal swings of the direction are approximated by steps: breaks
    remain candidates.

    :returns: DataFrame of segments (``start``, ``end``, ``mean``, ``R``, ``n``).
    """
    u = _bin_units(s, freq, period, weights)
    if len(u) < 2 * min_size:
        raise ValueError("circ_change_points: series too short")
    Y = np.column_stack([u.values.real, u.values.imag])
    n = len(Y)
    if penalty == "bic":
        # as tsa.change_points: liberal pass, then the long-run variance of
        # the residuals of each component (Bartlett after AR(1) prewhitening)
        pen = sum(2 * s2 * _inflation(phi) * np.log(n)
                  for s2, phi in (_ar1_from_diff(Y[:, c]) for c in range(2)))
        bk = _segment(Y, pen, min_size)
        for _ in range(5):
            r = np.column_stack([_demean_segments(Y[:, c], bk) for c in range(2)])
            pen = 2.5 * sum(_lrv_prewhitened(r[:, c])[0] for c in range(2)) * np.log(n)
            new = list(_segment(Y, pen, min_size))
            if new == list(bk):
                break
            bk = new
    else:
        pen = float(penalty)
        bk = _segment(Y, pen, min_size)
    r = np.column_stack([_demean_segments(Y[:, c], bk) for c in range(2)])
    lrv = [_lrv_prewhitened(r[:, c]) for c in range(2)]
    n_eff0 = min(n * np.var(Y[:, c]) / max(_lrv_prewhitened(Y[:, c] - Y[:, c].mean())[0],
                                           1e-300) for c in range(2))
    if max(x[1] for x in lrv) >= 0.97:
        warnings.warn("circ_change_points: series close to a random walk: breaks are "
                      "unreliable", stacklevel=2)
    if n_eff0 < 15:
        warnings.warn(f"circ_change_points: about {n_eff0:.0f} independent values: treat "
                      f"breaks as candidates", stacklevel=2)
    edges = [0] + list(bk) + [len(Y)]
    rows = []
    for a, b in zip(edges[:-1], edges[1:]):
        z = u.values[a:b].mean()
        rows.append({"start": u.index[a], "end": u.index[b - 1], "mean": angle(z, period),
                     "R": float(abs(z)), "n": b - a})
    return pd.DataFrame(rows)


# relations

def _n_eff(n, r1a, r1b):
    rr = max(r1a * r1b, 0.0)
    f = (1 + rr) / (1 - rr) if rr < 1 else np.inf
    return float(min(max(n / f, 3.0), n))


def _lin_r2(c, s_, x):
    rxc, rxs, rcs = np.corrcoef(x, c)[0, 1], np.corrcoef(x, s_)[0, 1], np.corrcoef(c, s_)[0, 1]
    return (rxc ** 2 + rxs ** 2 - 2 * rxc * rxs * rcs) / (1 - rcs ** 2)


def circ_lin_corr(theta, x, period=360.0, weights=None, freq="1D") -> dict:
    """Circular–linear correlation of angles *theta* and values *x* (Mardia 1976), on *freq* bins.

    r in [0, 1], p from χ²(2) with an effective n for the lag-1
    autocorrelations (approximate).
    """
    from scipy import stats
    u = _bin_units(theta, freq, period, weights)
    xv = as_series(x).resample(freq).mean() if freq else as_series(x)
    df = pd.DataFrame({"u": u, "x": xv}).dropna()
    if len(df) < 5:
        raise ValueError("circ_lin_corr: fewer than five common values")
    uu = df["u"].values.astype(complex)
    c, s_, xx = uu.real, uu.imag, df["x"].values.astype(float)
    r2 = float(_lin_r2(c, s_, xx))
    ne = _n_eff(len(df), max(_r1(c), _r1(s_)), _r1(xx))
    return {"r": float(np.sqrt(max(r2, 0.0))), "p": float(stats.chi2.sf(ne * r2, 2)),
            "n": len(df), "n_eff": ne}


def _cc_r(a, b):
    """Jammalamadaka–SenGupta r of k-space unit vectors *a*, *b* and its statistic."""
    sa, sb = np.sin(np.angle(a * np.conj(a.mean()))), np.sin(np.angle(b * np.conj(b.mean())))
    den = np.sqrt((sa ** 2).sum() * (sb ** 2).sum())
    r = (sa * sb).sum() / den if den > 0 else np.nan
    l20, l02, l22 = (sa ** 2).mean(), (sb ** 2).mean(), (sa ** 2 * sb ** 2).mean()
    return r, (np.sqrt(l20 * l02 / l22) if l22 > 0 else np.nan)


def circ_circ_corr(a, b, period_a=360.0, period_b=None, weights_a=None, weights_b=None,
                   freq="1D") -> dict:
    """Circular–circular correlation of two angle series, on *freq* bins.

    Jammalamadaka & SenGupta (2001): r in [−1, 1], p (normal approximation)
    with an effective n for the lag-1 autocorrelations (approximate).
    """
    from scipy import stats
    period_b = period_a if period_b is None else period_b
    ua = _bin_units(a, freq, period_a, weights_a)
    ub = _bin_units(b, freq, period_b, weights_b)
    df = pd.DataFrame({"a": ua, "b": ub}).dropna()
    if len(df) < 5:
        raise ValueError("circ_circ_corr: fewer than five common values")
    A, B = df["a"].values.astype(complex), df["b"].values.astype(complex)
    r, q = _cc_r(A, B)
    ne = _n_eff(len(df), max(_r1(A.real), _r1(A.imag)), max(_r1(B.real), _r1(B.imag)))
    z = np.sqrt(ne) * q * r
    return {"r": float(r), "p": float(2 * stats.norm.sf(abs(z))), "n": len(df), "n_eff": ne}


def circ_lagged_corr(theta, x, max_lag="7D", freq="1h", period=360.0, period_x=None,
                     weights=None) -> pd.Series:
    """Correlation of the angles *theta* (t) with *x* (t − lag) for lags in ±*max_lag*.

    Circular–linear r (Mardia) when *period_x* is None, else circular–circular
    r of two angle series. Indexed by lag (Timedelta).
    """
    u = _bin_units(theta, freq, period, weights)
    grid = pd.date_range(u.index[0], u.index[-1], freq=freq)
    u = u.reindex(grid)
    if period_x is None:
        xv = as_series(x).resample(freq).mean()
    else:
        xv = _bin_units(x, freq, period_x, None)
    xv = xv.reindex(pd.date_range(min(grid[0], xv.index[0]), max(grid[-1], xv.index[-1]),
                                  freq=freq))
    step = pd.Timedelta(freq)
    L = int(pd.Timedelta(max_lag) / step)
    out = {}
    for lag in range(-L, L + 1):
        df = pd.DataFrame({"u": u, "x": xv.shift(lag).reindex(grid)}).dropna()
        if len(df) < 5:
            out[lag * step] = np.nan
            continue
        uu = df["u"].values.astype(complex)
        if period_x is None:
            out[lag * step] = float(np.sqrt(max(_lin_r2(uu.real, uu.imag,
                                                        df["x"].values.astype(float)), 0)))
        else:
            out[lag * step] = float(_cc_r(uu, df["x"].values.astype(complex))[0])
    return pd.Series(out, name="r")


def circ_periodogram(s, period=360.0, weights=None, **kw) -> pd.Series:
    """Lomb–Scargle periodogram of the unit vectors of *s*.

    The powers of cos kθ and sin kθ, weighted by their variances
    (:func:`msnoise.core.tsa.periodogram` for *kw*; weights are ignored). A
    rotating or alternating direction shows its period.
    """
    from .tsa import periodogram
    s = _ser(s).dropna()
    u = _units(s.values, period)
    c = pd.Series(u.real, index=s.index)
    sn = pd.Series(u.imag, index=s.index)
    # variances of the series periodogram() analyses (binned like it, if fine)
    binw = min(pd.Timedelta("1h"), pd.Timedelta(kw.get("min_period", "2h")) / 2)
    if len(s) > 1 and s.index.to_series().diff().median() < binw:
        vc, vs = c.resample(binw).mean().var(), sn.resample(binw).mean().var()
    else:
        vc, vs = c.var(), sn.var()
    pc = periodogram(c, **kw) if vc > 0 else None
    ps = periodogram(sn, **kw) if vs > 0 else None
    if pc is None and ps is None:
        raise ValueError("circ_periodogram: constant angles")
    if pc is None:
        return ps
    if ps is None:
        return pc
    return (pc * vc + ps * vs) / (vc + vs)
