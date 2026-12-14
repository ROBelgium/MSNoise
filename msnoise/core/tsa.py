"""Time-series analysis of single-station results (noise levels, RSAM, ratios, dv/v).

Pure pandas / NumPy / SciPy functions on one :class:`pandas.Series` with a
:class:`~pandas.DatetimeIndex` (naive UTC, or local time after :func:`to_local`).
Plots: :mod:`msnoise.plots.tsa`. Guide: :doc:`/tsa`.

Statistical tests on time series assume independent samples, which
consecutive windows are not: the functions that test work on **daily**
aggregates by default and say so (``freq``), and the trend test inflates its
variance for lag-1 autocorrelation. Read p-values as indications.
"""
from __future__ import annotations

from itertools import combinations

import numpy as np
import pandas as pd

WEEKDAYS = ["Monday", "Tuesday", "Wednesday", "Thursday", "Friday", "Saturday", "Sunday"]

#: periods (hours) marked on periodograms
KNOWN_PERIODS = {"7 d": 168.0, "1 d": 24.0, "12 h": 12.0, "M2": 12.4206, "O1": 25.8193,
                 "K1": 23.9345}


# conversion

def as_series(obj, column=None, name=None) -> pd.Series:
    """Series with a sorted naive DatetimeIndex from *obj*.

    *obj*: Series, DataFrame (*column*, default the first), xarray DataArray
    (1-D along ``times``; size-1 extra dimensions are dropped) or Dataset
    (*column* = variable). Timezone-aware indexes are converted to naive UTC.
    """
    try:
        import xarray as xr
    except ImportError:  # pragma: no cover
        xr = None
    if xr is not None and isinstance(obj, xr.Dataset):
        obj = obj[column or list(obj.data_vars)[0]]
        column = None
    if xr is not None and isinstance(obj, xr.DataArray):
        da = obj.squeeze(drop=True)
        if da.ndim != 1:
            raise ValueError(f"as_series: a 1-D DataArray is needed, got dims {da.dims}")
        s = da.to_series()
        s.name = name or da.name
        obj = s
    if isinstance(obj, pd.DataFrame):
        obj = obj[column if column is not None else obj.columns[0]]
    if not isinstance(obj, pd.Series):
        raise TypeError(f"as_series: Series, DataFrame or DataArray expected, not {type(obj)}")
    s = obj.copy()
    s.index = pd.DatetimeIndex(s.index)
    if s.index.tz is not None:
        s.index = s.index.tz_convert("UTC").tz_localize(None)
    s = s[~s.index.duplicated()].sort_index().astype(float)
    if name:
        s.name = name
    return s


def to_local(s, time_zone="UTC", freq="auto", agg="mean") -> pd.Series:
    """*s* (naive UTC) in local time *time_zone*, binned at *freq* with *agg*.

    ``freq="auto"``: the median sample spacing (a finer bin would leave every
    other bin empty). Daylight-saving changes: hours are wall-clock hours (one
    hour repeated or missing on those days).
    """
    s = as_series(s)
    step = s.index.to_series().diff().median() if len(s) > 1 else None
    if freq in (None, "", "auto"):
        freq = step if step is not None and step > pd.Timedelta(0) else "30min"
    elif step is not None and pd.Timedelta(pd.tseries.frequencies.to_offset(freq)) < step:
        freq = step
    out = s.dropna()
    if time_zone not in (None, "UTC"):
        out = out.tz_localize("UTC").tz_convert(time_zone).tz_localize(None)
        out = out[~out.index.duplicated()]
    return out.resample(freq).agg(agg)


def daily(s, agg="median", min_count=1) -> pd.Series:
    """Daily aggregate of *s* (days with fewer than *min_count* samples: NaN)."""
    s = as_series(s)
    g = s.resample("1D")
    out = g.agg(agg)
    if min_count > 1:
        out[g.count() < min_count] = np.nan
    return out


# grouping

def groups(index, by="hour", day_night=(7.0, 19.0)) -> pd.Series:
    """Group label of each timestamp of *index*.

    *by*: ``hour`` (0–23), ``halfhour`` (0, 0.5, … 23.5), ``weekday``
    (Monday…Sunday, ordered), ``weekend`` (weekday / weekend),
    ``hour_of_week`` (0–167, Monday 00 h = 0), ``month`` (1–12), ``week`` (ISO
    week, 1–53), ``doy`` (day of year), ``daynight`` (day / night with *day_night* = (start, end) hours).
    """
    idx = pd.DatetimeIndex(index)
    h = idx.hour + idx.minute / 60.0
    if by == "hour":
        v = idx.hour
    elif by == "halfhour":
        v = np.floor(h * 2) / 2
    elif by == "weekday":
        return pd.Series(pd.Categorical(idx.day_name(), categories=WEEKDAYS, ordered=True),
                         index=idx)
    elif by == "weekend":
        return pd.Series(pd.Categorical(np.where(idx.day_of_week >= 5, "weekend", "weekday"),
                                        categories=["weekday", "weekend"], ordered=True),
                         index=idx)
    elif by == "hour_of_week":
        v = idx.day_of_week * 24 + idx.hour
    elif by == "month":
        v = idx.month
    elif by == "week":
        v = np.asarray(idx.isocalendar().week, dtype=int)
    elif by == "doy":
        v = idx.day_of_year
    elif by == "daynight":
        a, b = day_night
        day = (h >= a) & (h < b) if a < b else (h >= a) | (h < b)
        return pd.Series(pd.Categorical(np.where(day, "day", "night"),
                                        categories=["day", "night"], ordered=True), index=idx)
    else:
        raise ValueError(f"groups: unknown by={by!r}")
    return pd.Series(np.asarray(v), index=idx)


def cycle_table(s, rows="halfhour", cols="weekday", agg="median") -> pd.DataFrame:
    """Pivot of *agg* of *s* by *rows* × *cols* (default: time of day × weekday,
    the clock plot); *cols* ``None``: one column."""
    s = as_series(s).dropna()
    df = pd.DataFrame({"v": s.values, "r": groups(s.index, rows).values}, index=s.index)
    if cols is None:
        return df.groupby("r", observed=True)["v"].agg(agg).to_frame(s.name or "value")
    df["c"] = groups(s.index, cols).values
    return df.groupby(["r", "c"], observed=True)["v"].agg(agg).unstack("c")


def day_hour_matrix(s) -> pd.DataFrame:
    """Days (rows, midnight timestamps) × time of day in hours (columns) of *s*
    (regular bins, e.g. after :func:`to_local`)."""
    s = as_series(s)
    df = pd.DataFrame({"v": s.values, "day": s.index.normalize(),
                       "t": s.index.hour + s.index.minute / 60.0})
    m = df.pivot_table(index="day", columns="t", values="v", aggfunc="mean", dropna=False)
    full = pd.date_range(m.index.min(), m.index.max(), freq="1D")
    return m.reindex(full)


# baseline, decomposition

def baseline_change(s, ref, by="hour_of_week", relative=True) -> pd.Series:
    """Change of *s* from its median in the reference period *ref* = (start, end),
    for the same *by* group (Lecocq et al. 2020: noise relative to the same hour
    of the week before the lockdown). *relative*: in %; else in units of *s*."""
    s = as_series(s)
    r = s.loc[ref[0]:ref[1]].dropna()
    if r.empty:
        raise ValueError(f"baseline_change: no data in the reference period {ref}")
    base = r.groupby(groups(r.index, by).values).median()
    b = pd.Series(groups(s.index, by).map(base).values, index=s.index).astype(float)
    out = (s - b) / b * 100 if relative else s - b
    out.name = f"{s.name or 'value'} change" + (" (%)" if relative else "")
    return out


def decompose(s, trend="7D", seasonal="hour_of_week", log=False, method="median"):
    """Trend + seasonal + residual of a regularly binned *s*.

    ``method="median"`` (robust, gaps allowed): trend = centred rolling median
    over *trend*; seasonal = median of the detrended values per *seasonal* group
    (``hour_of_week``: daily and weekly cycles together; ``hour``: daily only);
    residual = the rest. ``method="mstl"``: :class:`statsmodels.tsa.seasonal.MSTL`
    (Bandara et al. 2021) with daily and weekly periods, if statsmodels is
    installed (no gaps: they are interpolated). *log*: decompose log10(*s*)
    (multiplicative cycles, e.g. noise amplitudes).

    :returns: DataFrame ``observed``, ``trend``, ``seasonal``, ``resid``.
    """
    s = as_series(s)
    y = np.log10(s.where(s > 0)) if log else s
    if method == "mstl":
        from statsmodels.tsa.seasonal import MSTL
        step = y.index.to_series().diff().median()
        per = [int(pd.Timedelta("1D") / step), int(pd.Timedelta("7D") / step)]
        yi = y.interpolate(limit_direction="both")
        res = MSTL(yi, periods=per).fit()
        seas = res.seasonal.sum(axis=1) if res.seasonal.ndim > 1 else res.seasonal
        out = pd.DataFrame({"observed": y, "trend": res.trend, "seasonal": seas,
                            "resid": res.resid})
        out.loc[y.isna(), ["trend", "seasonal", "resid"]] = np.nan
        return out
    if method != "median":
        raise ValueError(f"decompose: method must be median or mstl, not {method!r}")
    step = y.index.to_series().diff().median()
    need = max(1, int(pd.Timedelta(trend) / step) // 4) if step and step > pd.Timedelta(0) else 1
    tr = y.rolling(trend, center=True, min_periods=need).median().where(y.notna())
    det = y - tr
    g = groups(det.index, seasonal)
    prof = det.groupby(g.values).median()
    prof = prof - prof.mean()
    seas = pd.Series(g.map(prof).values, index=y.index).astype(float)
    return pd.DataFrame({"observed": y, "trend": tr, "seasonal": seas,
                         "resid": y - tr - seas})


# tests

def group_test(s, by="weekday", freq=None, agg="median"):
    """Are the groups different? One-way ANOVA and Kruskal–Wallis, with effect sizes.

    *freq*: aggregate first (e.g. ``"1D"`` with ``by="weekday"``: one value per
    day, closer to independent samples). Returns a dict: ``n``, ``n_groups``,
    ``F``, ``p_anova``, ``eta2`` (share of the variance between groups),
    ``H``, ``p_kruskal``, ``epsilon2`` (rank effect size), ``medians``.
    """
    from scipy import stats
    s = as_series(s)
    if freq:
        s = s.resample(freq).agg(agg)
    s = s.dropna()
    g = groups(s.index, by)
    parts = {k: v.values for k, v in s.groupby(g.values, observed=True) if len(v) >= 2}
    if len(parts) < 2:
        raise ValueError("group_test: fewer than two groups with two samples")
    vals = list(parts.values())
    n = sum(len(v) for v in vals)
    F, pF = stats.f_oneway(*vals)
    H, pH = stats.kruskal(*vals)
    allv = np.concatenate(vals)
    ssb = sum(len(v) * (v.mean() - allv.mean()) ** 2 for v in vals)
    sst = ((allv - allv.mean()) ** 2).sum()
    return {"n": n, "n_groups": len(vals), "F": float(F), "p_anova": float(pF),
            "eta2": float(ssb / sst) if sst > 0 else np.nan,
            "H": float(H), "p_kruskal": float(pH),
            "epsilon2": float(H * (n + 1) / (n ** 2 - 1)),
            "medians": pd.Series({k: float(np.median(v)) for k, v in parts.items()})}


def pairwise(s, by="weekday", freq=None, agg="median") -> pd.DataFrame:
    """Mann–Whitney U of every pair of groups, Holm-corrected (Holm 1979)."""
    from scipy import stats
    s = as_series(s)
    if freq:
        s = s.resample(freq).agg(agg)
    s = s.dropna()
    g = groups(s.index, by)
    parts = {k: v.values for k, v in s.groupby(g.values, observed=True) if len(v) >= 2}
    rows = []
    for a, b in combinations(parts, 2):
        u, p = stats.mannwhitneyu(parts[a], parts[b], alternative="two-sided")
        rows.append({"a": a, "b": b, "median_a": np.median(parts[a]),
                     "median_b": np.median(parts[b]), "U": u, "p": p})
    df = pd.DataFrame(rows)
    if df.empty:
        return df
    order = np.argsort(df["p"].values)
    m = len(df)
    adj = np.empty(m)
    run = 0.0
    for rank, i in enumerate(order):
        run = max(run, (m - rank) * df["p"].values[i])
        adj[i] = min(1.0, run)
    df["p_holm"] = adj
    return df


def cliffs_delta(a, b) -> float:
    """Cliff's δ: P(a > b) − P(a < b), in [−1, 1] (Cliff 1993)."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    a, b = a[np.isfinite(a)], b[np.isfinite(b)]
    if not len(a) or not len(b):
        return np.nan
    gt = (a[:, None] > b[None, :]).sum()
    lt = (a[:, None] < b[None, :]).sum()
    return float((gt - lt) / (len(a) * len(b)))


def compare_periods(s, a, b, freq="1D", n_boot=2000, seed=0):
    """Period *b* against period *a* (each ``(start, end)``), on *freq* medians.

    Change of the median (``change``, and ``change_pct`` of the median of
    *a*) with a bootstrap 95 % interval (days resampled), Mann–Whitney p and
    Cliff's δ (positive: *b* higher).
    """
    from scipy import stats
    s = as_series(s)
    d = s.resample(freq).median().dropna() if freq else s.dropna()
    xa, xb = d.loc[a[0]:a[1]].values, d.loc[b[0]:b[1]].values
    if len(xa) < 2 or len(xb) < 2:
        raise ValueError("compare_periods: fewer than two values in a period")
    rng = np.random.default_rng(seed)
    ma, mb = np.median(xa), np.median(xb)
    boot = (np.median(rng.choice(xb, (n_boot, len(xb))), axis=1)
            - np.median(rng.choice(xa, (n_boot, len(xa))), axis=1))
    lo, hi = np.percentile(boot, [2.5, 97.5])
    _, p = stats.mannwhitneyu(xb, xa, alternative="two-sided")
    return {"median_a": float(ma), "median_b": float(mb), "change": float(mb - ma),
            "change_pct": float((mb - ma) / ma * 100) if ma else np.nan,
            "ci95": (float(lo), float(hi)), "p_mannwhitney": float(p),
            "cliffs_delta": cliffs_delta(xb, xa), "n_a": len(xa), "n_b": len(xb)}


def trend(s, freq="1D"):
    """Monotonic trend of the *freq* medians of *s*.

    Theil–Sen slope (per day) with its 95 % interval (Sen 1968), and the
    Mann–Kendall test (Mann 1945; Kendall 1975) with the variance inflated for
    lag-1 autocorrelation r1 by (1 + r1) / (1 − r1) (Hamed & Rao 1998,
    simplified). Returns a dict (``slope_per_day``, ``ci95``, ``tau``, ``z``,
    ``p``, ``r1``, ``n``).
    """
    from scipy import stats
    s = as_series(s)
    d = s.resample(freq).median().dropna() if freq else s.dropna()
    if len(d) < 4:
        raise ValueError("trend: fewer than four values")
    x = (d.index - d.index[0]) / pd.Timedelta("1D")
    y = d.values
    slope, icpt, lo, hi = stats.theilslopes(y, x)
    n = len(y)
    sgn = np.sign(y[None, :] - y[:, None])
    S = np.triu(sgn, 1).sum()
    _, t = np.unique(y, return_counts=True)
    var = (n * (n - 1) * (2 * n + 5) - (t * (t - 1) * (2 * t + 5)).sum()) / 18.0
    res = y - (icpt + slope * x)
    r1 = float(np.corrcoef(res[:-1], res[1:])[0, 1]) if n > 3 else 0.0
    if np.isfinite(r1) and r1 > 0:
        var *= (1 + r1) / (1 - r1) if r1 < 0.99 else 199.0
    z = (S - np.sign(S)) / np.sqrt(var) if var > 0 else 0.0
    p = 2 * stats.norm.sf(abs(z))
    tau = S / (n * (n - 1) / 2)
    return {"slope_per_day": float(slope), "intercept": float(icpt), "ci95": (float(lo), float(hi)),
            "tau": float(tau), "z": float(z), "p": float(p), "r1": r1, "n": n,
            "start": d.index[0]}


# breaks

def _pelt(y, pen, min_size):
    """PELT (Killick et al. 2012) for changes of the mean, L2 cost. Returns the
    indices where new segments start."""
    n = len(y)
    c1 = np.concatenate([[0], np.cumsum(y)])
    c2 = np.concatenate([[0], np.cumsum(y * y)])

    def cost(a, b):          # samples a..b-1
        m = b - a
        return c2[b] - c2[a] - (c1[b] - c1[a]) ** 2 / m

    F = np.full(n + 1, np.inf)
    F[0] = -pen
    last = np.zeros(n + 1, int)
    cands = [0]
    for t in range(min_size, n + 1):
        ok = [s for s in cands if t - s >= min_size]
        if not ok:
            continue
        vals = np.array([F[s] + cost(s, t) + pen for s in ok])
        k = int(np.argmin(vals))
        F[t], last[t] = vals[k], ok[k]
        cands = [s for s, v in zip(ok, vals) if v - pen <= F[t]] + \
                [s for s in cands if t - s < min_size] + [t]
    bk, t = [], n
    while t > 0:
        t = last[t]
        if t > 0:
            bk.append(t)
    return sorted(bk)


def change_points(s, freq="1D", log=False, penalty="bic", min_size=7, method="pelt",
                  deseason="weekday"):
    """Changes of the mean level of *s* (on *freq* medians).

    ``method="pelt"``: PELT with an L2 cost (Killick et al. 2012), NumPy only;
    ``method="ruptures"``: :class:`ruptures.Pelt` (Truong et al. 2020) if
    installed. *penalty*: ``"bic"`` = 2 σ² ln n with σ from the MAD of the first
    differences (robust to the steps themselves), or a number.
    *min_size*: shortest segment (in *freq* steps). *deseason*: remove the
    median profile of that group first (``"weekday"``: the weekly cycle of
    daily values, which would otherwise make weekends look like breaks;
    ``None``: keep it). Levels are those of the series without the profile.

    :returns: DataFrame of segments (``start``, ``end``, ``level``, ``n``);
        the breaks are the ``start`` of every segment but the first.
    """
    s = as_series(s)
    d = s.resample(freq).median() if freq else s
    d = d.dropna()
    if log:
        d = np.log10(d[d > 0])
    if deseason:
        g = groups(d.index, deseason).values
        prof = d.groupby(g, observed=True).median()
        prof = prof - prof.median()
        d = d - pd.Series(g, index=d.index).map(prof).astype(float).values
    y = d.values.astype(float)
    if len(y) < 2 * min_size:
        raise ValueError("change_points: series too short")
    sig = np.median(np.abs(np.diff(y) - np.median(np.diff(y)))) / 0.6745 / np.sqrt(2)
    sig = sig if sig > 0 else np.std(y) or 1.0
    pen = 2 * sig ** 2 * np.log(len(y)) if penalty == "bic" else float(penalty)
    if method == "ruptures":
        import ruptures as rpt
        bk = rpt.Pelt(model="l2", min_size=min_size).fit(y).predict(pen=pen)[:-1]
    elif method == "pelt":
        bk = _pelt(y, pen, min_size)
    else:
        raise ValueError(f"change_points: method must be pelt or ruptures, not {method!r}")
    edges = [0] + list(bk) + [len(y)]
    rows = []
    for a, b in zip(edges[:-1], edges[1:]):
        lev = float(np.mean(y[a:b]))
        rows.append({"start": d.index[a], "end": d.index[b - 1],
                     "level": 10 ** lev if log else lev, "n": b - a})
    return pd.DataFrame(rows)


# spectral

def periodogram(s, min_period="2h", max_period="30D", n=3000) -> pd.Series:
    """Lomb–Scargle periodogram of *s* (gaps allowed; Lomb 1976, Scargle 1982).

    :returns: normalised power indexed by period in hours (log-spaced).
    """
    from scipy.signal import lombscargle
    s = as_series(s).dropna()
    if len(s) < 10:
        raise ValueError("periodogram: fewer than ten samples")
    t = ((s.index - s.index[0]) / pd.Timedelta("1h")).values
    y = s.values - s.values.mean()
    p0 = pd.Timedelta(min_period) / pd.Timedelta("1h")
    p1 = pd.Timedelta(max_period) / pd.Timedelta("1h")
    periods = np.logspace(np.log10(p0), np.log10(p1), n)
    pw = lombscargle(t, y, 2 * np.pi / periods, normalize=True)
    return pd.Series(pw, index=pd.Index(periods, name="period_h"), name="power")


# relations between two series

def align(x, y, freq="1h", agg="mean") -> pd.DataFrame:
    """*x* and *y* on a common regular grid (``x``, ``y`` columns, NaN kept)."""
    x, y = as_series(x), as_series(y)
    return pd.DataFrame({"x": x.resample(freq).agg(agg), "y": y.resample(freq).agg(agg)})


def lagged_correlation(x, y, max_lag="7D", freq="1h") -> pd.Series:
    """Pearson r between *y*(t) and *x*(t − lag), for lags in ±*max_lag*.

    A peak at a positive lag: *y* follows *x* by that lag. Indexed by lag
    (Timedelta).
    """
    df = align(x, y, freq)
    step = pd.Timedelta(freq)
    k = int(pd.Timedelta(max_lag) / step)
    out = {}
    for L in range(-k, k + 1):
        a, b = df["x"].shift(L), df["y"]
        m = a.notna() & b.notna()
        out[L * step] = a[m].corr(b[m]) if m.sum() > 2 else np.nan
    return pd.Series(out, name="r")


def lag_regression(x, y, max_lag="7D", freq="1h"):
    """Best lag (largest |r|), then the least-squares fit y = a + b·x(t − lag).

    Returns a dict (``lag``, ``r``, ``slope``, ``intercept``, ``r2``, ``p``, ``n``)."""
    from scipy import stats
    lc = lagged_correlation(x, y, max_lag, freq)
    lag = lc.abs().idxmax()
    df = align(x, y, freq)
    a = df["x"].shift(int(lag / pd.Timedelta(freq)))
    m = a.notna() & df["y"].notna()
    fit = stats.linregress(a[m].values, df["y"][m].values)
    return {"lag": lag, "r": float(fit.rvalue), "slope": float(fit.slope),
            "intercept": float(fit.intercept), "r2": float(fit.rvalue ** 2),
            "p": float(fit.pvalue), "n": int(m.sum())}


def granger(x, y, max_lag=3, freq="1D", diff=True) -> pd.DataFrame:
    """Does *x* help predict *y*? Granger (1969) F-test for lags 1…*max_lag*.

    Compares an autoregression of *y* on its own *p* lags with one that adds *p*
    lags of *x* (ordinary least squares). The series should be stationary:
    *diff* tests the first differences (default). A small p is predictive
    information, not proof of physical causation (a common driver, e.g. a
    season, gives the same result).
    """
    from scipy import stats
    df = align(x, y, freq).dropna() if freq else pd.DataFrame({"x": x, "y": y}).dropna()
    if diff:
        df = df.diff().dropna()
    rows = []
    for p in range(1, max_lag + 1):
        Y = df["y"].values[p:]
        n = len(Y)
        if n <= 2 * p + 2:
            break
        lags_y = np.column_stack([df["y"].values[p - k:-k or None][:n] for k in range(1, p + 1)])
        lags_x = np.column_stack([df["x"].values[p - k:-k or None][:n] for k in range(1, p + 1)])
        one = np.ones((n, 1))
        Xr = np.hstack([one, lags_y])
        Xu = np.hstack([one, lags_y, lags_x])
        rss_r = np.sum((Y - Xr @ np.linalg.lstsq(Xr, Y, rcond=None)[0]) ** 2)
        rss_u = np.sum((Y - Xu @ np.linalg.lstsq(Xu, Y, rcond=None)[0]) ** 2)
        dfn, dfd = p, n - Xu.shape[1]
        F = ((rss_r - rss_u) / dfn) / (rss_u / dfd) if rss_u > 0 else np.inf
        rows.append({"lag": p, "F": float(F), "p": float(stats.f.sf(F, dfn, dfd)), "n": n})
    return pd.DataFrame(rows)


def hysteresis(x, y, by="week", freq="1D"):
    """Mean cycle of *x* and *y* per *by* group (``week`` or ``month``: annual,
    ``hour``: daily), its loop area (shoelace, in units of x·y; sign: + anticlockwise)
    and the lag of *y* behind *x* on that cycle (cross-correlation, in groups).

    :returns: ``(cycle DataFrame [x, y], area, lag)``.
    """
    df = align(x, y, freq).dropna()
    g = groups(df.index, by).values
    cyc = df.groupby(g).mean().sort_index()
    xs, ys = cyc["x"].values, cyc["y"].values
    area = 0.5 * float(np.sum(xs * np.roll(ys, -1) - np.roll(xs, -1) * ys))
    xa, ya = xs - xs.mean(), ys - ys.mean()
    n = len(xa)
    cc = [np.dot(xa, np.roll(ya, -k)) for k in range(n)]
    lag = int(np.argmax(cc))
    lag = lag - n if lag > n // 2 else lag
    return cyc, area, lag

