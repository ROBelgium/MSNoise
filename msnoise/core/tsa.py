"""Time-series analysis of single-station results (noise levels, RSAM, ratios, dv/v).

Pure pandas / NumPy / SciPy functions on one :class:`pandas.Series` with a
:class:`~pandas.DatetimeIndex` (naive UTC, or local time after :func:`to_local`).
Plots: :mod:`msnoise.plots.tsa`. Guide: :doc:`/tsa`.

Statistical tests assume independent samples, which consecutive values of a
time series are not. The tests here aggregate first (``freq``: daily values
for day-level groups, hourly for hour-level groups) and correct for the lag-1
autocorrelation where they can (effective sample size, block bootstrap); the
corrections are approximate. Read p-values as indications, next to the effect
sizes and intervals. Core functions work in the time of the index: convert to
local time first with :func:`to_local` (the plots take ``time_zone=``).
"""
from __future__ import annotations

import warnings
from itertools import combinations

import numpy as np
import pandas as pd

WEEKDAYS = ["Monday", "Tuesday", "Wednesday", "Thursday", "Friday", "Saturday", "Sunday"]

#: periods (hours) marked on periodograms
KNOWN_PERIODS = {"7 d": 168.0, "1 d": 24.0, "12 h": 12.0, "M2": 12.4206, "O1": 25.8193,
                 "K1": 23.9345}


# autocorrelation helpers

def _r1(x):
    """Lag-1 autocorrelation of *x* (NaN dropped; 0 if undefined)."""
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) < 4 or np.std(x) == 0:
        return 0.0
    r = float(np.corrcoef(x[:-1], x[1:])[0, 1])
    return r if np.isfinite(r) else 0.0


def _ar1_from_diff(y, phi_max=0.8):
    """Robust (σ², φ) of an AR(1) series with level steps, from its differences."""
    dd = np.diff(np.asarray(y, float))
    sd = np.median(np.abs(dd - np.median(dd))) / 0.6745
    if not sd > 0:
        sd = np.std(dd) or 1.0
    c = np.clip(dd - np.median(dd), -4 * sd, 4 * sd)
    if len(c) < 4 or np.std(c) == 0:
        return sd ** 2 / 2, 0.0                        # undefined: no persistence assumed
    rd = float(np.corrcoef(c[:-1], c[1:])[0, 1])
    if not np.isfinite(rd):
        return sd ** 2 / 2, 0.0
    phi = float(np.clip(1 + 2 * rd, 0.0, phi_max))
    return sd ** 2 / (2 * (1 - phi)), phi


def _r1_adj(x):
    """Lag-1 autocorrelation of *x*, corrected for its small-sample bias.

    r1 + (1 + 3 r1)/n (Kendall 1954) of :func:`_r1`, in [0, 0.95].
    """
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    r = _r1(x)
    if len(x) < 4:
        return max(r, 0.0)
    return float(min(max(r + (1 + 3 * r) / len(x), 0.0), 0.95)) if r > 0 else max(r, 0.0)


def _inflation(r1):
    """Variance inflation of the mean of an AR(1) series.

    (1 + r1) / (1 − r1); the lag-1 effective sample size is n (1 − r1)/(1 +
    r1); 1 for r1 ≤ 0.
    """
    r1 = min(max(r1, 0.0), 0.98)
    return (1 + r1) / (1 - r1)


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
    dup = s.index.duplicated()
    if dup.any():
        warnings.warn(f"as_series: {int(dup.sum())} duplicate timestamps, the first value of "
                      "each kept", stacklevel=2)
    s = s[~dup].sort_index().astype(float)
    if name:
        s.name = name
    return s


def to_local(s, time_zone="UTC", freq="auto", agg="mean") -> pd.Series:
    """*s* (naive UTC) in local time *time_zone*, binned at *freq* with *agg*.

    ``freq="auto"``: the median sample spacing (a finer bin would leave every
    other bin empty). Daylight-saving changes: hours are wall-clock hours; the
    repeated autumn hour is aggregated into the same bins, the missing spring
    hour is empty. Daily values keep their (UTC) day: convert before averaging
    by day.
    """
    s = as_series(s)
    step = s.index.to_series().diff().median() if len(s) > 1 else None
    if freq in (None, "", "auto"):
        freq = step if step is not None and step > pd.Timedelta(0) else "30min"
    else:
        try:
            if step is not None and pd.Timedelta(pd.tseries.frequencies.to_offset(freq)) < step:
                warnings.warn(f"to_local: freq {freq} is finer than the data ({step}): using "
                              f"{step}", stacklevel=2)
                freq = step
        except ValueError:          # calendar offsets ("MS", "W-MON"): as given
            pass
    out = s.dropna()
    if step is not None and step >= pd.Timedelta("1D"):
        if time_zone not in (None, "UTC"):
            warnings.warn("to_local: daily values cannot be moved to local days: kept in UTC",
                          stacklevel=2)
    elif time_zone not in (None, "UTC"):
        # the repeated autumn hour gives duplicate local times: resample
        # aggregates both into the same bins (nothing dropped)
        out = out.tz_localize("UTC").tz_convert(time_zone).tz_localize(None)
    r = out.resample(freq)
    res = r.agg(agg)
    return res.where(r.count() > 0)        # empty bins (spring DST hour): NaN, also for sums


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
    """Pivot of *agg* of *s* by *rows* × *cols* (default: time of day × weekday, the clock plot).

    *cols* ``None``: one column.
    """
    s = as_series(s).dropna()
    df = pd.DataFrame({"v": s.values, "r": groups(s.index, rows).values}, index=s.index)
    if cols is None:
        return df.groupby("r", observed=True)["v"].agg(agg).to_frame(s.name or "value")
    df["c"] = groups(s.index, cols).values
    return df.groupby(["r", "c"], observed=True)["v"].agg(agg).unstack("c")


def cycle_spectrum(df, by="hour", agg="median") -> pd.DataFrame:
    """*agg* of a time × frequency table *df* per *by* group.

    Columns: frequencies (e.g. PSD or SSAM); result: groups (rows) ×
    frequencies (columns), the circular spectrogram of Bowman et al. (SSA
    2025). Convert to local time first (index only).
    """
    df = df.copy()
    df.index = pd.DatetimeIndex(df.index)
    g = groups(df.index, by).values
    return df.groupby(g, observed=True).agg(agg)


def day_hour_matrix(s) -> pd.DataFrame:
    """Days × time of day table of *s*.

    Rows: days (midnight timestamps); columns: time of day in hours; regular
    bins, e.g. after :func:`to_local`.
    """
    s = as_series(s)
    df = pd.DataFrame({"v": s.values, "day": s.index.normalize(),
                       "t": s.index.hour + s.index.minute / 60.0})
    m = df.pivot_table(index="day", columns="t", values="v", aggfunc="mean", dropna=False)
    full = pd.date_range(m.index.min(), m.index.max(), freq="1D")
    return m.reindex(full)


# baseline, decomposition

def baseline_change(s, ref, by="hour_of_week", relative=True) -> pd.Series:
    """Change of *s* from its median in the reference period, per *by* group.

    *ref* = (start, end); the same *by* group (Lecocq et al. 2020: noise
    relative to the same hour of the week before the lockdown). *relative*: in
    % (positive amplitudes only); else in units of *s* (dB, dv/v: use
    ``relative=False``).
    """
    s = as_series(s)
    r = s.loc[ref[0]:ref[1]].dropna()
    if r.empty:
        raise ValueError(f"baseline_change: no data in the reference period {ref}")
    base = r.groupby(groups(r.index, by).values).median()
    if relative and (base <= 0).any():
        raise ValueError("baseline_change: a reference median is ≤ 0: a relative change is "
                         "meaningless (dB, dv/v…); use relative=False")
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

_DAY_LEVEL = ("weekday", "weekend", "month", "week", "doy")
#: groupings made of contiguous runs of samples (a group is a stretch of time)
_CONTIGUOUS = ("month", "week", "doy")


def _aggregate(s, by, freq, agg):
    if freq == "auto":
        freq = "1D" if by in _DAY_LEVEL else ("30min" if by == "halfhour" else "1h")
    if freq:
        s = s.resample(freq).agg(agg)
    return s.dropna()


def _run_breaks(index, lab_s):
    """True where a new run starts after the first value.

    The group changes, or the time step exceeds 1.5 × the median step (a gap).
    """
    new = lab_s[1:] != lab_s[:-1]
    if len(index) > 2:
        dt = np.diff(pd.DatetimeIndex(index).asi8)
        new = new | (dt > 1.5 * np.median(dt))
    return new


def _run_means(s, by, warn=True):
    """Mean of each run of consecutive values of *s* in the same *by* group.

    One value per month and year, per day or night, per weekend...: values
    within a run share the persistence of the series, run means much less (when
    runs are longer than the correlation time). Returns (means, labels).
    """
    lab = groups(s.index, by).values
    if warn and by in _CONTIGUOUS and len(s) and \
            s.index[-1] - s.index[0] < pd.Timedelta("730D"):
        warnings.warn(f"{by} groups from less than two years: a group effect cannot be "
                      "told apart from the evolution of the series", stacklevel=3)
    lab_s = pd.Series(lab).astype(str).values
    rid = np.concatenate([[0], np.cumsum(_run_breaks(s.index, lab_s))])
    df = pd.DataFrame({"v": s.values, "rid": rid})
    m = df.groupby("rid")["v"].mean()
    first = pd.Series(np.arange(len(rid))).groupby(rid).first().values
    return pd.Series(m.values, index=s.index[first]), lab[first]


def _welch_anova(vals):
    """Welch (1951) one-way ANOVA for unequal variances.

    (F, p); NaN when a group has fewer than ten values (its variance is then
    too uncertain: the test becomes very liberal) or no spread.
    """
    from scipy import stats
    n = np.array([len(v) for v in vals], float)
    var = np.array([np.var(v, ddof=1) if len(v) > 1 else np.nan for v in vals])
    if np.any(n < 10) or not np.all(var > 0):
        return np.nan, np.nan
    k = len(vals)
    w = n / var
    W = w.sum()
    m = np.array([np.mean(v) for v in vals])
    mw = np.sum(w * m) / W
    lam = np.sum((1 - w / W) ** 2 / (n - 1))
    F = np.sum(w * (m - mw) ** 2) / (k - 1) / (1 + 2 * (k - 2) / (k ** 2 - 1) * lam)
    df2 = (k ** 2 - 1) / (3 * lam)
    return float(F), float(stats.f.sf(F, k - 1, df2))


#: cyclic groupings and the block (cycle) holding one of each group
_CYCLE_BLOCK = {"weekday": "W", "weekend": "W", "hour_of_week": "W",
                "hour": "D", "halfhour": "D", "daynight": "D"}


def _blocks(s, by, freq, agg):
    """Aggregated *s* as a table blocks × groups.

    Mean per cell; incomplete blocks dropped, with a warning above 20 %.
    """
    s = _aggregate(as_series(s), by, freq, agg).dropna()
    lab = groups(s.index, by).astype(str).values
    blk = s.index.to_period(_CYCLE_BLOCK[by]).astype(str).values
    tab = pd.DataFrame({"v": s.values, "g": lab, "b": blk}).pivot_table(
        index="b", columns="g", values="v", aggfunc="mean")
    full = tab.dropna()
    if len(tab) and len(full) < 0.8 * len(tab):
        warnings.warn(f"{by}: {len(tab) - len(full)} of {len(tab)} blocks lack a group and "
                      "are left out", stacklevel=3)
    if len(full) < 5:
        raise ValueError(f"group_test: fewer than 5 complete blocks for {by}")
    return full


def group_test(s, by="weekday", freq="auto", agg="median"):
    """Are the groups different?

    **Cyclic groupings** (``weekday``, ``hour``, ``halfhour``,
    ``hour_of_week``; and the two-group ``weekend``, ``daynight``): tests
    blocked by the cycle (the ISO week for weekday, weekend, hour_of_week;
    the calendar day of the index for hour, halfhour, daynight): blocks ×
    groups of the aggregated values, complete blocks only. Three or more
    groups: Friedman's test (Friedman 1937) with Kendall's W; two groups:
    Wilcoxon signed-rank of the per-block difference (A − B) with its
    Hodges–Lehmann estimate. Blocking removes the slow evolution shared by a
    week or a day, so persistent series keep their power (the run-mean
    tests below had none at φ ≥ 0.9: a weekend effect found 0 % of the
    time, against 40–47 % blocked). Size ≤ 8 % in simulations up to
    φ = 0.99 and for moving stacks (mildly liberal when the smoothing is not
    a multiple of the block). Returns ``test``, ``n_blocks``, ``n_groups``,
    ``p``, and ``chi2``, ``kendall_w``, ``medians`` (of the block-centred
    values), ``levels`` (raw medians) for Friedman; ``statistic``,
    ``median_diff``, ``hodges_lehmann`` for Wilcoxon.

    **Contiguous groupings** (month, week, doy): one-way ANOVA and
    Kruskal–Wallis, with effect sizes, on run means:

    *freq*: aggregate first; ``"auto"``: daily values for day-level groups
    (weekday, weekend, month, week, doy), hourly for hour-level groups;
    ``None``: the raw values. Then each run of consecutive values in the same
    group is averaged (one value per month and year, per weekend, per day or
    night): consecutive values are correlated, run means much less, so the
    tests use the run means (``n``: their number; a gap starts a new run).
    Runs shorter than the correlation time of the series (weeks of a slowly
    varying series) remain correlated: read p as an indication. Months, weeks
    or days of the year need several years (warning below two). Runs of
    unequal length (weekend 2 days, weekdays 5) give run means of unequal
    variance: ANOVA and Kruskal–Wallis are then somewhat liberal; Welch's
    ANOVA (``p_welch``, Welch 1951) is not, given at least ten run means per
    group (NaN otherwise: months, weeks, days of the year of a few years). Returns a dict: ``n``,
    ``n_groups``, ``F``, ``p_anova``, ``F_welch``, ``p_welch``, ``eta2`` (share
    of the variance between groups), ``H``, ``p_kruskal``, ``epsilon2`` (rank
    effect size, Tomczak & Tomczak 2014 after Kelley 1935), all on the run
    means, ``medians`` (of the run means).
    """
    from scipy import stats
    if by in _CYCLE_BLOCK:
        tab = _blocks(s, by, freq, agg)
        if tab.shape[1] < 2:
            raise ValueError("group_test: fewer than two groups")
        if tab.shape[1] == 2:
            a, b = tab.columns
            if by == "weekend":
                a, b = "weekend", "weekday"
            elif by == "daynight":
                a, b = "day", "night"
            d = (tab[a] - tab[b]).values
            w = stats.wilcoxon(d)
            walsh = (d[:, None] + d[None, :]) / 2
            return {"test": "wilcoxon", "a": a, "b": b, "n_blocks": len(d), "n_groups": 2,
                    "statistic": float(w.statistic), "p": float(w.pvalue),
                    "median_diff": float(np.median(d)),
                    "hodges_lehmann": float(np.median(walsh[np.triu_indices(len(d))]))}
        chi2, p = stats.friedmanchisquare(*[tab[c].values for c in tab.columns])
        nb, k = tab.shape
        centred = tab.sub(tab.median(axis=1), axis=0)
        return {"test": "friedman", "n_blocks": nb, "n_groups": k, "chi2": float(chi2),
                "p": float(p), "kendall_w": float(chi2 / (nb * (k - 1))),
                "medians": centred.median(), "levels": tab.median()}
    s = _aggregate(as_series(s), by, freq, agg)
    rm, lab = _run_means(s, by)
    parts = {k: v.values for k, v in rm.groupby(lab, observed=True) if len(v) >= 2}
    if len(parts) < 2:
        raise ValueError("group_test: fewer than two groups with two run means")
    vals = list(parts.values())
    n = sum(len(v) for v in vals)
    F, pF = stats.f_oneway(*vals)
    H, pH = stats.kruskal(*vals)
    eps2 = float(H * (n + 1) / (n ** 2 - 1))
    Fw, pw = _welch_anova(vals)
    allv = np.concatenate(vals)
    ssb = sum(len(v) * (v.mean() - allv.mean()) ** 2 for v in vals)
    sst = ((allv - allv.mean()) ** 2).sum()
    return {"n": n, "n_groups": len(vals), "F": float(F), "p_anova": float(pF),
            "F_welch": Fw, "p_welch": pw,
            "eta2": float(ssb / sst) if sst > 0 else np.nan,
            "H": float(H), "p_kruskal": float(pH),
            "epsilon2": eps2,
            "medians": pd.Series({k: float(np.median(v)) for k, v in parts.items()})}


def pairwise(s, by="weekday", freq="auto", agg="median") -> pd.DataFrame:
    """Every pair of groups, Holm-corrected (Holm 1979).

    Wilcoxon signed-rank of the block-paired values for cyclic groupings
    (blocks as in :func:`group_test`; ``U`` holds the signed-rank statistic),
    Mann–Whitney U on the run means for contiguous ones. With few run means per
    group (months of a few years) Holm cannot reach significance: warning.
    """
    from scipy import stats
    rows = []
    if by in _CYCLE_BLOCK:
        tab = _blocks(s, by, freq, agg)
        for a, b in combinations(tab.columns, 2):
            w = stats.wilcoxon(tab[a].values - tab[b].values)
            rows.append({"a": a, "b": b, "median_a": float(tab[a].median()),
                         "median_b": float(tab[b].median()), "U": float(w.statistic),
                         "p": float(w.pvalue)})
    else:
        s = _aggregate(as_series(s), by, freq, agg)
        rm, lab = _run_means(s, by)
        parts = {k: v.values for k, v in rm.groupby(lab, observed=True) if len(v) >= 2}
        m = len(parts) * (len(parts) - 1) // 2
        n_min = min((len(v) for v in parts.values()), default=0)
        if parts and m and 2 / max(_comb2(n_min), 1) * m > 0.05:
            warnings.warn(f"pairwise: {n_min} run means per group cannot reach p_holm < 0.05 "
                          f"over {m} pairs", stacklevel=2)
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


def _comb2(n):
    """Number of arrangements of two groups of *n*.

    The smallest two-sided Mann–Whitney p is 2 / C(2n, n).
    """
    from math import comb
    return comb(2 * n, n)


def cliffs_delta(a, b) -> float:
    """Cliff's δ = P(a > b) − P(a < b), in [−1, 1] (Cliff 1993).

    From the Mann–Whitney U (ties count half; O(n log n)).
    """
    from scipy import stats
    a, b = np.asarray(a, float), np.asarray(b, float)
    a, b = a[np.isfinite(a)], b[np.isfinite(b)]
    if not len(a) or not len(b):
        return np.nan
    u = stats.mannwhitneyu(a, b, alternative="two-sided").statistic
    return float(2 * u / (len(a) * len(b)) - 1)


def _block_len(parts):
    """Block length (values) for the block bootstrap of *parts*.

    At least n^(1/3) and 2 (1 + r1)/(1 − r1), twice the decorrelation length of
    an AR(1) series with lag-1 autocorrelation r1. Returns (block, r1).
    """
    n = min(len(x) for x in parts)
    r1 = max(_r1(x) for x in parts)
    r = min(max(r1, 0.0), 0.95)
    return int(np.ceil(max(n ** (1 / 3), 2 * (1 + r) / (1 - r) if r1 > 0 else 1))), r1


def _block_medians(x, n_boot, block, rng):
    """Medians of circular block bootstrap resamples of *x*.

    Künsch 1989; Politis & Romano 1992: blocks wrap around the end.
    """
    n = len(x)
    block = max(1, min(block, n))
    nb = int(np.ceil(n / block))
    starts = rng.integers(0, n, size=(n_boot, nb))
    idx = ((starts[:, :, None] + np.arange(block)[None, None, :]) % n).reshape(n_boot, -1)[:, :n]
    return np.median(x[idx], axis=1)


def compare_periods(s, a, b, freq="1D", n_boot=2000, block="auto", seed=0):
    """Period *b* against period *a* (each ``(start, end)``), on *freq* medians.

    Change of the median (``change``; ``change_pct`` of the median of *a*, for
    positive values only) with a 95 % interval: the wider of a circular block
    bootstrap (Künsch 1989; Politis & Romano 1992; *block* values per block,
    ``"auto"``: at least n^(1/3) and 2 (1 + r1)/(1 − r1)) and a normal
    approximation of the medians' standard errors (1.2533 σ/√n_eff, σ from the
    MAD, n_eff = n (1 − r1)/(1 + r1) with r1 corrected for its small-sample
    bias, Kendall 1954). Cliff's δ (positive: *b* higher) and a
    Mann–Whitney p with the variance inflated for the lag-1 autocorrelation
    (normal approximation without tie or continuity correction). At most n/3
    values per block: when the periods are too short for their
    autocorrelation, only the normal interval (with a warning). Coverage in
    simulations: see the guide.
    """
    from scipy import stats
    s = as_series(s)
    d = s.resample(freq).median().dropna() if freq else s.dropna()
    xa, xb = d.loc[a[0]:a[1]].values, d.loc[b[0]:b[1]].values
    if len(xa) < 2 or len(xb) < 2:
        raise ValueError("compare_periods: fewer than two values in a period")
    rng = np.random.default_rng(seed)
    ma, mb = np.median(xa), np.median(xb)
    if block == "auto":
        block, r1 = _block_len([xa, xb])
    else:
        r1 = max(_r1(xa), _r1(xb))
    se2 = 0.0
    for x in (xa, xb):
        f = _inflation(_r1_adj(x))
        n_eff = max(len(x) / f, 1.0)
        sd = 1.4826 * np.median(np.abs(x - np.median(x)))
        sd /= np.sqrt(max(1 - 1 / n_eff, 0.25))        # spread of a short persistent series
        se2 += (1.2533 * sd) ** 2 / n_eff
    se = np.sqrt(se2)
    lo, hi = mb - ma - 1.96 * se, mb - ma + 1.96 * se
    cap = min(len(xa), len(xb)) // 3
    if cap < 1 or block > cap:
        warnings.warn(f"compare_periods: blocks of {block} values needed, at most {cap} fit "
                      "(periods short for their autocorrelation): normal interval only",
                      stacklevel=2)
    else:
        boot = _block_medians(xb, n_boot, block, rng) - _block_medians(xa, n_boot, block, rng)
        blo, bhi = np.percentile(boot, [2.5, 97.5])
        lo, hi = min(lo, blo), max(hi, bhi)
    if _slow_under_noise(np.r_[xa - xa.mean(), xb - xb.mean()]):
        _warn_slow("compare_periods", freq)
    u = stats.mannwhitneyu(xb, xa, alternative="two-sided").statistic
    na, nb = len(xa), len(xb)
    var = na * nb * (na + nb + 1) / 12.0 * _inflation(max(_r1_adj(xa), _r1_adj(xb)))
    p = float(2 * stats.norm.sf(abs(u - na * nb / 2) / np.sqrt(var)))
    return {"median_a": float(ma), "median_b": float(mb), "change": float(mb - ma),
            "change_pct": float((mb - ma) / ma * 100) if ma > 0 else np.nan,
            "ci95": (float(lo), float(hi)), "p_mannwhitney": p,
            "cliffs_delta": cliffs_delta(xb, xa), "n_a": na, "n_b": nb, "r1": r1,
            "block": block}


def trend(s, freq="1D", method="theilsen", **kw):
    """Monotonic trend of the *freq* medians of *s*.

    ``method="huber"``: :func:`robust_trend` (trend with seasonal terms and
    known steps, *kw* passed on); default ``"theilsen"``:

    Theil–Sen slope per day (Sen 1968) and the Mann–Kendall test (Mann 1945),
    both corrected for the lag-1 autocorrelation r1 of the residuals
    (small-sample bias corrected, Kendall 1954) with an effective sample size
    n (1 − r1)/(1 + r1) (as Yue & Wang 2004; Hamed & Rao
    1998 use the whole autocorrelation function): the Kendall variance is
    multiplied by f = (1 + r1)/(1 − r1) and the Theil–Sen 95 % interval
    widened by √f. A step is not a trend: look for breaks first. Returns a
    dict (``slope_per_day``, ``ci95``, ``tau`` (τ_a = S / (n(n−1)/2)), ``z``,
    ``p``, ``r1``, ``n``).
    """
    if method == "huber":
        return robust_trend(s, freq, **kw)
    if method != "theilsen" or kw:
        raise ValueError(f"trend: method theilsen (no options) or huber, not {method!r}")
    from scipy import stats
    s = as_series(s)
    d = s.resample(freq).median().dropna() if freq else s.dropna()
    if len(d) < 4:
        raise ValueError("trend: fewer than four values")
    if len(d) > 20000:
        raise ValueError(f"trend: {len(d)} values (Theil–Sen is O(n²) in memory): "
                         "use a coarser freq, e.g. '1D'")
    x = ((d.index - d.index[0]) / pd.Timedelta("1D")).values
    y = d.values
    slope, icpt, lo, hi = stats.theilslopes(y, x)
    n = len(y)
    tau_b = stats.kendalltau(x, y).statistic          # x has no ties
    n0 = n * (n - 1) / 2
    _, t = np.unique(y, return_counts=True)
    n2 = float((t * (t - 1) / 2).sum())
    S = tau_b * np.sqrt(n0 * (n0 - n2)) if np.isfinite(tau_b) else 0.0
    var = (n * (n - 1) * (2 * n + 5) - (t * (t - 1) * (2 * t + 5)).sum()) / 18.0
    r1 = _r1_adj(y - (icpt + slope * x))
    if _slow_under_noise(y):
        _warn_slow("trend", freq)
    f = _inflation(r1)
    var *= f
    lo, hi = slope - (slope - lo) * np.sqrt(f), slope + (hi - slope) * np.sqrt(f)
    z = (S - np.sign(S)) / np.sqrt(var) if var > 0 else 0.0
    p = 2 * stats.norm.sf(abs(z))
    return {"slope_per_day": float(slope), "intercept": float(icpt), "ci95": (float(lo), float(hi)),
            "tau": float(S / n0), "z": float(z), "p": float(p), "r1": r1, "n": n,
            "start": d.index[0]}



def _huber_irls(X, y, c=1.345, max_iter=200, tol=1e-10):
    """Huber M-estimate of y = X β (Huber 1964).

    Iteratively reweighted least squares, scale re-estimated each iteration as
    the median absolute residual / 0.6745 (as statsmodels RLM). Returns (β,
    scale, residuals, weights).
    """
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    sig = 1.0
    for _ in range(max_iter):
        r = y - X @ beta
        sig = np.median(np.abs(r)) / 0.6745
        if not sig > 0:
            sig = np.std(r) or 1.0
        u = np.abs(r / sig)
        w = np.where(u <= c, 1.0, c / np.maximum(u, 1e-300))
        sw = np.sqrt(w)
        new = np.linalg.lstsq(X * sw[:, None], y * sw, rcond=None)[0]
        done = np.max(np.abs(new - beta)) <= tol * (1 + np.max(np.abs(beta)))
        beta = new
        if done:
            break
    else:
        warnings.warn("robust_trend: Huber iterations did not converge", stacklevel=3)
    r = y - X @ beta
    u = np.abs(r / sig)
    w = np.where(u <= c, 1.0, c / np.maximum(u, 1e-300))
    return beta, float(sig), r, w


def _bartlett_lrv(G, lags):
    """Bartlett-weighted long-run covariance of the rows of *G*.

    Σ_ℓ (1 − ℓ/(L+1)) (Γ_ℓ + Γ_ℓᵀ); *G* on a regular grid, gaps are zero rows.
    """
    S = G.T @ G
    for ell in range(1, lags + 1):
        g = G[ell:].T @ G[:-ell]
        S += (1 - ell / (lags + 1)) * (g + g.T)
    return S


def _andrews_lags(rho, T):
    """Andrews (1991) AR(1) plug-in bandwidth of the Bartlett kernel.

    ⌊1.1447 (α(1) T)^{1/3}⌋, α(1) = 4ρ²/((1 − ρ)²(1 + ρ)²).
    """
    a1 = 4 * rho ** 2 / ((1 - rho) ** 2 * (1 + rho) ** 2)
    return int(np.floor(1.1447 * (a1 * T) ** (1 / 3)))


def _lrv_prewhitened(v, cap=0.97):
    """Long-run variance of a regular series *v*.

    Bartlett kernel with the Andrews (1991) bandwidth after AR(1) prewhitening
    (Andrews & Monahan 1992), as the scores of :func:`robust_trend`. Returns
    ``(lrv, rho)``, *rho* the prewhitening lag-1 autocorrelation (clipped to
    [0, *cap*]).
    """
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    rho = min(max(_r1(v), 0.0), cap)
    e = v[1:] - rho * v[:-1]
    rho_e = min(max(_r1(e), 0.0), cap)
    lags = min(_andrews_lags(rho_e, len(e)), len(e) - 1)
    ec = (e - e.mean())[:, None]
    return float(_bartlett_lrv(ec, lags)[0, 0] / len(e) / (1 - rho) ** 2), rho


def _ma_length(y, max_lag=90, thr=-0.3):
    """Length k of a moving average (moving stack) in *y*.

    The lag 2…*max_lag* of the most negative autocorrelation of the
    differences, if ≤ *thr* (a k-sample moving sum differenced is x_t −
    x_{t−k}); else None.
    """
    d = np.diff(np.asarray(y, float))
    d = d - d.mean()
    if len(d) < 3 * max_lag or not d.std() > 0:
        max_lag = min(max_lag, len(d) // 3)
    if max_lag < 2:
        return None
    den = d @ d
    ac = np.array([d[k:] @ d[:-k] / den for k in range(2, max_lag + 1)])
    k = int(np.argmin(ac))
    return k + 2 if ac[k] <= thr else None


def _slow_under_noise(y, near=10, far=40):
    """True if *y* holds a slow variation hidden by noise of its own size.

    The lag-1 correlation r then says little about the slow part, and the
    corrections made from it are too small. Compared: the correlation at
    *near* samples, from the mean squared differences (trimmed 5 %, over those
    at *far* samples, straight line removed), and r^near, its value for AR(1).
    Simulated at 1, 2 and 4 years of daily values: AR(1), white noise and moving
    stacks flagged in 0–4 % (up to 7 % with 150 values), slow variation + noise
    1:1 in 64–69, 81–83 and 94–97 %. A season or several real steps are
    flagged too.
    """
    y = np.asarray(y, float)
    n = len(y)
    if n < 150 or not np.isfinite(y).all():
        return False
    t = np.arange(n) - (n - 1) / 2
    y = y - y.mean() - t * (t @ y) / (t @ t)

    def diff2(k):
        d = (y[k:] - y[:-k]) ** 2
        return d[d <= np.quantile(d, 0.95)].mean()
    sill = diff2(far)
    if not sill > 0:
        return False
    r1 = max(0.0, 1 - diff2(1) / sill)
    return bool(1 - diff2(near) / sill - r1 ** near > 0.1 + 1.6 / np.sqrt(n))


def _warn_slow(name, freq):
    warnings.warn(f"{name}: these {freq} values hold a slow variation under noise of its "
                  "size (or a season, or steps). If it is not in the model, the correction for "
                  "their correlation is too small, and trends, breaks or differences can be "
                  "significant by chance. Use a longer freq (\"10D\" for daily dv/v), and "
                  "robust_trend if there is a season.", stacklevel=3)


def _grid_r1(v, has):
    """Lag-1 autocorrelation of a grid series *v*.

    Over the pairs of cells that both hold data (*has*).
    """
    m = has[1:] & has[:-1]
    if m.sum() < 3:
        return 0.0
    a, b = v[1:][m], v[:-1][m]
    if np.std(a) == 0 or np.std(b) == 0:
        return 0.0
    r = float(np.corrcoef(a, b)[0, 1])
    return r if np.isfinite(r) else 0.0


def _hac_cov(X, r, sig, c, pos, lags="auto", prewhiten=True):
    """Sandwich covariance σ² A⁻¹ S A⁻¹ of the Huber estimate.

    A = Σ ψ'(u) x xᵀ; S the long-run covariance of the scores x ψ(r/σ) on the
    regular grid *pos* (gaps: zero scores; samples in the same cell are
    summed): Bartlett kernel (Newey & West 1987) after AR(1) prewhitening of
    the scores (Andrews & Monahan 1992) when *prewhiten*. Returns (cov, lags,
    rho).
    """
    u = r / sig
    psi = np.clip(u, -c, c)
    dpsi = (np.abs(u) <= c).astype(float)
    n, p = X.shape
    A = (X * dpsi[:, None]).T @ X
    T = int(pos[-1]) + 1
    G = np.zeros((T, p))
    np.add.at(G, pos, X * psi[:, None])
    q = np.zeros(T)
    np.add.at(q, pos, psi)
    has = np.zeros(T, bool)
    has[pos] = True
    rho = 0.0
    if prewhiten:
        rho = min(max(_grid_r1(q, has), 0.0), 0.97)
        H = G.copy()
        H[1:] -= rho * G[:-1]
        qh = q.copy()
        qh[1:] -= rho * q[:-1]
        rho_h = min(max(_grid_r1(qh, has), 0.0), 0.97)
    else:
        H, rho_h = G, min(max(_grid_r1(q, has), 0.0), 0.97)
    if lags == "auto":
        lags = _andrews_lags(rho_h, T)
    elif lags == "nw94":
        lags = int(np.floor(4 * (T / 100.0) ** (2 / 9)))
    lags = int(min(int(lags), T - 1))
    S = _bartlett_lrv(H, lags) / (1 - rho) ** 2
    S *= n / max(n - p, 1)                              # small-sample degrees of freedom
    Ai = np.linalg.pinv(A)
    return sig ** 2 * Ai @ S @ Ai, lags, rho


def _rec_basis(tday, t0, kind, tau):
    """Recovery shape g(t − t0): 1 at t0, 0 before.

    ``exp``: e^{−Δt/τ}; ``log``: [E1(Δt/τmax) − E1(Δt/τmin)] / ln(τmax/τmin)
    (Snieder et al. 2017), *tau* = (τmin, τmax). Days.
    """
    from scipy import special
    dt = tday - t0
    x = np.zeros_like(tday, dtype=float)
    on = dt >= 0
    if kind == "exp":
        x[on] = np.exp(-dt[on] / tau)
    else:
        tmin, tmax = tau
        u = np.maximum(dt[on], 1e-9 * tmin)
        x[on] = (special.exp1(u / tmax) - special.exp1(u / tmin)) / np.log(tmax / tmin)
    return x


def _parse_recoveries(recoveries, step_days):
    """Recovery terms as [(time, kind, tau)].

    tau None (searched), a number (exp), or (τmin, τmax) / (τmin, None) (log;
    τmin default: one *freq* step).
    """
    out = []
    for item in recoveries:
        item = (item,) if isinstance(item, (str, pd.Timestamp)) else tuple(item)
        st = pd.Timestamp(item[0])
        kind = item[1] if len(item) > 1 else "exp"
        tau = item[2] if len(item) > 2 else None
        if kind not in ("exp", "log"):
            raise ValueError(f"robust_trend: recovery kind {kind!r}: 'exp' or 'log'")
        if kind == "log":
            tmin, tmax = (None, None) if tau is None else tau
            tau = (float(tmin) if tmin else step_days, None if tmax is None else float(tmax))
            if tau[1] is not None and not tau[1] > tau[0]:
                raise ValueError(f"robust_trend: log recovery needs τmax > τmin, got {tau}")
        elif tau is not None and not float(tau) > 0:
            raise ValueError(f"robust_trend: recovery τ must be > 0, got {tau}")
        out.append([st, kind, tau])
    return out


def _event_names(steps, slope_changes, recs):
    """Column names of the events, three lists: ``step date``, … with the time
    of day on a date that holds several steps or several recoveries."""
    lists = [[pd.Timestamp(t) for t in x]
             for x in (steps, slope_changes, [r[0] for r in recs])]
    busy = {t.date() for x in lists for t in x
            if [u.date() for u in x].count(t.date()) > 1}
    return [[f"{kind} {t.date()}" + (f" {t:%H:%M:%S}" if t.date() in busy else "")
             for t in x] for kind, x in zip(("step", "slope change", "recovery"), lists)]


def _trend_design(d, tday, harmonics, steps, slope_changes, recs):
    """Design matrix of :func:`robust_trend`: (X, names, groups)."""
    cols, names = [np.ones(len(d)), tday], ["intercept", "slope_per_day"]
    groups = ["trend", "trend"]
    span = tday[-1] if len(tday) else 0.0
    for P in harmonics:
        Pd = pd.Timedelta(P) / pd.Timedelta("1D")
        if span < Pd:
            raise ValueError(f"robust_trend: the record ({span:.0f} days) is shorter than the "
                             f"harmonic {P}: give harmonics=() or shorter periods")
        cols += [np.cos(2 * np.pi * tday / Pd), np.sin(2 * np.pi * tday / Pd)]
        names += [f"cos {P}", f"sin {P}"]
        groups += ["seasonal", "seasonal"]
    n_step, n_slope, n_rec = _event_names(steps, slope_changes, recs)
    names += n_step + n_slope + n_rec          # in the order of the columns below
    for st in steps:
        cols.append((d.index >= pd.Timestamp(st)).astype(float))
        groups.append("steps")
    for st in slope_changes:
        t0 = (pd.Timestamp(st) - d.index[0]) / pd.Timedelta("1D")
        cols.append(np.where(tday >= t0, tday - t0, 0.0))
        groups.append("trend")
    for st, kind, tau in recs:
        t0 = (st - d.index[0]) / pd.Timedelta("1D")
        cols.append(_rec_basis(tday, t0, kind, tau))
        groups.append("recoveries")
    return np.column_stack(cols), names, groups


def _huber_loss(r, s, c):
    a = np.abs(r / s)
    return float(np.sum(np.where(a <= c, 0.5 * a ** 2, c * a - 0.5 * c ** 2)))


def _tau_grid(kind, tau, lo, hi):
    if kind == "exp":
        return list(np.geomspace(lo, hi, 61))
    return [(tau[0], x) for x in np.geomspace(max(4 * tau[0], lo), hi, 61)]


#: shortest default τ, in *freq* steps: below, the recovery term rests on a
#: few samples, the sandwich standard error collapses (leverage) and its
#: amplitude test rejects 21 % (τ = 3 steps) to 46 % (1 step) of the time
TAU_MIN_STEPS = 30


def _tau_bounds(tau_bounds, step_days, span):
    """(lo, hi) in days; default :data:`TAU_MIN_STEPS` *freq* steps to the record length."""
    lo, hi = tau_bounds if tau_bounds is not None else (None, None)
    days = [None if v is None else (pd.Timedelta(v) / pd.Timedelta("1D") if isinstance(v, str)
                                    else float(v)) for v in (lo, hi)]
    lo = days[0] if days[0] is not None else TAU_MIN_STEPS * step_days
    hi = days[1] if days[1] is not None else span
    if lo < TAU_MIN_STEPS * step_days:
        warnings.warn(f"robust_trend: τ below {TAU_MIN_STEPS} samples ({lo:.3g} d): the "
                      "recovery rests on a few samples and its intervals are too narrow",
                      stacklevel=3)
    if not 0 < lo < hi:
        raise ValueError(f"robust_trend: tau_bounds must be 0 < lo < hi days, got {(lo, hi)}")
    return lo, hi


def _refit(ctx, recs):
    """Huber fit and HAC covariance of the design with these recoveries."""
    d, tday, y, harmonics, steps, slope_changes, c, pos, lags, prewhiten = ctx
    X, names, _ = _trend_design(d, tday, harmonics, steps, slope_changes, recs)
    b, sg, r, _ = _huber_irls(X, y, c)
    return b, _hac_cov(X, r, sg, c, pos, lags, prewhiten)[0], names


def _tau_uncertainty(ctx, recs, free, grids, rtab, coef, q, bounds, df):
    """``ci_*_tau``, ``p_tau`` and drop intervals.

    Union of the conditional intervals (and largest conditional p) over the τ
    confidence set, [tau_lo, tau_hi] with an open end extended to *bounds*
    (Berger & Boos 1994: coverage ≥ 1 − α − γ). Returns the sensitivity table
    (step, recovery, drop at 5 τ across *bounds*).
    """
    from scipy import stats
    rows = []
    for j in free:
        st, kind = recs[j][0], recs[j][1]
        lo, hi = rtab.iloc[j][["tau_lo", "tau_hi"]]
        keep = recs[j][2]
        closed = not (np.isnan(lo) or np.isnan(hi))
        rtab.loc[rtab.index[j], "identified"] = closed
        lo = bounds[0] if np.isnan(lo) else lo
        hi = bounds[1] if np.isnan(hi) else hi
        if not closed:
            warnings.warn(f"robust_trend: τ of the recovery at {st.date()} not identified "
                          f"within tau_bounds {bounds[0]:.3g}–{bounds[1]:.3g} d: intervals are "
                          f"unions over τ {lo:.3g}–{hi:.3g} d and may be wide; see "
                          "result['tau_sensitivity']", stacklevel=3)
        vals = sorted({float(g if kind == "exp" else g[1]) for g in grids[j]
                       if lo <= (g if kind == "exp" else g[1]) <= hi} | {float(lo), float(hi)})
        # between grid points too: at least 41 values across the set
        vals = sorted(set(vals) | set(np.geomspace(lo, hi, 41).tolist()))
        for v in vals:
            if kind == "log" and v <= keep[0]:
                continue
            recs[j][2] = v if kind == "exp" else (keep[0], v)
            bg, cg, names = _refit(ctx, recs)
            seg = np.sqrt(np.clip(np.diag(cg), 0, None))
            coef["ci_lo_tau"] = np.minimum(coef["ci_lo_tau"], bg - q * seg)
            coef["ci_hi_tau"] = np.maximum(coef["ci_hi_tau"], bg + q * seg)
            with np.errstate(divide="ignore", invalid="ignore"):
                pg = 2 * stats.t.sf(np.abs(bg / seg), df)
            coef["p_tau"] = np.fmax(coef["p_tau"], pg)
            _drop_update(rtab, recs, names, bg, cg, q)
        for v in np.geomspace(*bounds, 5):
            if kind == "log" and v <= keep[0]:
                continue
            recs[j][2] = v if kind == "exp" else (keep[0], v)
            bg, _, names = _refit(ctx, recs)
            rn = names[len(names) - len(recs) + j]
            sn = rn.replace("recovery", "step", 1)
            row = {"recovery": rn, "tau": v, "amplitude": bg[names.index(rn)]}
            if sn in names:
                row["step"] = bg[names.index(sn)]
                row["drop"] = row["step"] + row["amplitude"]
            rows.append(row)
        recs[j][2] = keep
    return pd.DataFrame(rows).set_index(["recovery", "tau"]) if rows else pd.DataFrame()


def _presence_p(ctx, recs, j, grid):
    """Sup-score test: is there a recovery at ``recs[j]`` at all?

    Is there a recovery at ``recs[j]`` at all? Sup-score test over the τ *grid*
    under the model without it (the other terms kept, other recoveries at their
    τ): Z(τ) = g̃ᵀψ / √V, g̃ the recovery column with the null design
    partialled out (weights ψ′), ψ the Huber scores of the null fit, V their
    Bartlett long-run variance (Andrews AR(1) lags). As τ exists only under the
    alternative, sup Z² is not χ²₁: p from the bound of Davies (1987), P(χ²₁ >
    M²) + V_Z e^{−M²/2}/√(2π), V_Z the total variation of Z over the grid
    (conservative). Returns ``(p, sup Z², τ at the sup)``.
    """
    d, tday, y, harmonics, steps, slope_changes, c, pos, _lags, _pw = ctx
    from scipy import stats
    others = [r for k, r in enumerate(recs) if k != j]
    X0, _, _ = _trend_design(d, tday, harmonics, steps, slope_changes, others)
    _b, sg, r, _w = _huber_irls(X0, y, c)
    u = r / sg
    psi = np.clip(u, -c, c)
    D = (np.abs(u) <= c).astype(float)
    st, kind, tau = recs[j]
    t0 = (st - d.index[0]) / pd.Timedelta("1D")
    G = np.column_stack([_rec_basis(tday, t0, kind, g) for g in grid])
    A = X0.T @ (D[:, None] * X0)
    Gt = G - X0 @ np.linalg.lstsq(A, X0.T @ (D[:, None] * G), rcond=None)[0]
    T_ = int(pos[-1]) + 1
    H = np.zeros((T_, G.shape[1]))
    np.add.at(H, pos, Gt * psi[:, None])
    q = np.zeros(T_)
    np.add.at(q, pos, psi)
    has = np.zeros(T_, bool)
    has[pos] = True
    L = min(_andrews_lags(min(max(_grid_r1(q, has), 0.0), 0.97), T_), T_ - 1)
    V = np.sum(H * H, 0)
    for ell in range(1, L + 1):
        V = V + 2 * (1 - ell / (L + 1)) * np.sum(H[ell:] * H[:-ell], 0)
    ok = V > 0
    z = np.where(ok, (Gt.T @ psi) / np.sqrt(np.where(ok, V, 1.0)), 0.0)
    M2 = float(np.max(z * z))
    tv = float(np.sum(np.abs(np.diff(z))))
    p = min(1.0, float(stats.chi2.sf(M2, 1)) + tv * np.exp(-M2 / 2) / np.sqrt(2 * np.pi))
    g = grid[int(np.argmax(z * z))]
    return p, M2, float(g if kind == "exp" else g[1])


def _fit_taus(d, tday, y, harmonics, steps, slope_changes, recs, free, grids, c):
    """Coordinate-descent grid search of the free τ.

    Huber loss at the scale of the model without recoveries. Returns the
    profile of each free τ at the optimum of the others: {j: residuals per grid
    value}.
    """
    X0, _, _ = _trend_design(d, tday, harmonics, steps, slope_changes, [])
    sig0 = _huber_irls(X0, y, c)[1]
    for j in free:                                   # start: middle of the grid
        recs[j][2] = grids[j][len(grids[j]) // 2]
    resid = {}
    for _sweep in range(3):
        moved = False
        for j in free:
            rs, loss = [], []
            for g in grids[j]:
                recs[j][2] = g
                X, _, _ = _trend_design(d, tday, harmonics, steps, slope_changes, recs)
                r = _huber_irls(X, y, c)[2]
                rs.append(r)
                loss.append(_huber_loss(r, sig0, c))
            k = int(np.argmin(loss))
            moved |= grids[j][k] != recs[j][2]
            recs[j][2] = grids[j][k]
            resid[j] = (rs, k)
        if not moved or len(free) == 1:
            break
    for j in free:                                   # parabola in log τ through the minimum
        rs, k = resid[j]
        g = grids[j]
        if 0 < k < len(g) - 1:
            lx = np.log([x if recs[j][1] == "exp" else x[1] for x in g[k - 1:k + 2]])
            lv = [_huber_loss(rs[i], sig0, c) for i in (k - 1, k, k + 1)]
            den = lv[0] - 2 * lv[1] + lv[2]
            if den > 0:
                v = float(np.exp(lx[1] + 0.5 * (lx[1] - lx[0]) * (lv[0] - lv[2]) / den))
                recs[j][2] = v if recs[j][1] == "exp" else (recs[j][2][0], v)
    return resid


def _crossings(lg, stat, k, crit):
    """τ where the profile statistic *stat* crosses *crit* on each side.

    *stat* on the log τ grid *lg*, minimum at *k*; linear in log τ; NaN: no
    crossing.
    """
    out = []
    for step in (-1, 1):
        i = k
        while 0 <= i + step < len(lg) and stat[i + step] <= crit:
            i += step
        j = i + step
        if not 0 <= j < len(lg):
            out.append(np.nan)
            continue
        a, b = max(stat[i], 0.0), stat[j]
        f = (crit - a) / (b - a) if b > a else 0.0
        out.append(float(np.exp(lg[i] + f * (lg[j] - lg[i]))))
    return tuple(out)


def _tau_table(recs, free, grids, resid, X, r, sig, c, pos, cov, names, span):
    """Per recovery: τ, its interval and checks (see :func:`robust_trend`)."""
    u = r / sig
    lam = np.mean(np.abs(u) <= c) / np.mean(np.clip(u, -c, c) ** 2)
    cov_iid = _hac_cov(X, r, sig, c, pos, 0, False)[0]
    rows = []
    ib = names.index("slope_per_day")
    for j, (st, kind, tau) in enumerate(recs):
        col = len(names) - len(recs) + j
        val = tau if kind == "exp" else tau[1]
        row = {"time": st, "kind": kind, "tau": float(val),
               "tau_min": float(tau[0]) if kind == "log" else np.nan,
               "tau_lo": np.nan, "tau_hi": np.nan, "at_edge": False,
               "corr_slope": float(cov[col, ib] / np.sqrt(cov[col, col] * cov[ib, ib]))}
        if j in free:
            rs, k = resid[j]
            kappa = max(cov[col, col] / cov_iid[col, col], 1.0)
            stat = np.array([2 * (_huber_loss(x, sig, c) - _huber_loss(r, sig, c))
                             for x in rs]) * lam / kappa
            g = np.log([x if kind == "exp" else x[1] for x in grids[j]])
            row["tau_lo"], row["tau_hi"] = _crossings(g, stat, k, 3.841)
            row["at_edge"] = k in (0, len(g) - 1)
            if row["at_edge"]:
                warnings.warn(f"robust_trend: τ of the recovery at {st.date()} at the edge of "
                              f"its grid ({val:.3g} d): not identified", stacklevel=3)
        if kind == "log" and val >= span:
            warnings.warn(f"robust_trend: log recovery at {st.date()}: τmax ({val:.0f} d) ≥ "
                          "the record: the tail trades off with the trend", stacklevel=3)
        if abs(row["corr_slope"]) > 0.9:
            warnings.warn(f"robust_trend: recovery at {st.date()} and slope correlated "
                          f"({row['corr_slope']:+.2f}): wide intervals", stacklevel=3)
        rows.append(row)
    return pd.DataFrame(rows, index=names[len(names) - len(recs):])


def _drop_update(rtab, recs, names, beta, cov, q, first=False):
    """Drop at each recovery with a step at the same time.

    Step + recovery amplitude (identified even when τ is not); its interval
    widened to the union over the fits given.
    """
    for k, rn in enumerate(names[len(names) - len(recs):]):     # the last columns
        sn = rn.replace("recovery", "step", 1)
        if sn not in names:
            continue
        i, j = names.index(sn), names.index(rn)
        est = beta[i] + beta[j]
        se = np.sqrt(max(cov[i, i] + cov[j, j] + 2 * cov[i, j], 0.0))
        row = rtab.index[k]
        if first:
            rtab.loc[row, ["drop", "drop_lo", "drop_hi"]] = est, est - q * se, est + q * se
        else:
            rtab.loc[row, "drop_lo"] = min(rtab.loc[row, "drop_lo"], est - q * se)
            rtab.loc[row, "drop_hi"] = max(rtab.loc[row, "drop_hi"], est + q * se)


def _amp_ci(beta, S, alpha=0.05):
    """Interval of the amplitude A = |β| of a sinusoid, β = (c, d) with covariance *S*.

    Profile-likelihood inversion: A is kept when
    Q(A) = min_{|μ|=A} (β − μ)ᵀ S⁻¹ (β − μ) ≤ χ²₁(1 − α) (the phase is a
    nuisance parameter). Q is solved exactly (secular equation of the
    sphere-constrained quadratic, Lagrange multiplier η: μ = (I + η S)⁻¹ β);
    it decreases to Q(Â) = 0 and then increases, so each end is one root and
    the interval always contains Â. S need not be isotropic (cos and sin
    terms of a record that is not a whole number of periods, or with
    autocorrelated noise, have unequal variances and correlate). Lower end 0
    when Q(0) = W, the Wald statistic of A = 0, is below χ²₂(1 − α) (cosinor
    test, Bingham et al. 1982). NaN for a non-finite or singular S.
    """
    from scipy import optimize, stats
    beta = np.asarray(beta, float)
    S = np.asarray(S, float)
    if not (np.isfinite(beta).all() and np.isfinite(S).all()):
        return np.nan, np.nan
    w, V = np.linalg.eigh(S)
    if not w[0] > 1e-12 * w[-1]:                              # singular / degenerate S
        return np.nan, np.nan
    s = np.sqrt(w[-1])
    w = w / w[-1]                                             # w[0] ≤ w[1] = 1
    b = V.T @ beta / s                                        # eigenbasis, σ_max units
    bn = float(np.hypot(*b))

    def q(a):
        if a == 0.0:
            return float(np.sum(b ** 2 / w))
        if w[0] > 1 - 1e-12:                                  # isotropic
            return (bn - a) ** 2
        m = lambda eta: b / (1 + eta * w)
        f = lambda eta: np.hypot(*m(eta)) - a
        if a < bn:
            top = 1.0
            while f(top) > 0:
                top *= 2
            eta = optimize.brentq(f, 0.0, top, xtol=1e-15, rtol=1e-15)
        elif a > bn:
            bot = -1 + 1e-15
            if f(bot) < 0:                                    # hard case: μ on the major axis
                m0 = b[0] / (1 - w[0])
                return (b[0] - m0) ** 2 / w[0] + (a * a - m0 * m0)
            eta = optimize.brentq(f, bot, 0.0, xtol=1e-15, rtol=1e-15)
        else:
            return 0.0
        r = b - m(eta)
        return float(np.sum(r * r / w))

    crit = stats.chi2.ppf(1 - alpha, 1)
    g = lambda a: q(a) - crit
    top = bn + 10.0
    if g(top) <= 0:                                           # Â/σ beyond float resolution
        u = b / bn
        h = np.sqrt(crit * np.sum(u * u * w))
        return s * max(bn - h, 0.0), s * (bn + h)
    hi = optimize.brentq(g, bn, top, xtol=1e-12, rtol=1e-15)
    if q(0.0) <= stats.chi2.ppf(1 - alpha, 2) or g(0.0) <= 0:
        lo = 0.0
    else:
        lo = optimize.brentq(g, 0.0, bn, xtol=1e-12, rtol=1e-15)
    return float(s * lo), float(s * hi)


def _phase_arc(beta, S, z):
    """Arc of phases φ not rejected by the Fieller-type test, containing φ̂.

    Not rejected: |u⊥(φ)ᵀβ̂| ≤ z √(u⊥ᵀ S u⊥), u⊥ = (−sin φ, cos φ) (radians;
    Fieller-type test inversion, Bingham et al. 1982). NaN, NaN when it is the
    whole circle.
    """
    phi_hat = np.arctan2(beta[1], beta[0])
    g = phi_hat + np.radians(np.arange(-1800, 1801) / 10.0)        # φ̂ ± 180°, 0.1°
    u = np.stack([-np.sin(g), np.cos(g)], axis=1)
    ok = np.abs(u @ beta) <= z * np.sqrt(np.einsum("ij,jk,ik->i", u, S, u))
    mid = 1800
    if ok.all():
        return np.nan, np.nan
    hi = mid + np.argmin(ok[mid:]) - 1 if not ok[mid:].all() else len(ok) - 1
    lo = mid - np.argmin(ok[mid::-1]) + 1 if not ok[mid::-1].all() else 0
    return g[lo], g[hi]


def _harmonics_table(coef, cov, names, harmonics, t0, q):
    """Amplitude and phase of each sinusoid from its cos/sin terms.

    c cos ωt + d sin ωt = A cos(ω(t − t_peak)), A = √(c² + d²), phase
    φ = atan2(d, c), t_peak = φ/ω after *t0* (mod the period). With S the
    (HAC) covariance of (c, d): ``p`` of the zero-amplitude Wald test
    W = (c, d) S⁻¹ (c, d)ᵀ ~ χ²₂ (the cosinor test, Bingham et al. 1982);
    ``amp_lo``–``amp_hi`` by profile-likelihood inversion under the full S
    (:func:`_amp_ci`; never below 0, always containing the estimate; the
    delta method fails near A = 0); the phase interval
    by test inversion (Fieller-type), NaN when every phase is compatible
    (amplitude not distinguishable from 0). ``phase_se_deg`` and
    ``peak_days_se`` are half that interval / the quantile *q*.
    """
    from scipy import stats
    alpha = 2 * stats.norm.sf(q)
    rows = {}
    for P in harmonics:
        i, j = names.index(f"cos {P}"), names.index(f"sin {P}")
        c, d = coef["estimate"].iloc[i], coef["estimate"].iloc[j]
        beta = np.array([c, d], float)
        A = float(np.hypot(c, d))
        S = cov[np.ix_([i, j], [i, j])]
        Pd = pd.Timedelta(P) / pd.Timedelta("1D")
        try:
            W = float(beta @ np.linalg.solve(S, beta))
            sbar = float(np.linalg.det(S)) ** 0.25
        except np.linalg.LinAlgError:
            W, sbar = np.nan, np.nan
        if np.isfinite(W) and sbar > 0:
            a_lo, a_hi = _amp_ci(beta, S, alpha)
            p_lo, p_hi = _phase_arc(beta, S, q) if A > 0 else (np.nan, np.nan)
        else:
            a_lo = a_hi = p_lo = p_hi = np.nan
        phi = float(np.arctan2(d, c)) if A > 0 else np.nan
        half = (p_hi - p_lo) / 2 if np.isfinite(p_lo) else np.nan
        peak = (t0 + pd.Timedelta(days=(phi / (2 * np.pi) % 1.0) * Pd)
                if np.isfinite(phi) else pd.NaT)
        rows[P] = {"amplitude": A, "amp_lo": a_lo, "amp_hi": a_hi,
                   "wald_chi2": W, "p": float(stats.chi2.sf(W, 2)) if np.isfinite(W) else np.nan,
                   "phase_deg": np.degrees(phi),
                   "phase_lo_deg": np.degrees(p_lo), "phase_hi_deg": np.degrees(p_hi),
                   "phase_se_deg": np.degrees(half) / q,
                   "peak_days_se": half / q / (2 * np.pi) * Pd, "first_peak": peak,
                   "peak_day_of_year": (peak.dayofyear if abs(Pd - 365.25) < 1
                                        and peak is not pd.NaT else np.nan)}
    return pd.DataFrame(rows).T


def robust_trend(s, freq="1D", harmonics=("365.25D",), steps=(), log=False, c=1.345,
                 lags="auto", prewhiten=True, agg="median", slope_changes=(), recoveries=(),
                 tau_bounds=None):
    """Robust linear trend with seasonal terms, steps, slope changes and recoveries.

    Steps known in advance, slope changes and post-event recoveries; Huber
    (1964) regression.

    Fits, on the *freq* aggregates of *s* (*agg*), y(t) = a + b·t
    + Σ_P [c_P cos(2πt/P) + d_P sin(2πt/P)] + Σ_s e_s·1(t ≥ s)
    + Σ_h b_h·(t − h)·1(t ≥ h) + Σ_r g_r·R(t − r) by a Huber
    M-estimator (*c* = 1.345: 95 % efficiency for Gaussian noise; outliers
    such as earthquakes or glitches are downweighted, not removed). *harmonics*:
    periods (pandas offsets) of the sinusoids, e.g. ``("365.25D", "182.625D")``
    or ``("1D",)`` with hourly *freq*; *steps*: dates of known level changes
    (instrument change, re-installation); *slope_changes*: dates where the
    slope changes by b_h (hinges; the slope after is b + b_h). *log*: fit
    log10 of the values.

    *recoveries*: post-event healing, items ``time``, ``(time, kind)`` or
    ``(time, kind, tau)``; R = 1 at the event, decaying to 0:
    ``"exp"``, e^{−Δt/τ}; ``"log"``, [E1(Δt/τmax) − E1(Δt/τmin)] /
    ln(τmax/τmin) (Snieder et al. 2017), *tau* = (τmin, τmax). A recovery
    is the transient part of a drop: add the date to *steps* for a permanent
    part (drop = step + recovery amplitude). τ (days) fixed, or searched
    (None; log: (τmin, None), τmin default one *freq* step) on a log grid
    within *tau_bounds* = ``(lo, hi)`` (days or offsets; default 30 *freq*
    steps to the record length; give the moving-stack length as *lo* when
    longer: shorter τ are not resolved; below 30 samples the recovery rests
    on a few values and its intervals are too narrow: warning), by
    coordinate descent on the Huber loss.
    Interval of a searched τ: robust likelihood ratio 2 ΔL · mean ψ′ / mean ψ²
    (Schrader & Hettmansperger 1980), divided by the HAC/iid variance ratio
    of the recovery amplitude (autocorrelation), below χ²₁(95 %) = 3.84; NaN
    bound: open at the grid end. ``ci_lo``/``ci_hi``/``p`` of the other terms
    are conditional on τ (coverage 63–86 % for the step and slope in
    simulations); ``ci_lo_tau``/``ci_hi_tau``/``p_tau``: their union (largest
    p) over the τ interval, an open end extended to *tau_bounds* (τ not
    identified: warning, ``identified`` False); coverage 0.97–0.99 (Berger &
    Boos 1994). When a τ is searched the top-level ``ci95`` and ``p`` are
    these, and ``se`` is NaN (``se_cond``: conditional on τ).
    ``tau_sensitivity`` gives step, amplitude and drop for 5 τ across the
    bounds. The ``p`` of a recovery amplitude with τ searched is not a test
    of whether a recovery exists (τ is chosen from the data).
    When τ is long or not identified, the step and the recovery amplitude
    trade off (both intervals wide) but their sum, the drop at the event, does
    not: ``drop`` (needs the date in *steps*), with its interval over τ.

    Standard errors: sandwich covariance of the M-estimator with a long-run
    variance of the scores ψ(r/σ)·x: Bartlett kernel (Newey & West 1987) after
    AR(1) prewhitening of the scores (*prewhiten*, Andrews & Monahan 1992);
    *lags* in *freq* steps: ``"auto"``, the AR(1) plug-in bandwidth of
    Andrews (1991); ``"nw94"``, ⌊4 (T/100)^{2/9}⌋ (Newey & West 1994); or a
    number. Asymptotically robust to heteroscedasticity and autocorrelation;
    the t(n − p) interval is a small-sample heuristic (coverage in
    simulations: see the guide).

    Steps act from the first *freq* bin that starts at or after the step time.
    A harmonic needs a record longer than its period (error otherwise).

    :returns: dict ``slope_per_day`` (per year: ``× 365.25``; before any slope
        change), ``ci95``, ``se``, ``se_cond``, ``p`` (slope = 0), ``n``, ``lags``, ``rho``
        (prewhitening coefficient), ``scale``, ``coef``
        (DataFrame: ``estimate``, ``se``, ``ci_lo``, ``ci_hi``, ``p``,
        ``ci_lo_tau``, ``ci_hi_tau``, ``p_tau`` per term), ``recoveries`` (DataFrame per recovery: ``time``, ``kind``, ``tau``
        (exp τ, log τmax), ``tau_min``, ``tau_lo``, ``tau_hi``, ``at_edge``,
        ``corr_slope``: correlation of the amplitude and slope estimates;
        ``drop``, ``drop_lo``, ``drop_hi``: step + amplitude, when the
        date is also a step; ``identified``: τ interval closed;
        ``p_present``, ``sup_score``: test of a recovery at all (sup-score
        over the τ grid, Davies 1987 bound): a small p shows a recovery, a
        large one does not exclude it on a moving stack (a clear healing is
        found in 100 % of 1-day series, 0 % of 10- and 30-day stacks: test
        the 1-day stack); warnings at
        the grid edge, ``|corr| > 0.9``, log τmax ≥ record),
        ``tau_sensitivity`` (DataFrame indexed by recovery and τ: ``step``,
        ``amplitude``, ``drop``), ``harmonics`` (DataFrame per period:
        ``amplitude`` with ``amp_lo``/``amp_hi``, ``phase_deg`` and
        ``phase_se_deg``, ``first_peak`` (date of the first maximum),
        ``peak_days_se``, ``peak_day_of_year`` for the annual term; from the
        HAC covariance, amplitude interval by profile likelihood, phase
        interval by test inversion (Fieller type); the amplitude is biased up when it is
        close to its standard error),
        ``fit`` (DataFrame: ``observed``, ``trend`` (a + b·t + slope changes),
        ``seasonal``, ``steps``, ``recoveries``, ``fitted``, ``resid``,
        ``weight``: Huber weight, < 1 for downweighted values).
    """
    from scipy import stats
    s = as_series(s)
    d = s.resample(freq).agg(agg).dropna() if freq else s.dropna()
    if log:
        bad = int((d <= 0).sum())
        if bad:
            warnings.warn(f"robust_trend: log=True drops {bad} values ≤ 0", stacklevel=2)
        d = np.log10(d[d > 0])
    step = pd.Timedelta(freq) if freq else d.index.to_series().diff().median()
    step_days = step / pd.Timedelta("1D")
    pos = np.rint(((d.index - d.index[0]) / step).values).astype(np.int64)
    tday = ((d.index - d.index[0]) / pd.Timedelta("1D")).values
    span = tday[-1] if len(tday) else 0.0
    y = d.values.astype(float)
    recs = _parse_recoveries(recoveries, step_days)
    free = [j for j, (_, kind, tau) in enumerate(recs)
            if tau is None or (kind == "log" and tau[1] is None)]
    bounds = _tau_bounds(tau_bounds, step_days, span) if free else None
    grids = {j: _tau_grid(recs[j][1], recs[j][2], *bounds) for j in free}
    X, names, groups = _trend_design(d, tday, harmonics, steps, slope_changes,
                                     [[st, k, (1.0 if tau is None else tau) if k == "exp"
                                       else (tau[0], tau[1] or 2 * tau[0])]
                                      for st, k, tau in recs])
    n, p = X.shape
    if n < p + 5:
        raise ValueError(f"robust_trend: {n} values for {p} terms")
    if np.linalg.matrix_rank(X) < p:
        raise ValueError("robust_trend: terms not identifiable (a step, slope change or "
                         "recovery outside the data?)")
    resid = _fit_taus(d, tday, y, harmonics, steps, slope_changes, recs, free, grids, c) \
        if free else {}
    X, names, groups = _trend_design(d, tday, harmonics, steps, slope_changes, recs)
    beta, sig, r, w = _huber_irls(X, y, c)
    cov, lags, rho = _hac_cov(X, r, sig, c, pos, lags, prewhiten)
    se = np.sqrt(np.clip(np.diag(cov), 0, None))
    df = n - p
    q = stats.t.ppf(0.975, df)
    with np.errstate(divide="ignore", invalid="ignore"):
        pv = 2 * stats.t.sf(np.abs(beta / se), df)
    coef = pd.DataFrame({"estimate": beta, "se": se, "ci_lo": beta - q * se,
                         "ci_hi": beta + q * se, "p": pv}, index=names)
    part = {g: np.zeros(n) for g in ("trend", "seasonal", "steps", "recoveries")}
    for j, g in enumerate(groups):
        part[g] += X[:, j] * beta[j]
    fit = pd.DataFrame({"observed": y, **part, "fitted": X @ beta, "resid": r, "weight": w},
                       index=d.index)
    rtab = (_tau_table(recs, free, grids, resid, X, r, sig, c, pos, cov, names, span)
            if recs else pd.DataFrame())
    coef["ci_lo_tau"], coef["ci_hi_tau"] = coef["ci_lo"].values, coef["ci_hi"].values
    coef["p_tau"] = coef["p"].values
    if recs:
        rtab["drop"], rtab["drop_lo"], rtab["drop_hi"] = np.nan, np.nan, np.nan
        _drop_update(rtab, recs, names, beta, cov, q, first=True)
    ctx = (d, tday, y, harmonics, steps, slope_changes, c, pos, lags, prewhiten)
    for j in range(len(recs)):
        grid = grids[j] if j in free else [recs[j][2]]
        rtab.loc[rtab.index[j], ["p_present", "sup_score"]] = _presence_p(
            ctx, [list(x) for x in recs], j, grid)[:2]
    sens = _tau_uncertainty(ctx, recs, free, grids, rtab, coef, q, bounds, df) if free \
        else pd.DataFrame()
    b = coef.loc["slope_per_day"]
    if rho >= 0.92 and not _ma_length(r):
        warnings.warn(f"robust_trend: persistent residuals (lag-1 autocorrelation {rho:.2f}): "
                      f"intervals too narrow; on two years of such noise 15–25 % of the "
                      f"slopes and seasonal terms have p < 0.05 by chance", stacklevel=2)
    if _slow_under_noise(r):
        _warn_slow("robust_trend", freq)
    if free:       # τ searched: intervals and p over the τ set, no single se
        ci95, p_out, se_out = (float(b["ci_lo_tau"]), float(b["ci_hi_tau"])), float(b["p_tau"]), np.nan
    else:
        ci95, p_out, se_out = (float(b["ci_lo"]), float(b["ci_hi"])), float(b["p"]), float(b["se"])
    return {"slope_per_day": float(b["estimate"]), "ci95": ci95,
            "se": se_out, "se_cond": float(b["se"]), "p": p_out, "n": n, "lags": int(lags),
            "rho": float(rho), "scale": sig, "coef": coef, "recoveries": rtab,
            "tau_sensitivity": sens,
            "harmonics": _harmonics_table(coef, cov, names, harmonics, d.index[0], q),
            "fit": fit, "log": bool(log)}

# --- change points of the mean ---

def _segment(y, pen, min_size):
    """Optimal partitioning of *y* for changes of the mean.

    L2 cost, penalty *pen* per segment, segments of at least *min_size*. Exact:
    the result PELT (Killick et al. 2012) prunes its way to, without pruning
    (O(n²), vectorised; fine for daily series of decades). *y* may be (n, d):
    changes of a d-dimensional mean, cost summed over d. Returns the indices
    where new segments start.
    """
    y = np.asarray(y, float)
    y2 = y.reshape(len(y), -1)                    # (n, d): d-dimensional means
    n = len(y2)
    c1 = np.vstack([np.zeros((1, y2.shape[1])), np.cumsum(y2, axis=0)])
    c2 = np.concatenate([[0.0], np.cumsum((y2 * y2).sum(axis=1))])
    F = np.full(n + 1, np.inf)
    F[0] = -pen
    last = np.zeros(n + 1, int)
    for t in range(min_size, n + 1):
        s_ = np.arange(0, t - min_size + 1)
        ok = np.isfinite(F[s_])
        if not ok.any():
            continue
        s_ = s_[ok]
        m = t - s_
        cost = c2[t] - c2[s_] - ((c1[t] - c1[s_]) ** 2).sum(axis=1) / m
        v = F[s_] + cost + pen
        k = int(np.argmin(v))
        F[t], last[t] = v[k], s_[k]
    if not np.isfinite(F[n]):
        return []
    bk, t = [], n
    while t > 0:
        t = last[t]
        if t > 0:
            bk.append(int(t))
    return sorted(bk)


def change_points(s, freq="1D", log=False, penalty="bic", min_size=7, method="pelt",
                  deseason="weekday"):
    """Changes of the mean level of *s* (on *freq* medians).

    ``method="pelt"``: the optimal partition with an L2 cost and a penalty per
    break (the PELT objective, Killick et al. 2012; solved exactly, NumPy only);
    ``method="ruptures"``: :class:`ruptures.Pelt` (Truong et al. 2020) if
    installed. *penalty*: ``"bic"``, or a number. ``"bic"`` scales the
    penalty by the long-run variance of the noise, so that persistent series
    and moving stacks (MSNoise dv/v) do not make spurious breaks: a first,
    deliberately liberal segmentation (AR(1) from the first differences, φ ≤
    0.8: penalty 2 σ² (1 + φ)/(1 − φ) ln n), then up to five passes with
    penalty 2.5 L ln n, L the long-run variance of the residuals about the
    segment means (Bartlett kernel after AR(1) prewhitening, as in
    :func:`robust_trend`), until the breaks no longer change.

    Measured on two-year daily noise-only series (300 runs): a false break in
    0.3 % (white), 1 % (AR(1) φ 0.9), 7 % (φ 0.95), 1.3 % (30-day moving
    stack) of the series; a 3σ step is found within ±30 days in 93–100 %.
    Limits: one year of φ ≥ 0.95 or of a 30-day moving stack gives 14–20 %
    false-break series (warning when fewer than 15 independent values);
    near a random walk (φ ≥ 0.97) breaks are unreliable (warning). A moving
    stack is detected and reported (break dates late by up to its length).
    Breaks remain candidates: check them.
    *min_size*: shortest segment (in *freq* steps). *deseason*: remove the
    median profile of that group first (``"weekday"``: the weekly cycle of
    daily values, which would otherwise make weekends look like breaks;
    ``None``: keep it). Levels are those of the series without the profile.

    :returns: DataFrame of segments (``start``, ``end``, ``level``, ``n``);
        the breaks are the ``start`` of every segment but the first.
        ``attrs``: ``penalty``, ``lrv``, ``rho``, ``n_eff0`` (independent
        values without breaks), ``iterations``, ``ma_length``.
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
    if method not in ("pelt", "ruptures"):
        raise ValueError(f"change_points: method must be pelt or ruptures, not {method!r}")

    def seg(pen):
        if method == "ruptures":
            import ruptures as rpt
            return rpt.Pelt(model="l2", min_size=min_size, jump=1).fit(y).predict(pen=pen)[:-1]
        return _segment(y, pen, min_size)

    n = len(y)
    lrv0, rho0 = _lrv_prewhitened(y - y.mean())
    n_eff0 = n * np.var(y) / lrv0 if lrv0 > 0 else float(n)
    iters = 0
    if penalty == "bic":
        # pass 0, deliberately liberal: AR(1) from the differences, φ ≤ 0.8
        sig2, r1 = _ar1_from_diff(y)
        bk = seg(2 * sig2 * _inflation(r1) * np.log(n))
        lrv = lrv0
        for iters in range(1, 6):
            lrv = _lrv_prewhitened(_demean_segments(y, bk))[0]
            pen = 2.5 * lrv * np.log(n)
            new = list(seg(pen))
            if new == list(bk):
                break
            bk = new
        else:
            warnings.warn("change_points: the penalty did not converge in 5 passes",
                          stacklevel=2)
    else:
        pen = float(penalty)
        bk = seg(pen)
        lrv = _lrv_prewhitened(_demean_segments(y, bk))[0]
    rho = _lrv_prewhitened(_demean_segments(y, bk))[1]
    if rho >= 0.97:
        warnings.warn("change_points: series close to a random walk: level-shift breaks are "
                      "unreliable", stacklevel=2)
    if n_eff0 < 15:
        warnings.warn(f"change_points: about {n_eff0:.0f} independent values: up to ~20 % of "
                      f"such series show a false break; treat breaks as candidates",
                      stacklevel=2)
    if len(bk) > 1 and _slow_under_noise(y):         # one break: a step looks the same
        _warn_slow("change_points", freq)
    k = _ma_length(y)
    if k:
        warnings.warn(f"change_points: the series looks like a {k}-sample moving stack: break "
                      f"dates can be up to {k} samples late", stacklevel=2)
    edges = [0] + list(bk) + [len(y)]
    rows = []
    for a, b in zip(edges[:-1], edges[1:]):
        lev = float(np.mean(y[a:b]))
        rows.append({"start": d.index[a], "end": d.index[b - 1],
                     "level": 10 ** lev if log else lev, "n": b - a})
    out = pd.DataFrame(rows)
    out.attrs.update(penalty=float(pen), lrv=float(lrv), rho=float(rho),
                     n_eff0=float(n_eff0), iterations=int(iters), ma_length=k)
    return out


def _demean_segments(y, bk):
    """*y* minus the mean of each segment between the breaks *bk*."""
    r = np.asarray(y, float).copy()
    edges = [0] + list(bk) + [len(r)]
    for a, b in zip(edges[:-1], edges[1:]):
        r[a:b] -= r[a:b].mean()
    return r


# spectral

def _ls_grid(k, y, M):
    """Classic Lomb–Scargle power of *y* sampled at integer steps *k*.

    Classic Lomb–Scargle power (as :func:`scipy.signal.lombscargle`) of *y*
    sampled at integer steps *k*, at all frequencies j/M (cycles per step),
    from FFTs of the zero-filled samples and weights: exact, O(M log M).
    """
    yy, w = np.zeros(M), np.zeros(M)
    yy[k], w[k] = y, 1.0
    Fy, Fw = np.fft.fft(yy), np.fft.fft(w)
    YC, YS = Fy.real, -Fy.imag                          # Σ y cos ωt, Σ y sin ωt
    j2 = (2 * np.arange(M)) % M
    C2, S2 = Fw.real[j2], -Fw.imag[j2]                  # Σ cos 2ωt, Σ sin 2ωt
    n = len(y)
    tau2 = np.arctan2(S2, C2)                           # 2ωτ
    c, sn = np.cos(tau2 / 2), np.sin(tau2 / 2)
    R = np.hypot(C2, S2)
    yc, ys = YC * c + YS * sn, YS * c - YC * sn
    cc, ss = (n + R) / 2, (n - R) / 2
    with np.errstate(divide="ignore", invalid="ignore"):
        return 0.5 * (yc ** 2 / cc + np.where(ss > 1e-12 * n, ys ** 2 / ss, 0.0))


def periodogram(s, min_period="2h", max_period="30D", oversample=5, max_freqs=50_000):
    """Lomb–Scargle periodogram of *s* (gaps allowed; Lomb 1976, Scargle 1982).

    Values finer than min(1 h, *min_period*/2) are binned to that first
    (memory, speed; the bin means attenuate, but do not remove, the aliases
    of periods shorter than the bins). The frequency grid is
    uniform with a step of 1/(*oversample* · T) (VanderPlas 2018), so narrow
    peaks of long records are sampled. Regularly sampled series (gaps allowed,
    e.g. after the binning) are computed exactly with FFTs; others directly
    (at most *max_freqs* frequencies, in chunks).

    :returns: normalised power indexed by period in hours (decreasing).
    """
    from scipy.signal import lombscargle
    s = as_series(s).dropna()
    binw = min(pd.Timedelta("1h"), pd.Timedelta(min_period) / 2)
    if len(s) > 1 and s.index.to_series().diff().median() < binw:
        s = s.resample(binw).mean().dropna()
    if len(s) < 10:
        raise ValueError("periodogram: fewer than ten samples")
    t = ((s.index - s.index[0]) / pd.Timedelta("1h")).values
    y = s.values - s.values.mean()
    p0 = pd.Timedelta(min_period) / pd.Timedelta("1h")
    p1 = pd.Timedelta(max_period) / pd.Timedelta("1h")
    T = max(t[-1] - t[0], p1)
    dt = np.median(np.diff(t))
    k = np.rint(t / dt).astype(np.int64) if dt > 0 else None
    if k is not None and np.allclose(k * dt, t, rtol=0, atol=1e-6 * dt) and k[-1] < 5e7:
        M = int(np.ceil(oversample * max(k[-1] + 1, p1 / dt)))
        M = 1 << int(np.ceil(np.log2(M)))              # FFT-friendly, finer grid
        f = np.arange(M) / (M * dt)                     # cycles per hour
        sel = (f >= 1.0 / p1) & (f <= 1.0 / p0)
        pw = _ls_grid(k, y, M)[sel] * 2 / np.dot(y, y)  # normalize=True
        f = f[sel]
        return pd.Series(pw, index=pd.Index(1.0 / f, name="period_h"), name="power")
    df = 1.0 / (oversample * T)
    f = np.arange(1.0 / p1, 1.0 / p0 + df / 2, df)
    if len(f) > max_freqs:
        f = np.linspace(1.0 / p1, 1.0 / p0, max_freqs)
    chunk = max(1, int(2e6 // max(len(t), 1)))
    pw = np.concatenate([lombscargle(t, y, 2 * np.pi * f[i:i + chunk], normalize=True)
                         for i in range(0, len(f), chunk)])
    return pd.Series(pw, index=pd.Index(1.0 / f, name="period_h"), name="power")


# relations between two series

def align(x, y, freq="1h", agg="mean") -> pd.DataFrame:
    """*x* and *y* on a common regular grid.

    ``x``, ``y`` columns, NaN kept, gaps included: shifts by one row are shifts
    by *freq*.
    """
    x, y = as_series(x), as_series(y)
    df = pd.DataFrame({"x": x.resample(freq).agg(agg), "y": y.resample(freq).agg(agg)})
    if len(df):
        df = df.reindex(pd.date_range(df.index[0], df.index[-1], freq=freq))
    return df


def lagged_correlation(x, y, max_lag="7D", freq="1h") -> pd.Series:
    """Pearson r between *y* (t) and *x* (t − lag), for lags in ±*max_lag*.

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
    """Best lag (largest absolute r), then the least-squares fit y = a + b·x(t − lag).

    Returns a dict (``lag``, ``r``, ``slope``, ``intercept``, ``r2``, ``n``,
    ``n_eff``, ``p``). ``n_eff`` corrects n for the lag-1 autocorrelation of both
    series (Bretherton et al. 1999); ``p`` uses it and is multiplied by the
    number of lags tried (Bonferroni, at most 1): conservative, approximate.
    Smooth series correlate by chance, and so do series sharing a cycle (two
    daily cycles always correlate: remove it first, e.g. with :func:`decompose`):
    check that the lag makes physical sense.
    """
    from scipy import stats
    lc = lagged_correlation(x, y, max_lag, freq)
    if lc.isna().all():
        raise ValueError("lag_regression: x and y do not overlap")
    lag = lc.abs().idxmax()
    df = align(x, y, freq)
    a = df["x"].shift(int(lag / pd.Timedelta(freq)))
    m = a.notna() & df["y"].notna()
    fit = stats.linregress(a[m].values, df["y"][m].values)
    n = int(m.sum())
    rx, ry = _r1(a[m].values), _r1(df["y"][m].values)
    n_eff = min(max(3.0, n * (1 - rx * ry) / (1 + rx * ry)), n)
    r = float(fit.rvalue)
    tstat = r * np.sqrt((n_eff - 2) / max(1e-12, 1 - r * r))
    p = min(1.0, 2 * stats.t.sf(abs(tstat), n_eff - 2) * len(lc))
    return {"lag": lag, "r": r, "slope": float(fit.slope), "intercept": float(fit.intercept),
            "r2": r * r, "n": n, "n_eff": float(n_eff), "p": float(p)}


def granger(x, y, freq="1D", step="auto", max_lag=10, lags="bic") -> dict:
    """Does *x* help predict *y*? Granger (1969) test, Toda–Yamamoto form.

    *y* is regressed (OLS, levels) on a constant and p + 1 lags of itself
    and of *x*; the F (Wald) test of the first p lags of *x* is valid for
    stationary and for integrated series alike (Toda & Yamamoto 1995: one
    extra lag, d_max = 1), so the series are not differenced. *lags*:
    ``"bic"`` (p minimising n ln(RSS/n) + k ln n, p ≤ min(*max_lag*,
    n/10)) or a number.

    Moving stacks (MSNoise dv/v, smoothed series) overlap: consecutive
    values share data and the test rejects too often (10–18 % at 5 % for
    independent 30-day stacks; also with BIC lags or HAC). *step*:
    ``"auto"`` detects a moving average (k samples, from the differences)
    and tests every k-th sample (warning). The detection takes a strong daily
    or weekly cycle for a stack, and misses a stack under a strong season:
    give the number when you know it. Average *x* over the stack length
    first, or most of it is not used. A number: test every *step*-th
    sample (give the stack length in *freq* steps); 1: all. Lags shorter
    than the stack cannot be tested. Ljung–Box p of the residuals
    (``lb_p``): below 0.01 (warning) the p is unreliable.

    A small p is predictive information, not proof of physical causation
    (a common driver, e.g. a season, gives the same result). ``freq=None``:
    the rows as they are (lags are rows: regular series without gaps).

    :returns: dict ``lag`` (p), ``F``, ``p``, ``n``, ``step``, ``lb_p``,
        ``df`` (numerator, denominator).
    """
    from scipy import stats
    df = align(x, y, freq) if freq else pd.DataFrame({"x": as_series(x), "y": as_series(y)})
    if step == "auto":
        ok = df.dropna()
        ks = [_ma_length(ok[c].values) for c in ("x", "y")] if len(ok) > 20 else [None]
        step = max([k for k in ks if k] or [1])
        if step > 1:
            warnings.warn(f"granger: moving stack of ≈{step} samples detected: testing every "
                          f"{step}-th sample", stacklevel=2)
    step = int(step)
    df = df.iloc[::step]
    n_all = int(df.dropna().shape[0])
    P = max(1, min(int(max_lag), n_all // 10))

    def design(p, start):
        cols = {"Y": df["y"]}
        for k in range(1, p + 2):          # p + 1 lags (Toda–Yamamoto, d_max = 1)
            cols[f"y{k}"] = df["y"].shift(k)
            cols[f"x{k}"] = df["x"].shift(k)
        M = pd.DataFrame(cols).iloc[start:].dropna()
        X = np.column_stack([np.ones(len(M))]
                            + [M[f"y{k}"].values for k in range(1, p + 2)]
                            + [M[f"x{k}"].values for k in range(1, p + 2)])
        return M["Y"].values, X

    if lags == "bic":
        best = None
        for p in range(1, P + 1):
            Y, X = design(p, P + 1)
            if len(Y) <= X.shape[1] + 2:
                break
            rss = np.sum((Y - X @ np.linalg.lstsq(X, Y, rcond=None)[0]) ** 2)
            bic = len(Y) * np.log(rss / len(Y)) + X.shape[1] * np.log(len(Y))
            if best is None or bic < best[0]:
                best = (bic, p)
        if best is None:
            raise ValueError("granger: too few values")
        p = best[1]
    else:
        p = int(lags)
    Y, X = design(p, 0)
    n, kx = X.shape
    if n <= kx + 2:
        raise ValueError("granger: too few values")
    beta = np.linalg.lstsq(X, Y, rcond=None)[0]
    res = Y - X @ beta
    s2 = res @ res / (n - kx)
    idx = [1 + (p + 1) + j for j in range(p)]          # x lags 1..p (not the extra one)
    cov = s2 * np.linalg.pinv(X.T @ X)
    b = beta[idx]
    W = float(b @ np.linalg.solve(cov[np.ix_(idx, idx)], b))
    F = W / p
    h = max(1, min(2 * p + 10, n // 5))
    r = res - res.mean()
    ac = np.array([r[k:] @ r[:-k] for k in range(1, h + 1)]) / (r @ r)
    Q = n * (n + 2) * np.sum(ac ** 2 / (n - np.arange(1, h + 1)))
    lb_p = float(stats.chi2.sf(Q, h))
    if lb_p < 0.01:
        warnings.warn("granger: residuals not white (Ljung–Box p < 0.01): the p is unreliable",
                      stacklevel=2)
    if n < 30:
        warnings.warn(f"granger: {n} values: low power", stacklevel=2)
    return {"lag": p, "F": float(F), "p": float(stats.f.sf(F, p, n - kx)), "n": n,
            "step": step, "lb_p": lb_p, "df": (p, n - kx)}


def hysteresis(x, y, by="month", freq="auto"):
    """Mean cycle of *x* and *y* per *by* group, its loop area and lag.

    *by*: ``month`` or ``week`` (annual, ISO week 53 is a partial group) or
    ``hour`` (daily). Loop area: shoelace, in units of x·y (sign: +
    anticlockwise). Lag of *y* behind *x* on that cycle, in groups: the
    largest cross-correlation in absolute value, so that a *y* that falls
    when *x* rises (dv/v against groundwater) gets its own delay. The
    correlation there is in ``cycle.attrs["r"]``. On a pure sinusoid −r at
    lag L and +r at L plus half a cycle are the same thing: the shorter lag
    is given.

    :returns: ``(cycle DataFrame [x, y], area, lag)``.
    """
    if freq == "auto":
        freq = "1h" if by in ("hour", "halfhour") else "1D"
    df = align(x, y, freq).dropna()
    g = groups(df.index, by).values
    cyc = df.groupby(g).mean().sort_index()
    if len(cyc) < 3:
        raise ValueError(f"hysteresis: fewer than three {by} groups (freq={freq!r} too coarse?)")
    xs, ys = cyc["x"].values, cyc["y"].values
    area = 0.5 * float(np.sum(xs * np.roll(ys, -1) - np.roll(xs, -1) * ys))
    xa, ya = xs - xs.mean(), ys - ys.mean()
    n = len(xa)
    norm = np.sqrt((xa @ xa) * (ya @ ya)) or 1.0
    cc = np.array([np.dot(xa, np.roll(ya, -k)) for k in range(n)]) / norm
    best = [(k - n if k > n // 2 else k) for k in (int(np.argmax(cc)), int(np.argmin(cc)))]
    pos, neg = cc.max(), -cc.min()
    if abs(pos - neg) < 0.05 * max(pos, neg):       # same peak half a cycle apart
        lag = min(best, key=abs)
    else:
        lag = best[0] if pos > neg else best[1]
    cyc.attrs["r"] = float(cc[lag])
    return cyc, area, lag



# angles (directions, axes): msnoise.core.tsa_circular
from .tsa_circular import *  # noqa: E402,F401,F403


def __getattr__(name):
    # tsa_circular imported first: the star import above ran on a partly
    # initialised module and copied nothing; resolve on access instead.
    from . import tsa_circular
    if name in tsa_circular.__all__:
        return getattr(tsa_circular, name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
