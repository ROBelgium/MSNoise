"""Window quality control: windows much louder (or quieter) than usual.

One power per window and component (the zero lag of a windowed
autocorrelation, or the mean PSD power in a band), compared with two
references:

- its neighbours of the same component **that day** (running median over
  ±2 h): transients (earthquakes, spikes, a passing truck), flagged by the
  robust rule of :func:`msnoise.core.hvsr.reject_transients` (a daily
  cycle of the noise level is not a transient); ``ratio_day`` is the power
  over the day's median, for reading;
- the median of the same component **over the whole period**: days or weeks
  that are wrong as a whole (gain change, clipping, a channel swap, a dead
  channel), which a daily median does not see, ``ratio_all``.

A window is flagged as a transient (score above *k_day*, see above) or when
``ratio_all > k_all`` or ``ratio_all < 1 / k_all`` (on any component). Use the list to look at the raw
data before excluding anything: :func:`daily_summary` gives the days to check.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

__all__ = ["ac_power_day", "psd_power_day", "flag_windows", "daily_summary"]


def ac_power_day(args):
    """Zero lag of the windowed autocorrelations of one day, per component.

    *args*: ``(root, cc_lineage, filter_step, station, comps, day, win)``;
    *win*: window length (s): the files label each window with its end, the
    powers with its start (as the PSD windows).

    :returns: DataFrame (window times × components) or ``None``.
    """
    root, cc_lineage, filter_step, station, comps, day, win = args
    from .io import xr_get_ccf_all
    cols = {}
    for c in comps:
        try:
            w = xr_get_ccf_all(root, cc_lineage, filter_step, station, station, c, day)
        except (FileNotFoundError, KeyError, OSError):
            continue
        zero_lag = w.values[:, w.shape[1] // 2]
        cols[c] = pd.Series(zero_lag, index=pd.DatetimeIndex(w.times.values)
                            - pd.Timedelta(seconds=win))
    return pd.DataFrame(cols) if cols else None


def psd_power_day(args):
    """Mean linear power of the PSD windows of one day in a band, per channel.

    *args*: ``(root, lineage, step_name, seeds, day, (fmin, fmax))``.

    :returns: DataFrame (window times × seed ids) or ``None``.
    """
    root, lineage, step_name, seeds, day, band = args
    from .io import xr_load_psd
    cols = {}
    for sid in seeds:
        ds = xr_load_psd(root, lineage, step_name, sid, day)
        if ds is None:
            continue
        with ds:
            db = ds["PSD"].load()
        freqs = 1.0 / db["periods"].values
        in_band = (freqs >= band[0]) & (freqs <= band[1])
        power = 10 ** (db.values[:, in_band] / 10)                  # dB → linear power
        cols[sid] = pd.Series(np.nanmean(power, axis=1),
                              index=pd.DatetimeIndex(db.times.values))
    return pd.DataFrame(cols) if cols else None


def flag_windows(power, k_day=3.0, k_all=100.0):
    """Windows whose power is far from the usual level.

    :param power: DataFrame (window times × components) of window powers.
    :param k_day: transient threshold, in robust standard deviations of
        log power above the running median of the neighbours (±2 h), with
        the power also > 2 × that median.
    :param k_all: flag above *k_all* × or below 1 / *k_all* × the component's
        median over the whole period.
    :returns: DataFrame, one row per flagged window and component:
        ``time``, ``component``, ``power``, ``ratio_day``, ``ratio_all``,
        ``reason`` (``transient``, ``loud period``, ``quiet period``).
    """
    p = power.astype(float)
    day_median = p.groupby(p.index.floor("1D")).transform("median")
    ratio_day = p / day_median
    ratio_all = p / p.median()
    rows = []
    from .hvsr import reject_transients
    transient = pd.DataFrame(False, index=p.index, columns=p.columns)
    for _day, sub in p.groupby(p.index.floor("1D")):
        for comp in p.columns:
            v = sub[comp].values
            ok = np.isfinite(v) & (v > 0)
            if ok.sum() >= 3:
                kept = reject_transients(v[ok], k_day, times=sub.index[ok])
                transient.loc[sub.index[ok][~kept], comp] = True
    for comp in p.columns:
        checks = (("transient", transient[comp]),
                  ("loud period", ratio_all[comp] > k_all),
                  ("quiet period", ratio_all[comp] < 1.0 / k_all))
        for reason, mask in checks:
            for t in p.index[mask.fillna(False).values]:
                rows.append({"time": t, "component": comp, "power": p.at[t, comp],
                             "ratio_day": ratio_day.at[t, comp],
                             "ratio_all": ratio_all.at[t, comp], "reason": reason})
    cols = ["time", "component", "power", "ratio_day", "ratio_all", "reason"]
    return pd.DataFrame(rows, columns=cols).sort_values(["time", "component"],
                                                        ignore_index=True)


def daily_summary(power, flags):
    """Per day: windows, flagged windows and their distance from the median.

    Flagged on any component; the distance from the period median as
    ``max_ratio_all``, ``min_ratio_all``.

    :returns: DataFrame indexed by day, days with at least one flag only,
        farthest from normal (either way, in decades) first.
    """
    cols = ["windows", "flagged", "max_ratio_all", "min_ratio_all", "reasons"]
    if flags.empty:
        return pd.DataFrame(columns=cols)
    n = power.groupby(power.index.floor("1D")).size().rename("windows")
    f = flags.assign(day=flags["time"].dt.floor("1D"))
    per_day = f.groupby("day").agg(
        flagged=("time", "nunique"), max_ratio_all=("ratio_all", "max"),
        min_ratio_all=("ratio_all", "min"),
        reasons=("reason", lambda r: ", ".join(sorted(set(r)))))
    out = per_day.join(n, how="left")[cols]
    decades = np.maximum(np.log10(out["max_ratio_all"]), -np.log10(out["min_ratio_all"]))
    return out.loc[decades.sort_values(ascending=False).index]
