r"""Plot: time-series analysis of one series (noise level, RSAM, ratio, dv/v)
--------------------------------------------------------------------------

Generic plots of :doc:`/tsa`, for any :class:`pandas.Series` with a
DatetimeIndex (or a 1-D xarray DataArray along ``times``): PSD RMS of a band,
RSAM, DSAR, SARA, an envelope, dv/v… The SeismoRMS plots of
:footcite:t:`Lecocq2020` (clock plot, hour map, grid map, daily curves) and
seasonal distributions, calendar, decomposition, breaks, periodogram,
change from a baseline, hysteresis and lagged correlation.

.. code-block:: python

    from msnoise.plots import tsa as tp
    s = r.get_rsam("CI.JRC2..BHZ", "1-5", window="10min").to_series()
    tp.clockplot(s, time_zone="America/Los_Angeles")
    tp.seasonal(s, by="hour", split="2019-07-06")

Shared arguments: *time_zone* (hours in local time; the data are UTC),
*freq* / *agg* (binning, ``"auto"``: the data spacing), *scale* and *unit*
(``1e9``, ``"nm"``), *log* (log scale), *day_night* (:class:`DayNightWindow`,
``None``: 07–19 h, ``DayNightWindow(0, 24)``: no shading), *title*, *ax*
(draw into an existing axis where the plot has one), *show*, *outfile*. Each
returns the figure.

.. footbibliography::
"""
from __future__ import annotations

from dataclasses import dataclass

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from ..core import tsa as T
from .theme import ink, paper, tok

__all__ = ["DayNightWindow", "timeseries", "clockplot", "hourmap", "gridmap", "dailyplot",
           "seasonal", "calendar", "decomposition", "breaks", "periodogram", "baseline",
           "hysteresis", "lagcorr", "overview"]


@dataclass
class DayNightWindow:
    """Local daytime hours and the day/night shading of the plots.

    *day_start*–*day_end* in decimal hours, may wrap midnight (22–6).
    ``DayNightWindow(0, 24)``: no shading.
    """

    day_start: float = 7.0
    day_end: float = 19.0
    day_color: str = None              # None: the theme's "day" / "night" tokens
    night_color: str = None
    day_alpha: float = 0.15
    night_alpha: float = 0.12

    def __post_init__(self) -> None:
        if not 0.0 <= self.day_start < 24.0:
            raise ValueError(f"day_start must be in [0, 24), got {self.day_start}")
        if not 0.0 < self.day_end <= 24.0:
            raise ValueError(f"day_end must be in (0, 24], got {self.day_end}")

    @property
    def day_label(self) -> str:
        """``'7–19 h'``."""
        return f"{self.day_start:.4g}–{self.day_end:.4g} h"

    @property
    def off(self) -> bool:
        return self.day_start == 0 and self.day_end == 24

    def _spans(self):
        """``[(h0, h1, is_day)]`` covering 0–24 h."""
        a, b = self.day_start, self.day_end
        if a < b:
            return [(0, a, False), (a, b, True), (b, 24, False)]
        return [(0, b, True), (b, a, False), (a, 24, True)]

    def _shade(self, fn):
        if self.off:
            return
        for h0, h1, day in self._spans():
            if h1 > h0:
                fn(h0, h1, (self.day_color or tok("day")) if day else (self.night_color or tok("night")),
                   self.day_alpha if day else self.night_alpha)

    def shade_hour_axis(self, ax, axis="x") -> None:
        """Shade day and night on an hour-of-day axis (0–24)."""
        span = ax.axvspan if axis == "x" else ax.axhspan
        self._shade(lambda h0, h1, c, a: span(h0, h1, color=c, alpha=a, zorder=-10, lw=0))

    # names of the previous API (msnoise.plots.psd_rms)
    def shade_cartesian_hour(self, ax) -> None:
        self.shade_hour_axis(ax, "y")

    def shade_cartesian_time(self, ax, x_min, x_max) -> None:
        """Shade the nights on a calendar time axis."""
        if self.off:
            return
        day = pd.Timestamp(x_min).normalize()
        while day <= pd.Timestamp(x_max):
            for h0, h1, isday in self._spans():
                if not isday and h1 > h0:
                    ax.axvspan(day + pd.Timedelta(hours=h0), day + pd.Timedelta(hours=h1),
                               color=self.night_color or tok("night"), alpha=self.night_alpha, zorder=-10, lw=0)
            day += pd.Timedelta("1D")

    def shade_polar(self, ax, rmin: float, rmax: float) -> None:
        """Shade the night sectors of a 24-h polar axis."""
        if self.off:
            return
        for h0, h1, isday in self._spans():
            if not isday and h1 > h0:
                th = np.linspace(2 * np.pi * h0 / 24, 2 * np.pi * h1 / 24, 60)
                ax.fill_between(th, rmin, rmax, color=self.night_color or tok("night"),
                                alpha=self.night_alpha, zorder=-5, lw=0)


DEFAULT_DAY_NIGHT = DayNightWindow()


# helpers

def _prep(s, time_zone="UTC", freq="auto", agg="mean", scale=1.0):
    return T.to_local(s, time_zone, freq, agg) * scale


def _label(s, unit):
    n = getattr(s, "name", None) or "value"
    return f"{n} [{unit}]" if unit else str(n)


def _finish(fig, title, show, outfile):
    if title:
        fig.suptitle(title)
    if outfile:
        fig.savefig(outfile, bbox_inches="tight", facecolor=paper())
    if show:
        plt.show()
    return fig


def _new(ax, **kw):
    if ax is not None:
        return ax.figure, ax
    return plt.subplots(**kw)


def _split(v, split):
    """``(before, from)`` *split*: strictly before / at or after the timestamp."""
    t = pd.Timestamp(split)
    return v[v.index < t], v[v.index >= t]


def _dnw(day_night):
    return DEFAULT_DAY_NIGHT if day_night is None else day_night


def _polar_hours(ax):
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    ax.set_xticks(np.linspace(0, 2 * np.pi, 24, endpoint=False))
    ax.set_xticklabels([f"{h}" for h in range(24)])


def _annotate(ax, annotations):
    for i, (t, lab) in enumerate((annotations or {}).items()):
        ax.axvline(pd.Timestamp(t), color=f"C{i + 3}", lw=1.5, ls="--", label=lab)


# plots

def timeseries(s, time_zone="UTC", freq="auto", agg="mean", scale=1.0, unit="", log=False,
               day_night=None, daily_median=True, annotations=None, ax=None, title=None,
               show=False, outfile=None, label=None, shade=True):
    """The series against local time, night shading (records up to 120 days;
    *shade*), the daytime median per day."""
    v = _prep(s, time_zone, freq, agg, scale)
    fig, ax = _new(ax, figsize=(12, 4))
    ax.plot(v.index, v.values, lw=0.6, label=label or (v.name or "series"))
    dnw = _dnw(day_night)
    if daily_median and len(v.dropna()):
        g = T.groups(v.index, "daynight", (dnw.day_start, dnw.day_end)) if not dnw.off else None
        dd = (v[g.values == "day"] if g is not None else v).resample("1D").median()
        a_, b_ = dnw.day_start, dnw.day_end + (24 if dnw.day_end <= dnw.day_start else 0)
        dd.index = dd.index + pd.Timedelta(hours=((a_ + b_) / 2) % 24)
        what = f"daytime median ({dnw.day_label})" if not dnw.off else "daily median"
        ax.plot(dd.index, dd.values, "--", lw=1.2,
                label=f"{label}, {what}" if label else what)
    if shade and len(v) and (v.index.max() - v.index.min()) <= pd.Timedelta("120D"):
        dnw.shade_cartesian_time(ax, v.index.min(), v.index.max())
    _annotate(ax, annotations)
    if log:
        ax.set_yscale("log")
    ax.set_ylabel(_label(s, unit))
    ax.legend(loc="upper left")
    fig.autofmt_xdate()
    return _finish(fig, title, show, outfile)


def _series_color(j):
    """Colour *j* of the theme's colour cycle (wraps around)."""
    import matplotlib as mpl
    colors = mpl.rcParams["axes.prop_cycle"].by_key()["color"]
    return colors[j % len(colors)]


def clockplot(s, time_zone="UTC", freq="auto", agg="mean", scale=1.0, unit="", split=None,
              day_night=None, title=None, show=False, outfile=None):
    """24-hour polar plot of the median per weekday and time of day
    :footcite:p:`Lecocq2020`; two panels before / after *split*."""
    v = _prep(s, time_zone, freq, agg, scale)
    parts = [("", v)] if split is None else list(zip((f"before {split}", f"from {split}"),
                                                    _split(v, split)))
    rmax = float(np.nanpercentile(v.dropna(), 95)) * 1.3 if v.notna().any() else 1
    fig = plt.figure(figsize=(6 * len(parts), 6.2))
    cmap = _series_color
    for k, (lab, p) in enumerate(parts):
        ax = fig.add_subplot(1, len(parts), k + 1, projection="polar")
        tab = T.cycle_table(p, "halfhour", "weekday") if p.notna().any() else pd.DataFrame()
        if tab.empty:
            lab += " — no data"
        for j, d in enumerate(tab.columns):
            y = tab[d].values
            th = 2 * np.pi * tab.index.values / 24
            ax.plot(np.append(th, th[0]), np.append(y, y[0]), color=cmap(j), lw=1.4,
                    label=str(d)[:3], ls="-" if j < 5 else "--")
        _polar_hours(ax)
        ax.set_rmin(0)
        ax.set_rmax(rmax)
        _dnw(day_night).shade_polar(ax, 0, rmax)
        ax.set_title(lab, pad=18)
        if k == len(parts) - 1:
            ax.legend(loc="upper left", bbox_to_anchor=(1.05, 1.0))
    return _finish(fig, title or f"Median per weekday and hour ({time_zone}) — {_label(s, unit)}",
                   show, outfile)


def hourmap(s, time_zone="UTC", freq="auto", agg="mean", scale=1.0, unit="", log=False,
            annotations=None, day_night=None, title=None, show=False, outfile=None):
    """Polar map: radius = days, angle = time of day :footcite:p:`Lecocq2020`;
    up to a year or two (longer: :func:`gridmap`)."""
    from matplotlib.colors import LogNorm
    v = _prep(s, time_zone, freq, agg, scale)
    m = T.day_hour_matrix(v)
    fig = plt.figure(figsize=(7, 8))
    ax = fig.add_subplot(111, projection="polar")
    th = 2 * np.pi * np.append(m.columns.values, 24.0) / 24
    r = np.arange(len(m) + 1)
    vals = m.values
    fin = vals[np.isfinite(vals)]
    lo, hi = (np.percentile(fin, [1, 95]) if fin.size else (0, 1))
    norm = LogNorm(max(lo, fin[fin > 0].min()) if log and (fin > 0).any() else lo, hi) if log else None
    pm = ax.pcolormesh(th, r, vals, rasterized=True, norm=norm,
                       **({} if log else {"vmin": lo, "vmax": hi}))
    _polar_hours(ax)
    ax.set_rorigin(-len(m) / 4)
    ax.set_rmax(len(m))
    ax.grid(color=paper(), alpha=0.5)
    ax.text(np.pi, -len(m) / 4, m.index[0].strftime("%Y-%m-%d"), ha="center", va="center")
    _dnw(day_night).shade_polar(ax, 0, len(m))
    for i, (t, lab) in enumerate((annotations or {}).items()):
        t = pd.Timestamp(t)
        ax.plot(2 * np.pi * (t.hour + t.minute / 60) / 24, (t.normalize() - m.index[0]).days + 0.5,
                "o", color=f"C{i + 3}", mec=ink(), label=lab)
    if annotations:
        ax.legend(loc="lower left", bbox_to_anchor=(0, -0.25))
    fig.colorbar(pm, ax=ax, orientation="horizontal", shrink=0.8, pad=0.08,
                 label=_label(s, unit))
    return _finish(fig, title or f"Hour map ({time_zone}): radius = days from the centre",
                   show, outfile)


def gridmap(s, time_zone="UTC", freq="auto", agg="mean", scale=1.0, unit="", log=False,
            annotations=None, day_night=None, ax=None, title=None, show=False, outfile=None,
            cmap=None, center=None):
    """Grid map: x = date, y = time of day :footcite:p:`Lecocq2020`; any length.
    *center*: diverging colours around this value (e.g. 0 for a change in %)."""
    from matplotlib.colors import LogNorm, TwoSlopeNorm
    v = _prep(s, time_zone, freq, agg, scale)
    m = T.day_hour_matrix(v)
    fig, ax = _new(ax, figsize=(14, 4.5))
    x = np.append(m.index.values, (m.index[-1] + pd.Timedelta("1D")).to_datetime64())
    y = np.append(m.columns.values, 24.0)
    vals = m.values.T
    fin = vals[np.isfinite(vals)]
    lo, hi = (np.percentile(fin, [1, 99]) if fin.size else (0, 1))
    if center is not None:
        a = max(abs(lo - center), abs(hi - center))
        kw = {"norm": TwoSlopeNorm(center, center - a, center + a)}
        cmap = cmap or tok("div")
    elif log and (fin > 0).any():
        kw = {"norm": LogNorm(max(lo, fin[fin > 0].min()), hi)}
    else:
        kw = {"vmin": lo, "vmax": hi}
    cmap = cmap or tok("seq")
    pm = ax.pcolormesh(x, y, vals, rasterized=True, cmap=cmap, **kw)
    ax.set_yticks(range(0, 25, 3))
    ax.set_ylabel(f"time of day ({time_zone})")
    fig.colorbar(pm, ax=ax, pad=0.01, label=_label(s, unit))
    for i, (t, lab) in enumerate((annotations or {}).items()):
        t = pd.Timestamp(t)
        ax.plot(t, t.hour + t.minute / 60, "o", color=f"C{i + 3}", mec=paper(), label=lab)
    if annotations:
        ax.legend(loc="upper right")
    fig.autofmt_xdate()
    return _finish(fig, title, show, outfile)


def dailyplot(s, time_zone="UTC", freq="auto", agg="mean", scale=1.0, unit="", split=None,
              log=False, day_night=None, ax=None, title=None, show=False, outfile=None):
    """Median against time of day, one curve per weekday :footcite:p:`Lecocq2020`;
    dashed from *split*."""
    v = _prep(s, time_zone, freq, agg, scale)
    fig, ax = _new(ax, figsize=(11, 4.5))
    cmap = _series_color
    pre, post = (v, None) if split is None else _split(v, split)
    for part, ls, leg in ((pre, "-", True), (post, "--", False)):
        if part is None or part.dropna().empty:
            continue
        tab = T.cycle_table(part, "halfhour", "weekday")
        for j, d in enumerate(tab.columns):
            ax.plot(tab.index, tab[d], ls=ls, color=cmap(j), lw=1.4,
                    label=(str(d) if leg else None))
    _dnw(day_night).shade_hour_axis(ax, "x")
    ax.set_xlim(0, 24)
    ax.set_xticks(range(0, 25, 3))
    ax.set_xlabel(f"time of day ({time_zone})" + ("" if split is None else f"; dashed: from {split}"))
    ax.set_ylabel(_label(s, unit))
    if log:
        ax.set_yscale("log")
    ax.legend(ncol=4)
    return _finish(fig, title, show, outfile)


_ORDER = {"weekday": T.WEEKDAYS, "month": list(range(1, 13)), "hour": list(range(24)),
          "daynight": ["day", "night"], "weekend": ["weekday", "weekend"]}
_XLABEL = {"hour": "hour of day", "weekday": "", "month": "month", "doy": "day of year",
           "hour_of_week": "hour of the week (Monday 0 h = 0)", "daynight": "", "weekend": ""}


def seasonal(s, by="hour", kind="violin", split=None, time_zone="UTC", freq="auto",
             agg="mean", scale=1.0, unit="", log=False, ax=None, title=None, show=False,
             outfile=None):
    """Distribution of the values per *by* group (``hour``, ``weekday``,
    ``month``, ``hour_of_week``, ``daynight``, ``weekend``): violins with the
    median and quartiles (*kind* ``"violin"``), boxes (``"box"``) or median and
    5–95 % band (``"band"``). *split*: before (left, blue) / from (right,
    orange) a date, side by side."""
    v = _prep(s, time_zone, freq, agg, scale).dropna()
    if log:
        v = v[v > 0]
    fig, ax = _new(ax, figsize=(12 if by in ("hour", "hour_of_week") else 8, 4.2))
    if split is None:
        parts = [(None, v, "C0")]
    else:
        a_, b_ = _split(v, split)
        parts = [(lab, p, c) for lab, p, c in ((f"before {split}", a_, "C0"),
                                                (f"from {split}", b_, "C1")) if len(p)]
    keys = _ORDER.get(by) or sorted(T.groups(v.index, by).unique())
    pos = np.arange(len(keys))
    w = 0.8 / len(parts)
    for k, (lab, p, col) in enumerate(parts):
        g = T.groups(p.index, by)
        data = [np.log10(p.values[(g == key).values]) if log else p.values[(g == key).values]
                for key in keys]
        x = pos + (k - (len(parts) - 1) / 2) * w
        ok = [i for i, d in enumerate(data) if len(d) > 1]
        if not ok:
            continue
        if kind == "violin":
            vp = ax.violinplot([data[i] for i in ok], positions=x[ok], widths=w * 0.95,
                               showextrema=False, showmedians=False)
            for b in vp["bodies"]:
                b.set_facecolor(col)
                b.set_alpha(0.45)
            q = np.array([np.percentile(data[i], [25, 50, 75]) for i in ok])
            ax.vlines(x[ok], q[:, 0], q[:, 2], color=col, lw=3)
            ax.scatter(x[ok], q[:, 1], color=paper(), edgecolor=col, zorder=3, s=14, label=lab)
        elif kind == "box":
            bp = ax.boxplot([data[i] for i in ok], positions=x[ok], widths=w * 0.8,
                            patch_artist=True, showfliers=False)
            for b in bp["boxes"]:
                b.set_facecolor(col)
                b.set_alpha(0.5)
            ax.plot([], [], color=col, lw=6, alpha=0.5, label=lab)
        elif kind == "band":
            q = np.array([np.percentile(data[i], [5, 50, 95]) for i in ok])
            ax.fill_between(x[ok], q[:, 0], q[:, 2], color=col, alpha=0.25)
            ax.plot(x[ok], q[:, 1], color=col, lw=1.8, label=lab)
        else:
            raise ValueError(f"seasonal: kind must be violin, box or band, not {kind!r}")
    step = 1 if len(keys) <= 24 else 24
    ax.set_xticks(pos[::step], [str(k)[:3] if by == "weekday" else str(k) for k in keys][::step])
    ax.set_xlabel(_XLABEL.get(by, by) + (f" ({time_zone})" if by in ("hour", "hour_of_week") else ""))
    ax.set_ylabel(("log10 " if log else "") + _label(s, unit))
    if split is not None:
        ax.legend()
    return _finish(fig, title, show, outfile)


def calendar(s, agg="median", scale=1.0, unit="", log=False, time_zone="UTC", cmap=None,
             title=None, show=False, outfile=None):
    """Calendar of the daily *agg*: weeks × weekdays, one row per year (holidays,
    outages, campaigns stand out)."""
    from matplotlib.colors import LogNorm
    v = T.to_local(s, time_zone) * scale
    d = v.resample("1D").agg(agg)
    d = d.loc[d.first_valid_index():d.last_valid_index()]
    years = sorted(set(d.index.year))
    fig, axes = plt.subplots(len(years), 1, figsize=(14, 2.1 * len(years) + 0.6), squeeze=False)
    fin = d.dropna().values
    lo, hi = (np.percentile(fin, [2, 98]) if fin.size else (0, 1))
    kw = {"norm": LogNorm(max(lo, fin[fin > 0].min()), hi)} if log and (fin > 0).any() \
        else {"vmin": lo, "vmax": hi}
    for ax, yr in zip(axes[:, 0], years):
        dy = d[d.index.year == yr]
        grid = np.full((7, 54), np.nan)
        for t, val in dy.items():
            wk = int(t.strftime("%W"))
            grid[t.day_of_week, wk] = val
        pm = ax.pcolormesh(np.arange(55), np.arange(8), grid, cmap=cmap, edgecolors=paper(),
                           linewidth=0.5, **kw)
        ax.set_yticks(np.arange(7) + 0.5, [w[:3] for w in T.WEEKDAYS])
        ax.invert_yaxis()
        months = pd.date_range(f"{yr}-01-01", f"{yr}-12-31", freq="MS")
        ax.set_xticks([int(m.strftime("%W")) + 0.5 for m in months], [m.strftime("%b") for m in months])
        w0, w1 = int(dy.index[0].strftime("%W")), int(dy.index[-1].strftime("%W"))
        ax.set_xlim(max(w0 - 1, 0), min(w1 + 2, 54))
        ax.set_ylabel(str(yr))
        ax.set_aspect("equal")
    fig.colorbar(pm, ax=axes[:, 0].tolist(), shrink=0.8, pad=0.01,
                 label=f"daily {agg}, " + _label(s, unit))
    return _finish(fig, title, show, outfile)


def decomposition(s, trend="7D", seasonal="hour_of_week", log=False, method="median",
                  time_zone="UTC", freq="auto", agg="mean", scale=1.0, unit="", title=None,
                  show=False, outfile=None):
    """Observed, trend, seasonal and residual panels (:func:`msnoise.core.tsa.decompose`)."""
    v = _prep(s, time_zone, freq, agg, scale)
    d = T.decompose(v, trend=trend, seasonal=seasonal, log=log, method=method)
    fig, axes = plt.subplots(4, 1, figsize=(12, 8), sharex=True)
    lab = ("log10 " if log else "") + _label(s, unit)
    for ax, c, txt in zip(axes, ["observed", "trend", "seasonal", "resid"],
                          [lab, f"trend ({trend})", f"seasonal ({seasonal})", "residual"]):
        ax.plot(d.index, d[c], lw=0.6 if c != "trend" else 1.5, color=ink() if c == "trend" else "C0")
        ax.set_ylabel(txt)
    axes[-1].axhline(0, color=tok("muted"), lw=0.8)
    fig.autofmt_xdate()
    return _finish(fig, title, show, outfile)


def breaks(s, segments=None, freq="1D", log=False, scale=1.0, unit="", ax=None, title=None,
           show=False, outfile=None, time_zone="UTC", **kw):
    """Daily medians (days of *time_zone*) with the segments of :func:`msnoise.core.tsa.change_points`."""
    v = _prep(s, time_zone, "auto", "mean", scale)
    seg = segments if segments is not None else T.change_points(v, freq=freq, log=log, **kw)
    d = v.resample(freq).median()
    fig, ax = _new(ax, figsize=(12, 3.8))
    ax.plot(d.index, d.values, ".", color=tok("muted"), ms=4, label=f"{freq} median")
    for i, r in seg.iterrows():
        ax.plot([r["start"], r["end"]], [r["level"]] * 2, color=tok("alert"), lw=2.5,
                label="segment level" if i == 0 else None)
        if i:
            ax.axvline(r["start"], color=tok("alert"), lw=0.8, ls=":")
    if log:
        ax.set_yscale("log")
    ax.set_ylabel(_label(s, unit))
    ax.legend()
    fig.autofmt_xdate()
    return _finish(fig, title or f"{len(seg) - 1} break(s): "
                   + ", ".join(str(t.date()) for t in seg["start"].iloc[1:]), show, outfile)


def robust_trend(s, freq="1D", harmonics=("365.25D",), steps=(), log=False, scale=1.0,
                 unit="", result=None, title=None, show=False, outfile=None, **kw):
    """The Huber fit of :func:`~msnoise.core.tsa.robust_trend`: values (grey;
    in red those with a Huber weight < 0.5, i.e. beyond about 2.7 σ), the fit,
    the trend with the steps (thick), and the residuals. *result*: a result to
    draw instead of fitting again."""
    r = result or T.robust_trend(s, freq, harmonics, steps, log=log, **kw)
    f = r["fit"]
    fac = 1.0 if r["log"] else scale
    off = np.log10(scale) if r["log"] else 0.0       # log10 of the scaled values
    fig, (ax, ax2) = plt.subplots(2, 1, figsize=(11, 5.5), sharex=True, layout="constrained",
                                  height_ratios=[3, 1])
    down = f["weight"] < 0.5
    ax.plot(f.index, f["observed"] * fac + off, ".", ms=3, color=tok("muted"), label="values")
    ax.plot(f.index[down], f["observed"][down] * fac + off, ".", ms=4, color=tok("alert"),
            label="weight < 0.5")
    ax.plot(f.index, f["fitted"] * fac + off, color="C0", lw=0.8, label="fit")
    base = f["trend"] + f["steps"] + f.get("recoveries", 0.0)
    lab_b = "trend + steps" + (" + recoveries" if len(r.get("recoveries", ())) else "")
    ax.plot(f.index, base * fac + off, color=ink(), lw=2, label=lab_b)
    lab = getattr(s, "name", None) or "value"
    ax.set_ylabel(("log10 " if r["log"] else "") + (f"{lab} [{unit}]" if unit else str(lab)))
    ax.legend(ncol=4, loc="upper left")
    ax2.plot(f.index, f["resid"] * fac, ".", ms=2, color=tok("muted"))
    ax2.axhline(0, color=ink(), lw=0.6)
    ax2.set_ylabel("residual")
    b, (lo, hi) = r["slope_per_day"] * 365.25 * fac, (x * 365.25 * fac for x in r["ci95"])
    u = ("log10 units" if r["log"] else unit) or "units"
    over = " over τ" if len(r["recoveries"]) and np.isnan(r["se"]) else ""
    t = (f"Huber trend {b:.3g} {u}/year (95 %{over}: {lo:.3g} to {hi:.3g}), "
         f"{down.mean():.0%} with weight < 0.5")
    return _finish(fig, title or t, show, outfile)


def periodogram(s, min_period="2h", max_period="30D", marks=True, ax=None, title=None,
                show=False, outfile=None):
    """Lomb–Scargle periodogram, with the 7 d, 1 d, 12 h and tidal (M2, O1, K1) periods."""
    p = T.periodogram(s, min_period, max_period)
    fig, ax = _new(ax, figsize=(10, 3.8))
    ax.semilogx(p.index, p.values, color=ink(), lw=0.8)
    if marks:
        lo, hi = p.index.min(), p.index.max()
        for k, per in T.KNOWN_PERIODS.items():
            if lo <= per <= hi:
                tide = not k[0].isdigit()
                ax.axvline(per, color="C2" if tide else "C1", lw=0.8, ls=":" if tide else "--")
                if k in ("7 d", "1 d", "12 h", "M2"):
                    ax.text(per * (1.04 if k == "M2" else 0.96), ax.get_ylim()[1] * 0.97, k,
                            rotation=90, fontsize=7, va="top", ha="left" if k == "M2" else "right")
    ax.set_xlabel("period [h]")
    ax.set_ylabel("normalised power")
    return _finish(fig, title, show, outfile)


def baseline(s, ref, by="hour_of_week", time_zone="UTC", freq="auto", agg="mean",
             annotations=None, title=None, show=False, outfile=None):
    """Change (%) from the median of the same *by* group in the reference period
    *ref* :footcite:p:`Lecocq2020`: daily median of the change, and its grid map."""
    v = _prep(s, time_zone, freq, agg)
    ch = T.baseline_change(v, ref, by=by)
    fig, axes = plt.subplots(2, 1, figsize=(14, 7), sharex=True,
                             gridspec_kw={"height_ratios": [1, 1.3]})
    d = ch.resample("1D").median()
    axes[0].axhline(0, color=tok("muted"), lw=0.8)
    axes[0].axvspan(pd.Timestamp(ref[0]), pd.Timestamp(ref[1]), color=tok("fill"), zorder=-5,
                    label="reference")
    axes[0].plot(d.index + pd.Timedelta("12h"), d.values, "o-", ms=3, color=ink(),
                 label="daily median change")
    _annotate(axes[0], annotations)
    axes[0].set_ylabel("change [%]")
    axes[0].legend()
    gridmap(ch, center=0.0, ax=axes[1], unit="%", day_night=DayNightWindow(0, 24))
    axes[1].set_ylabel(f"time of day ({time_zone})")
    return _finish(fig, title or f"Change from the same {by.replace('_', ' ')} in {ref[0]} – {ref[1]}",
                   show, outfile)


def hysteresis(x, y, by="month", freq="auto", xlabel="x", ylabel="y", title=None, show=False,
               outfile=None):
    """*y* against *x* coloured by time, and the mean *by* cycle as a loop
    (``month`` or ``week``: annual, ``hour``: daily); the loop area and lag in the title."""
    cyc, area, lag = T.hysteresis(x, y, by=by, freq=freq)
    f = ("1h" if by in ("hour", "halfhour") else "1D") if freq == "auto" else freq
    df = T.align(x, y, f).dropna()
    fig, ax = plt.subplots(figsize=(6.5, 5.5))
    sc = ax.scatter(df["x"], df["y"], c=(df.index - df.index[0]) / pd.Timedelta("1D"), s=6,
                    cmap=tok("seq"), alpha=0.6)
    ax.plot(np.append(cyc["x"], cyc["x"].iloc[0]), np.append(cyc["y"], cyc["y"].iloc[0]),
            color=tok("ink"), lw=2, label=f"mean {by} cycle")
    ax.annotate("", xy=(cyc["x"].iloc[1], cyc["y"].iloc[1]),
                xytext=(cyc["x"].iloc[0], cyc["y"].iloc[0]),
                arrowprops=dict(arrowstyle="->", color=tok("ink"), lw=2))
    fig.colorbar(sc, ax=ax, label="days")
    ax.set(xlabel=xlabel, ylabel=ylabel)
    ax.legend()
    return _finish(fig, title or f"loop area {area:.3g}, y lags x by {lag} {by} step(s) "
                   f"(r = {cyc.attrs['r']:.2f})",
                   show, outfile)


def lagcorr(x, y, max_lag="7D", freq="1h", ax=None, title=None, show=False, outfile=None):
    """Correlation of *y* (t) with *x* (t − lag); the best lag marked."""
    lc = T.lagged_correlation(x, y, max_lag, freq)
    if lc.isna().all():
        raise ValueError("lagcorr: x and y do not overlap")
    fig, ax = _new(ax, figsize=(9, 3.6))
    h = np.array([t / pd.Timedelta("1h") for t in lc.index])
    ax.plot(h, lc.values, color=ink())
    best = lc.abs().idxmax()
    ax.axvline(best / pd.Timedelta("1h"), color=tok("alert"), ls="--",
               label=f"best lag {best} (r = {lc[best]:.2f})")
    ax.axhline(0, color=tok("muted"), lw=0.8)
    ax.set(xlabel="lag of y behind x [h]", ylabel="r")
    ax.legend()
    return _finish(fig, title, show, outfile)


WEEKDAYS_IDX = {d: i for i, d in enumerate(T.WEEKDAYS)}
WEEKDAYS = T.WEEKDAYS
_CYCLES = {"hour": (24, 1.0, 0), "halfhour": (24, 0.5, 0), "hour_of_week": (168, 1.0, 0),
           "weekday": (7, 1.0, 0), "month": (12, 1.0, 1), "doy": (366, 1.0, 1)}


def freq_ticks(fmin, fmax, log=True):
    """Readable frequency ticks in [*fmin*, *fmax*]: 1-2-5 per decade (log)
    or about six round values (linear)."""
    if not (np.isfinite(fmin) and np.isfinite(fmax)) or fmax <= fmin:
        return []
    if log:
        lo, hi = int(np.floor(np.log10(fmin))), int(np.ceil(np.log10(fmax)))
        t = [m * 10.0 ** e for e in range(lo, hi + 1) for m in (1, 2, 5)]
        t = [x for x in t if fmin <= x <= fmax]
        if len(t) < 2:                     # less than a 1-2-5 step: 1-1.5-2-3-5-7
            t = [m * 10.0 ** e for e in range(lo, hi + 1) for m in (1, 1.5, 2, 3, 5, 7)]
            t = [x for x in t if fmin <= x <= fmax]
        return t
    from matplotlib.ticker import MaxNLocator
    return [x for x in MaxNLocator(6).tick_values(fmin, fmax) if fmin <= x <= fmax]


def _freq_label(x):
    return f"{x:g}"


def _radial_labels(ax):
    """Radial (frequency) tick labels readable on top of a colour image."""
    ax.set_rlabel_position(22.5)
    for t in ax.get_yticklabels():
        t.set_fontsize(8)
        t.set_bbox(dict(boxstyle="round,pad=0.15", fc=paper(), ec="none", alpha=0.8))


def _cycle_mesh(ax, table, by, log_freq=True):
    """Polar mesh edges of a groups × frequencies *table*: angle = position in
    the *by* cycle (clockwise from the top), radius = frequency."""
    if by not in _CYCLES:
        raise ValueError(f"cycle spectrogram: by must be one of {list(_CYCLES)}, not {by!r}")
    n, width, first = _CYCLES[by]
    if by == "weekday":
        pos = np.array([WEEKDAYS_IDX[str(g)] for g in table.index], float)
    else:
        pos = np.asarray(table.index, float) - first
    full = np.arange(0, n, width)
    table = table.set_axis(pos).reindex(full)
    th = 2 * np.pi * np.append(full, n) / n
    f = np.asarray(table.columns, float)
    order = np.argsort(f)
    table = table.iloc[:, order]
    f = f[order]
    if len(f) == 1:
        re = np.array([f[0] / 1.25, f[0] * 1.25]) if log_freq else np.array([0.75, 1.25]) * f[0]
    else:
        mid = (f[1:] * f[:-1]) ** 0.5 if log_freq else (f[1:] + f[:-1]) / 2
        re = np.concatenate([[f[0] ** 2 / mid[0] if log_freq else 2 * f[0] - mid[0]], mid,
                             [f[-1] ** 2 / mid[-1] if log_freq else 2 * f[-1] - mid[-1]]])
    re = np.log10(re) if log_freq else re
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    if by in ("hour", "halfhour"):
        _polar_hours(ax)
    elif by == "weekday":
        ax.set_xticks(2 * np.pi * (np.arange(7) + 0.5) / 7)
        ax.set_xticklabels([d[:3] for d in WEEKDAYS])
    elif by == "month":
        ax.set_xticks(2 * np.pi * (np.arange(12) + 0.5) / 12)
        ax.set_xticklabels(["J", "F", "M", "A", "M", "J", "J", "A", "S", "O", "N", "D"])
    elif by == "hour_of_week":
        ax.set_xticks(2 * np.pi * np.arange(7) * 24 / 168)
        ax.set_xticklabels([d[:3] for d in WEEKDAYS])
    lo = re[0]
    ticks = freq_ticks(f[0], f[-1], log_freq)
    ax.set_yticks([(np.log10(x) if log_freq else x) - lo for x in ticks])
    ax.set_yticklabels([f"{x:g} Hz" for x in ticks])
    _radial_labels(ax)
    return th, re - lo, table


def cycle_spectrogram(df, by="hour", agg="median", time_zone="UTC", log_freq=True,
                      cmap=None, unit="", vmin=None, vmax=None, ax=None, title=None,
                      show=False, outfile=None):
    """Circular spectrogram (Bowman et al., SSA 2025): angle = position in the
    *by* cycle (time of day, weekday, hour of week, month, day of year), radius =
    frequency (the columns of *df*, e.g. PSD in dB or SSAM), colour = *agg* of
    the values. Daily cycles of cultural noise, wind, tides show as sectors."""
    df = df.copy()
    df.index = pd.DatetimeIndex(df.index)
    if time_zone not in (None, "UTC"):
        df.index = df.index.tz_localize("UTC").tz_convert(time_zone).tz_localize(None)
    tab = T.cycle_spectrum(df, by, agg)
    if ax is None:
        fig = plt.figure(figsize=(6.8, 6))
        ax = fig.add_subplot(projection="polar")
    fig = ax.figure
    th, re, tab = _cycle_mesh(ax, tab, by, log_freq)
    m = ax.pcolormesh(th, re, tab.values.T, cmap=cmap or tok("seq"), vmin=vmin, vmax=vmax,
                      shading="flat")
    fig.colorbar(m, ax=ax, pad=0.1, shrink=0.7, label=f"{agg} {unit}".strip())
    return _finish(fig, title or f"{agg} per {by} and frequency ({time_zone})", show, outfile)


def overview(s, time_zone="UTC", scale=1.0, unit="", log=False, split=None, title=None,
             show=False, outfile=None):
    """One-page summary: series, grid map, daily curves, seasonal violins by hour
    and weekday, periodogram."""
    fig = plt.figure(figsize=(14, 12), layout="constrained")
    gs = fig.add_gridspec(4, 2)
    timeseries(s, time_zone=time_zone, scale=scale, unit=unit, log=log,
               ax=fig.add_subplot(gs[0, :]))
    gridmap(s, time_zone=time_zone, scale=scale, unit=unit, log=log, ax=fig.add_subplot(gs[1, :]))
    dailyplot(s, time_zone=time_zone, scale=scale, unit=unit, split=split, log=log,
              ax=fig.add_subplot(gs[2, 0]))
    seasonal(s, by="weekday", time_zone=time_zone, scale=scale, unit=unit, split=split, log=log,
             ax=fig.add_subplot(gs[2, 1]))
    seasonal(s, by="hour", time_zone=time_zone, scale=scale, unit=unit, split=split, log=log,
             kind="band", ax=fig.add_subplot(gs[3, 0]))
    periodogram(s, ax=fig.add_subplot(gs[3, 1]))
    return _finish(fig, title, show, outfile)

