"""Plots of angle time series (directions, axes): :mod:`msnoise.core.tsa_circular`.

Colours: a cyclic colormap of hues of moderate lightness for the direction
(no white in it), faded to white when the directions of a cell disagree: by
the mean resultant length R corrected for the number of samples
(:func:`~msnoise.core.tsa_circular.debias_R`; R of a few random directions is
not 0). Cells without data are grey. With
``compass=True`` (default) polar axes are compass azimuths: 0° up (North),
clockwise. Axes (period 180°) are drawn at both ends.
"""
from __future__ import annotations

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from ..core import tsa as T
from ..core import tsa_circular as C
from .tsa import _cycle_mesh, _finish, _freq_label, _new, _polar_hours, _radial_labels, freq_ticks

from matplotlib.colors import LinearSegmentedColormap
from .theme import ink, paper, tok

#: cyclic colormap of hues of moderate lightness (white means low R, not a direction)
CMAP = LinearSegmentedColormap.from_list(
    "msnoise_cyclic", ["#c4452c", "#b58a1c", "#5f9a2e", "#1f9a8a", "#2f6fb8",
                       "#7a52b3", "#b83f8f", "#c4452c"])


def _freq_edges(f, log=True):
    """Cell edges around the frequencies *f* (sorted; one frequency: ±25 %)."""
    f = np.asarray(f, float)
    if len(f) == 1:
        return np.array([f[0] / 1.25, f[0] * 1.25]) if log else np.array([f[0] * 0.75,
                                                                          f[0] * 1.25])
    if log:
        lf = np.log10(f)
        mid = (lf[1:] + lf[:-1]) / 2
        return 10 ** np.concatenate([[lf[0] - (mid[0] - lf[0])], mid,
                                     [lf[-1] + (lf[-1] - mid[-1])]])
    mid = (f[1:] + f[:-1]) / 2
    return np.concatenate([[2 * f[0] - mid[0]], mid, [2 * f[-1] - mid[-1]]])


def _colors(mean, R, period, cmap=CMAP):
    """RGB of directions *mean*, blended with white by 1 − *R* (NaN: light grey)."""
    mean, R = np.asarray(mean, float), np.asarray(R, float)
    cm = plt.get_cmap(cmap) if isinstance(cmap, str) else cmap
    rgb = cm(np.nan_to_num(mean % period, nan=0.0) / period)[..., :3]
    R = np.clip(np.nan_to_num(R, nan=0.0), 0, 1)[..., None]
    out = R * rgb + (1 - R) * 1.0
    out[~np.isfinite(mean)] = 0.7
    return out


def _compass(ax, compass=True):
    if compass:
        ax.set_theta_zero_location("N")
        ax.set_theta_direction(-1)


def wheel(ax, period=360.0, cmap=CMAP, compass=True):
    """Colour key of directions on polar axes *ax* (rings fade with R)."""
    th = np.linspace(0, 2 * np.pi, 181)
    r = np.linspace(0, 1, 6)
    TH, RR = np.meshgrid(th, r)
    deg = np.rad2deg(TH[:-1, :-1] + np.diff(th)[0] / 2) % period
    cols = _colors(deg, (RR[:-1, :-1] + RR[1:, 1:]) / 2, period, cmap)
    m = ax.pcolormesh(TH, RR, np.zeros(deg.shape), shading="flat")
    m.set_array(None)
    m.set_facecolor(cols.reshape(-1, 3))
    _compass(ax, compass)
    ax.set_yticks([])
    ax.set_xticks(np.deg2rad([0, 90, 180, 270]))
    ax.set_xticklabels(["N", "E", "S", "W"] if compass else ["0", "90", "180", "270"],
                       fontsize=7)
    ax.tick_params(pad=0)
    ax.set_title("R=1 at rim", fontsize=6, pad=2)
    return ax


def _wheel_inset(fig, period, compass, rect=(0.9, 0.78, 0.09, 0.16)):
    return wheel(fig.add_axes(rect, projection="polar"), period, compass=compass)


def rose(s, period=360.0, weights=None, bins=36, compass=True, split=None, ax=None,
         title=None, show=False, outfile=None, label=None):
    """Polar histogram of *s* (weighted), the mean direction as an arrow of
    length R × the largest bar; axes (period 180) mirrored. *split*: two roses."""
    s = C._ser(s)
    if split is not None and ax is None:
        fig = plt.figure(figsize=(10, 5))
        t = pd.Timestamp(split)
        for i, (lab, part) in enumerate(((f"before {split}", s[s.index < t]),
                                         (f"from {split}", s[s.index >= t]))):
            rose(part, period, weights, bins, compass, ax=fig.add_subplot(1, 2, i + 1,
                                                                        projection="polar"),
                 label=lab)
        return _finish(fig, title, show, outfile)
    if ax is None:
        fig = plt.figure(figsize=(5.5, 5.5))
        ax = fig.add_subplot(projection="polar")
    fig = ax.figure
    w = C._weights(s, weights)
    m = s.notna() & w.notna()
    v, wv = s[m].values % period, w[m].values
    h, e = np.histogram(v, bins=bins, range=(0, period), weights=wv)
    h = h / h.sum() if h.sum() > 0 else h
    rep = int(C._k(period))
    for j in range(rep):
        off = np.deg2rad(e[:-1] + j * period)
        ax.bar(off, h, width=np.deg2rad(period / bins), align="edge",
               color=tok("muted") if j == 0 else tok("faint"), edgecolor=paper(), lw=0.4)
    st = C.circ_stats(v, period, wv)
    hm = h.max() if len(h) and h.max() > 0 else 1
    for j in range(rep):
        a = np.deg2rad(st["mean"] + j * period)
        ax.annotate("", xy=(a, st["R"] * hm), xytext=(0, 0),
                    arrowprops=dict(arrowstyle="->", color=tok("alert"), lw=2))
    _compass(ax, compass)
    ax.set_yticklabels([])
    ax.set_title(f"{label + ': ' if label else ''}mean {st['mean']:.0f}°, R {st['R']:.2f}, "
                 f"n {st['n']}", fontsize=9, pad=12)
    return _finish(fig, title, show, outfile)


def circ_timeseries(s, period=360.0, weights=None, freq="1D", time_zone="UTC", ax=None,
                    title=None, show=False, outfile=None, unit="°", segments=None,
                    max_points=200_000):
    """Angles against time (dots, opacity = weight), the *freq* phasor means
    ± the circular standard deviation, drawn across the wrap (copies at
    ± *period*); *segments*: the result of :func:`~msnoise.core.tsa.circ_change_points`."""
    s = C.local_index(C._ser(s), time_zone)
    weights = None if weights is None else C.local_index(C._ser(weights), time_zone)
    w = C._weights(s, weights)
    fig, ax = _new(ax, figsize=(11, 4), layout="constrained")
    m = s.notna() & w.notna()
    v, wv = s[m] % period, w[m]
    if len(v) > max_points:
        step = int(np.ceil(len(v) / max_points))
        v, wv = v.iloc[::step], wv.iloc[::step]
    a = (wv / wv.max()).clip(0.02, 1).values * 0.5 if len(wv) and wv.max() > 0 else 0.3
    ax.scatter(v.index, v.values, s=2, c=tok("muted"), alpha=a, lw=0, rasterized=True)
    r = C.circ_resample(s, freq, period, weights).dropna(subset=["mean"])
    # R corrected for the number of samples: a bin of 1–2 angles has R ≈ 1 by
    # construction, which would show a spread of ≈ 0
    rd = np.clip(C.debias_R(r["R"].values, r["n_eff"].values), 1e-6, 1)
    sd = np.minimum(np.rad2deg(np.sqrt(-2 * np.log(rd))) / C._k(period), period / 2)
    for off in (-period, 0, period):
        ax.errorbar(r.index, r["mean"] + off, yerr=sd, fmt="o", ms=2.5, color=tok("alert"),
                    ecolor=tok("alert"), elinewidth=0.6, alpha=0.8,
                    label=f"{freq} mean ± circ. std" if off == 0 else None)
    for _, g in (segments.iterrows() if segments is not None else []):
        for off in (-period, 0, period):
            ax.plot([g["start"], g["end"]], [g["mean"] + off] * 2, color=ink(), lw=2)
    ax.set_ylim(0, period)
    ax.set_yticks(np.linspace(0, period, 5))
    ax.set_ylabel(f"{s.name or 'angle'} [{unit}]")
    ax.legend(loc="upper right")
    return _finish(fig, title, show, outfile)


def circ_clockplot(s, period=360.0, weights=None, time_zone="UTC", rows="auto",
                   compass=True, title=None, show=False, outfile=None):
    """24-hour clock: angle = time of day, one ring per weekday (Monday
    inside), colour = mean direction (faded where R is low). *rows*:
    ``"halfhour"``, ``"hour"`` or ``"auto"`` (hour unless sampled finer)."""
    s = C.local_index(C._ser(s), time_zone)
    weights = None if weights is None else C.local_index(C._ser(weights), time_zone)
    if rows == "auto":
        step = s.dropna().index.to_series().diff().median()
        rows = "halfhour" if pd.notna(step) and step <= pd.Timedelta("30min") else "hour"
    mean, R = C.circ_cycle_table(s, rows, "weekday", period, weights, debias=True)
    mean = mean.reindex(columns=T.WEEKDAYS)
    R = R.reindex(columns=T.WEEKDAYS)
    dh = 0.5 if rows == "halfhour" else 1.0
    hrs = np.arange(0, 24, dh)
    mean, R = mean.reindex(hrs), R.reindex(hrs)
    fig = plt.figure(figsize=(6.5, 6.2))
    ax = fig.add_subplot(projection="polar")
    th = np.deg2rad(np.append(hrs, 24) * 15)
    rr = np.arange(8) + 2.0
    TH, RR = np.meshgrid(th, rr)
    cols = _colors(mean.values.T, R.values.T, period)
    mesh = ax.pcolormesh(TH, RR, np.zeros((7, len(hrs))), shading="flat")
    mesh.set_array(None)
    mesh.set_facecolor(cols.reshape(-1, 3))
    _polar_hours(ax)
    ax.set_ylim(0, 9)
    ax.set_yticks(rr[:-1] + 0.5)
    ax.set_yticklabels([d[:3] for d in T.WEEKDAYS])
    ax.set_rlabel_position(0)
    _wheel_inset(fig, period, compass)
    return _finish(fig, title or f"Mean direction per weekday and time of day ({time_zone})",
                   show, outfile)


def circ_gridmap(s, period=360.0, weights=None, time_zone="UTC", freq="1h", smooth=7,
                 compass=True, ax=None, title=None, show=False, outfile=None):
    """Days (x) × time of day (y), colour = *freq* mean direction (faded by
    1 − R), phasors summed over *smooth* days (one sample per bin has R = 1)."""
    s = C.local_index(C._ser(s), time_zone)
    weights = None if weights is None else C.local_index(C._ser(weights), time_zone)
    mean, R = C.circ_day_hour_matrix(s, freq, period, weights, smooth, debias=True)
    fig, ax = _new(ax, figsize=(11, 4.2), layout="constrained")
    x0, x1 = mdates.date2num(mean.index[0]), mdates.date2num(mean.index[-1] + pd.Timedelta("1D"))
    ax.imshow(_colors(mean.values.T, R.values.T, period), aspect="auto", origin="lower",
              extent=(x0, x1, 0, 24), interpolation="nearest")
    ax.grid(False)                      # no grid over an image
    ax.xaxis_date()
    ax.set_yticks(range(0, 25, 6))
    ax.set_ylabel(f"time of day ({time_zone})")
    if ax.figure.axes[0] is ax:
        _wheel_inset(fig, period, compass, rect=(1.0, 0.6, 0.12, 0.35))
    return _finish(fig, title, show, outfile)


def circ_tf(df, period=360.0, weights=None, freq="1D", compass=True, ax=None, title=None,
            show=False, outfile=None, ylabel="frequency [Hz]", log=True):
    """Time (x) × frequency (y, the columns of *df*), colour = *freq* mean
    direction per frequency (faded by 1 − R): e.g. H/V or polarisation azimuth."""
    mean, R = C.circ_tf(df, freq, period, weights, debias=True)
    f = np.asarray(mean.columns, float)
    order = np.argsort(f)
    f, mean, R = f[order], mean.iloc[:, order], R.iloc[:, order]
    fe = _freq_edges(f, log)
    t = mdates.date2num(mean.index)
    dt = np.median(np.diff(t)) if len(t) > 1 else 1.0
    te = np.concatenate([t, [t[-1] + dt]])
    fig, ax = _new(ax, figsize=(11, 4.5), layout="constrained")
    mesh = ax.pcolormesh(te, fe, np.zeros((len(f), len(t))), shading="flat")
    mesh.set_array(None)
    mesh.set_facecolor(_colors(mean.values.T, R.values.T, period).reshape(-1, 3))
    if log:
        ax.set_yscale("log")
    from matplotlib.ticker import FixedLocator, NullFormatter
    ticks = freq_ticks(fe[0], fe[-1], log)
    if ticks:
        ax.yaxis.set_major_locator(FixedLocator(ticks))
        ax.set_yticklabels([_freq_label(x) for x in ticks])
        ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_ylim(fe[0], fe[-1])
    ax.xaxis_date()
    ax.set_ylabel(ylabel)
    if ax.figure.axes[0] is ax:
        _wheel_inset(fig, period, compass, rect=(1.0, 0.6, 0.12, 0.35))
    return _finish(fig, title, show, outfile)


def circ_rose_freq(df, period=360.0, weights=None, bins=36, compass=True, title=None,
                   show=False, outfile=None, log=True):
    """Polar image: angle = direction, radius = frequency (the columns of
    *df*), colour = weighted share of the samples of that frequency in each
    direction bin; axes (period 180) mirrored."""
    f = np.asarray(df.columns, float)
    order = np.argsort(f)
    f = f[order]
    H = []
    for c in np.asarray(df.columns)[order]:
        v = df[c]
        w = C._weights(v, None if weights is None else weights[c])
        m = v.notna() & w.notna()
        h, e = np.histogram(v[m].values % period, bins=bins, range=(0, period),
                            weights=w[m].values)
        H.append(h / h.sum() if h.sum() > 0 else h * np.nan)
    H = np.array(H)
    rep = int(C._k(period))
    H = np.tile(H, (1, rep))
    th = np.deg2rad(np.linspace(0, 360, bins * rep + 1))
    re = _freq_edges(f, log)
    re = np.log10(re) if log else re
    fig = plt.figure(figsize=(6.5, 6))
    ax = fig.add_subplot(projection="polar")
    m = ax.pcolormesh(th, re - re[0], H, cmap=tok("seq"), shading="flat")
    _compass(ax, compass)
    ticks = freq_ticks(f[0], f[-1], log)
    ax.set_yticks([(np.log10(x) if log else x) - re[0] for x in ticks])
    ax.set_yticklabels([f"{x:g} Hz" for x in ticks])
    _radial_labels(ax)
    fig.colorbar(m, ax=ax, pad=0.1, shrink=0.7, label="share per frequency")
    return _finish(fig, title, show, outfile)


def circ_cycle_spectrogram(df, period=360.0, weights=None, by="hour", time_zone="UTC",
                           log_freq=True, compass=True, title=None, show=False, outfile=None):
    """Circular spectrogram of directions: angle = position in the *by* cycle,
    radius = frequency (the columns of *df*), colour = mean direction of the
    angles (faded by 1 − R): e.g. the H/V or polarisation azimuth by time of day."""
    df = df.copy()
    df.index = pd.DatetimeIndex(df.index)
    w = None if weights is None else weights.copy()
    if time_zone not in (None, "UTC"):
        df = C.local_index(df, time_zone)
        w = None if w is None else C.local_index(w, time_zone)
    mean, R = C.circ_cycle_tf(df, by, period, w, debias=True)
    fig = plt.figure(figsize=(6.8, 6))
    ax = fig.add_subplot(projection="polar")
    th, re, mean = _cycle_mesh(ax, mean, by, log_freq)
    _, _, R = _cycle_mesh(ax, R, by, log_freq)
    mesh = ax.pcolormesh(th, re, np.zeros(mean.shape).T, shading="flat")
    mesh.set_array(None)
    mesh.set_facecolor(_colors(mean.values.T, R.values.T, period).reshape(-1, 3))
    _radial_labels(ax)
    _wheel_inset(fig, period, compass)
    return _finish(fig, title or f"Mean direction per {by} and frequency ({time_zone})",
                   show, outfile)


def circ_overview(s, period=360.0, weights=None, time_zone="UTC", freq="1D", compass=True,
                  title=None, show=False, outfile=None):
    """One page: rose, rose per period of day (day / night), time series with
    breaks, grid map."""
    s = C._ser(s)
    fig = plt.figure(figsize=(13, 10), layout="constrained")
    gs = fig.add_gridspec(3, 4, width_ratios=[1, 1, 1, 0.45])
    wheel(fig.add_subplot(gs[0, 3], projection="polar"), period, compass=compass)
    rose(s, period, weights, compass=compass, ax=fig.add_subplot(gs[0, 0], projection="polar"),
         label="all")
    loc = C.local_index(s, time_zone)
    wl = None if weights is None else C._weights(C._ser(s), weights)
    wl = None if wl is None else C.local_index(wl, time_zone)
    dn = T.groups(loc.index, "daynight").values
    for j, part in enumerate(("day", "night")):
        rose(loc[dn == part], period, None if wl is None else wl[dn == part], compass=compass,
             ax=fig.add_subplot(gs[0, 1 + j], projection="polar"), label=part)
    try:
        seg = C.circ_change_points(s, period, weights, freq)
    except ValueError:
        seg = None
    circ_timeseries(s, period, weights, freq, time_zone, ax=fig.add_subplot(gs[1, :]),
                    segments=seg)
    circ_gridmap(s, period, weights, time_zone, ax=fig.add_subplot(gs[2, :]))
    return _finish(fig, title, show, outfile)
