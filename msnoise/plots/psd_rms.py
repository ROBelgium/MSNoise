"""Plot: PSD RMS (noise levels)
----------------------------

Plots of the noise level of the ``psd_rms`` step, built on the generic
time-series plots of :mod:`msnoise.plots.tsa` (any series: RSAM, SARA,
dv/v…; how to read each one: :doc:`/tsa`). The clock plot, hour map, grid
map and daily plot come from SeismoRMS / SeismoSocialDistancing
(https://github.com/ThomasLecocq/SeismoRMS), used for the 2020 lockdown study
of Lecocq et al. (2020, Science).

CLI usage::

    msnoise stats plot-psd-rms BE.UCC..HHZ --type timeseries --band 1.0-10.0
    msnoise stats plot-psd-rms BE.UCC..HHZ --type clockplot  --timezone Europe/Brussels
    msnoise stats plot-psd-rms BE.UCC..HHZ --type hourmap
    msnoise stats plot-psd-rms BE.UCC..HHZ --type gridmap
    msnoise stats plot-psd-rms BE.UCC..HHZ --type dailyplot
    msnoise stats plot-psd-rms BE.UCC..HHZ --type seasonal --split-date 2020-03-18
    msnoise stats plot-psd-rms BE.UCC..HHZ --type overview   # one page

Example, on a synthetic urban noise level (lockdown on 16 March 2020):

.. plot::

    from msnoise.demo.data import synthetic_noise_levels
    from msnoise.plots.psd_rms import plot_clockplot, plot_gridmap
    data = {"XX.SYN..HHZ": synthetic_noise_levels().to_frame("1.0-20.0")}
    plot_clockplot(data, split_date="2020-03-16", show=False)
    plot_gridmap(data, annotations={"2020-03-16": "lockdown"}, show=False)

Notebook usage::

    from msnoise.core.db import connect
    from msnoise.results import MSNoiseResult
    from msnoise.plots.psd_rms import load_rms, plot_timeseries, plot_clockplot

    db = connect()
    r = MSNoiseResult.from_ids(db, psd=1, psd_rms=1)
    data = load_rms(r, ["BE.UCC..HHZ"])
    plot_timeseries(data, band="1.0-10.0")

Arguments shared by the plot functions:

- *data*: ``{seed_id: DataFrame}`` from :func:`load_rms`;
- *band*: band column, e.g. ``"1.0-10.0"`` (default: the first);
- *scale*, *unit*: amplitude factor and label (default: from the unit of the
  files: nm, nm/s, nm/s² or counts);
- *time_zone*: local time for the hours (default ``"UTC"``);
- *resample_freq*, *agg_func*: binning (``"30min"`` or ``"auto"``: the
  data spacing) and aggregation (``"mean"``, ``"median"``… or a callable);
- *day_night*: :class:`DayNightWindow` (default 07:00–19:00;
  ``DayNightWindow(0, 24)``: no shading);
- *annotations*: ``{date: label}`` event markers;
- *split_date*: ``"YYYY-MM-DD"``, before/after comparison;
- *show*, *outfile*: display, save. Each returns the figure.

"""

from __future__ import annotations

from typing import Callable, Optional, Union

import contextlib
import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

matplotlib.rcParams["pdf.fonttype"] = 42  # editable text in Illustrator/Inkscape

__all__ = [
    "DayNightWindow",
    "load_rms",
    "plot_timeseries",
    "plot_clockplot",
    "plot_hourmap",
    "plot_gridmap",
    "plot_dailyplot",
    "main",
    # public helpers for custom notebooks
    "localize_tz_and_reindex",
    "pivot_for_hourmap",
    "stack_wday_time",
    "radial_hours",
    "clock24_plot_commons",
]

# Constants

_DAYS = ["Monday", "Tuesday", "Wednesday", "Thursday", "Friday", "Saturday", "Sunday"]




# Day / Night window: shared with msnoise.plots.tsa
from .tsa import DayNightWindow, DEFAULT_DAY_NIGHT  # noqa: E402,F401

# Public helper functions (importable for custom notebooks)

def localize_tz_and_reindex(
    df: pd.DataFrame,
    freq: str = "auto",
    time_zone: str = "UTC",
    agg_func: Union[str, Callable] = "mean",
) -> pd.DataFrame:
    """Convert a UTC-indexed DataFrame to *time_zone* and resample to *freq*
    with *agg_func* (string or callable). ``freq="auto"``: the data spacing
    (a finer bin would leave every other one empty).
    """
    step = df.index.to_series().diff().median() if len(df) > 1 else None
    if freq in (None, "", "auto"):
        freq = step if step is not None and step > pd.Timedelta(0) else "30min"
    elif step is not None and pd.Timedelta(pd.tseries.frequencies.to_offset(freq)) < step:
        freq = step
    out = (
        df.copy()
        .tz_localize("UTC")
        .dropna()
        .tz_convert(time_zone)
        .tz_localize(None)
        .resample(freq)
        .agg(agg_func)
    )
    return out if isinstance(out, pd.DataFrame) else out.to_frame()


def pivot_for_hourmap(
    data: pd.DataFrame,
    columns: str = "angles",
) -> pd.DataFrame:
    """(days × time of day) matrix from a one-column RMS DataFrame.

    Rows are days since the first sample, columns hours (``"hours"``) or angles
    in radians (``"angles"``, polar plots).
    """
    band = data.columns[0]
    df = data[[band]].copy()
    # calendar day (year*365 + day of year merged 31 Dec and 1 Jan after
    # a leap year)
    df["day"] = df.index.normalize()
    df["time"] = [d.hour + d.minute / 60.0 for d in df.index]
    pivot = df.pivot(index="day", columns="time", values=band)
    pivot.index = ((pivot.index - pivot.index[0]) / pd.Timedelta("1D")).astype(float)
    if columns == "angles":
        pivot.columns = 2 * np.pi * pivot.columns / 24.0
    return pivot


def stack_wday_time(
    df: pd.DataFrame,
    scale: float = 1.0,
) -> pd.DataFrame:
    """Median of the first column per (hour of day × weekday, Monday first), times *scale*."""
    tmp = df.iloc[:, :1].copy()
    tmp.columns = ["rms"]
    tmp["wday"] = [t.day_name() for t in tmp.index]
    tmp["hour"] = [t.hour + t.minute / 60.0 for t in tmp.index]
    pivot = (
        tmp.groupby(["hour", "wday"])["rms"]
        .median()
        .unstack("wday")
        .reindex(columns=_DAYS)
    )
    return pivot * scale


def radial_hours(N: int) -> np.ndarray:
    """Return *N* evenly-spaced angles for a 24-hour clock plot (closed polygon).

    The last element equals the first so that ``DataFrame.plot()`` closes the
    polygon around the clock face.
    """
    hours = np.deg2rad(np.linspace(0, 360, N - 1, endpoint=False))
    return np.append(hours, hours[0])


def clock24_plot_commons(ax, unit: str = "nm") -> None:
    """Apply standard 24-hour polar axis decoration in-place."""
    from matplotlib.ticker import FixedLocator, FuncFormatter
    ax.set_xticks(np.linspace(0, 2 * np.pi, 24, endpoint=False))
    ax.set_xticklabels([f"{h:d} h" for h in range(24)])
    # Fix radial ticks before labelling to avoid FixedLocator warning
    rticks = ax.get_yticks()
    ax.yaxis.set_major_locator(FixedLocator(rticks))
    ax.yaxis.set_major_formatter(
        FuncFormatter(lambda v, _: f"{v:.2g} {unit}")
    )
    ax.yaxis.set_tick_params(labelsize=7)
    ax.set_rlabel_position(0)
    ax.set_theta_direction(-1)
    ax.set_theta_offset(np.pi / 2.0)
    plt.xlabel("Hour (local time)")


# Data loading


def _rms_ds_to_df(ds):
    """Convert an RMS :class:`xarray.Dataset` to a :class:`~pandas.DataFrame`.

    The Dataset has a single ``RMS`` variable with dims ``(times, bands)``.
    Returns a DataFrame with a :class:`~pandas.DatetimeIndex` and one column
    per frequency band, matching the format expected by the plot helpers.
    """
    if ds is None:
        return None
    da = ds.RMS.load()
    import pandas as _pd
    df = _pd.DataFrame(
        da.values,
        index=_pd.DatetimeIndex(da.coords["times"].values),
        columns=list(da.coords["bands"].values),
    )
    df.attrs["rms_unit"] = ds.attrs.get("rms_unit", "m")
    return df


def display_unit(data, scale=None, unit=None):
    """Factor and label of the amplitudes of *data*, from the unit of the files
    (``rms_unit``) unless given."""
    if not data:
        raise ValueError("data dict is empty")
    units = {df.attrs.get("rms_unit", "m") for df in data.values()}
    if len(units) > 1 and unit is None:
        raise ValueError(f"stations in different units ({', '.join(sorted(units))}): "
                         "plot them apart, or give scale and unit")
    f, label = {"m": (1e9, "nm"), "m/s": (1e9, "nm/s"), "m/s^2": (1e9, "nm/s²"),
                "counts": (1.0, "counts")}[units.pop()]
    return (f if scale is None else scale), (label if unit is None else unit)

def load_rms(
    result,
    seed_ids: Optional[list[str]] = None,
    *,
    psd_id: int = 1,
    psd_rms_id: int = 1,
) -> dict[str, pd.DataFrame]:
    """``{seed_id: DataFrame}`` of PSD-RMS (columns: bands, UTC index) read
    through *result* (``MSNoiseResult.from_ids(db, psd=1, psd_rms=1)``);
    *seed_ids* ``None``: every station found; stations without files are
    skipped.
    """

    if seed_ids is not None:
        out: dict[str, pd.DataFrame] = {}
        for sid in seed_ids:
            _ds = result.get_psd_rms(seed_id=sid)
            df = _rms_ds_to_df(_ds)
            if df is not None and not df.empty:
                out[sid] = df
        return out

    # No seed_ids -> auto-discover all stations on disk
    raw = result.get_psd_rms()
    return {sid: _rms_ds_to_df(ds) for sid, ds in raw.items() if ds is not None}


# Plot functions: the generic ones of msnoise.plots.tsa on one band

def _series(data, band, first_only=True):
    if not data:
        raise ValueError("data dict is empty")
    sid = next(iter(data))
    df = data[sid]
    b = band or df.columns[0]
    s = df[b].rename(f"{sid} RMS [{b}] Hz")
    return sid, b, s


def plot_timeseries(
    data: dict[str, pd.DataFrame],
    band: Optional[str] = None,
    scale: Optional[float] = None,
    unit: Optional[str] = None,
    annotations: Optional[dict] = None,
    time_zone: str = "UTC",
    resample_freq: str = "auto",
    agg_func: Union[str, Callable] = "mean",
    day_night: Optional[DayNightWindow] = None,
    logo: Optional[str] = None,
    show: bool = True,
    outfile: Optional[str] = None,
) -> plt.Figure:
    """RMS against time, one curve per station, with the daytime median and
    night shading (:func:`msnoise.plots.tsa.timeseries`; shared arguments:
    module doc)."""
    from . import tsa as tp
    scale, unit = display_unit(data, scale, unit)
    fig, ax = plt.subplots(figsize=(12, 5))
    if logo is not None:
        with contextlib.suppress(Exception):   # best effort
            fig.figimage(plt.imread(logo), 40, 40, alpha=0.4, zorder=1)
    b0 = None
    for k, (sid, df) in enumerate(data.items()):
        b = band or df.columns[0]
        b0 = b0 or b
        tp.timeseries(df[b], time_zone=time_zone, freq=resample_freq, agg=agg_func,
                      scale=scale, unit=unit, day_night=day_night, ax=ax, label=sid,
                      shade=(k == 0),
                      annotations=annotations if k == len(data) - 1 else None)
    ax.set_ylabel(f"Amplitude ({unit})")
    ax.set_title(f"Seismic noise RMS — band [{b0}] Hz ({time_zone})")
    ax.legend(loc="center left", bbox_to_anchor=(1, 0.5))
    return tp._finish(fig, None, show, outfile)


def plot_clockplot(
    data: dict[str, pd.DataFrame],
    band: Optional[str] = None,
    scale: Optional[float] = None,
    unit: Optional[str] = None,
    split_date: Optional[str] = None,
    time_zone: str = "UTC",
    resample_freq: str = "auto",
    agg_func: Union[str, Callable] = "mean",
    day_night: Optional[DayNightWindow] = None,
    show: bool = True,
    outfile: Optional[str] = None,
) -> plt.Figure:
    """Polar 24-hour plot of the median RMS per weekday and hour (first
    station); two panels with *split_date* (:func:`msnoise.plots.tsa.clockplot`).
    """
    from . import tsa as tp
    scale, unit = display_unit(data, scale, unit)
    sid, b, s = _series(data, band)
    return tp.clockplot(s, time_zone=time_zone, freq=resample_freq, agg=agg_func, scale=scale,
                        unit=unit, split=split_date, day_night=day_night, show=show,
                        outfile=outfile,
                        title=f"Median noise per weekday and hour — {sid} [{b}] Hz ({time_zone})")


def plot_hourmap(
    data: dict[str, pd.DataFrame],
    band: Optional[str] = None,
    scale: Optional[float] = None,
    unit: Optional[str] = None,
    annotations: Optional[dict] = None,
    time_zone: str = "UTC",
    resample_freq: str = "auto",
    agg_func: Union[str, Callable] = "mean",
    day_night: Optional[DayNightWindow] = None,
    show: bool = True,
    outfile: Optional[str] = None,
) -> plt.Figure:
    """Polar map: radius = days, angle = hour of day (first station; up to
    1–2 years, else :func:`plot_gridmap`; :func:`msnoise.plots.tsa.hourmap`)."""
    from . import tsa as tp
    scale, unit = display_unit(data, scale, unit)
    sid, b, s = _series(data, band)
    return tp.hourmap(s, time_zone=time_zone, freq=resample_freq, agg=agg_func, scale=scale,
                      unit=unit, annotations=annotations, day_night=day_night, show=show,
                      outfile=outfile, title=f"Hour map — {sid} [{b}] Hz ({time_zone})")


def plot_gridmap(
    data: dict[str, pd.DataFrame],
    band: Optional[str] = None,
    scale: Optional[float] = None,
    unit: Optional[str] = None,
    annotations: Optional[dict] = None,
    time_zone: str = "UTC",
    resample_freq: str = "auto",
    agg_func: Union[str, Callable] = "mean",
    day_night: Optional[DayNightWindow] = None,
    show: bool = True,
    outfile: Optional[str] = None,
) -> plt.Figure:
    """Grid map: x = date, y = hour of day (first station; long series;
    :func:`msnoise.plots.tsa.gridmap`)."""
    from . import tsa as tp
    scale, unit = display_unit(data, scale, unit)
    sid, b, s = _series(data, band)
    return tp.gridmap(s, time_zone=time_zone, freq=resample_freq, agg=agg_func, scale=scale,
                      unit=unit, annotations=annotations, day_night=day_night, show=show,
                      outfile=outfile, title=f"Grid map — {sid} [{b}] Hz")


def plot_dailyplot(
    data: dict[str, pd.DataFrame],
    band: Optional[str] = None,
    scale: Optional[float] = None,
    unit: Optional[str] = None,
    split_date: Optional[str] = None,
    time_zone: str = "UTC",
    resample_freq: str = "auto",
    agg_func: Union[str, Callable] = "mean",
    day_night: Optional[DayNightWindow] = None,
    show: bool = True,
    outfile: Optional[str] = None,
) -> plt.Figure:
    """RMS against hour of day, one curve per weekday; dashed after *split_date*
    (first station; :func:`msnoise.plots.tsa.dailyplot`)."""
    from . import tsa as tp
    scale, unit = display_unit(data, scale, unit)
    sid, b, s = _series(data, band)
    return tp.dailyplot(s, time_zone=time_zone, freq=resample_freq, agg=agg_func, scale=scale,
                        unit=unit, split=split_date, day_night=day_night, show=show,
                        outfile=outfile, title=f"Daily noise levels — {sid} [{b}] Hz")


def _plot_generic(kind, data, band=None, scale=None, unit=None, split_date=None,
                  time_zone="UTC", resample_freq="auto", agg_func="mean", show=True,
                  outfile=None, **_):
    """The other plots of :mod:`msnoise.plots.tsa` on the first station."""
    from . import tsa as tp
    scale, unit = display_unit(data, scale, unit)
    sid, b, s = _series(data, band)
    title = f"{sid} [{b}] Hz"
    if kind == "seasonal":
        fig, axes = plt.subplots(1, 2, figsize=(16, 4.5), gridspec_kw={"width_ratios": [2, 1]})
        for ax, by in zip(axes, ("hour", "weekday")):
            tp.seasonal(s, by=by, split=split_date, time_zone=time_zone, freq=resample_freq,
                        agg=agg_func, scale=scale, unit=unit, ax=ax)
        return tp._finish(fig, title, show, outfile)
    if kind == "calendar":
        return tp.calendar(s, scale=scale, unit=unit, time_zone=time_zone, title=title,
                           show=show, outfile=outfile)
    if kind == "decomposition":
        return tp.decomposition(s, log=True, time_zone=time_zone, freq=resample_freq,
                                agg=agg_func, scale=scale, unit=unit, title=title, show=show,
                                outfile=outfile)
    if kind == "breaks":
        return tp.breaks(s, log=True, scale=scale, unit=unit, time_zone=time_zone, show=show,
                         outfile=outfile)
    if kind == "periodogram":
        return tp.periodogram(s, title=title, show=show, outfile=outfile)
    if kind == "overview":
        return tp.overview(s, time_zone=time_zone, scale=scale, unit=unit, split=split_date,
                           title=title, show=show, outfile=outfile)
    raise ValueError(f"unknown plot type {kind!r}")


# Unified entry point (CLI + script)

def main(
    seed_ids: list[str],
    psd_id: int = 1,
    psd_rms_id: int = 1,
    plot_type: str = "timeseries",
    band: Optional[str] = None,
    scale: Optional[float] = None,
    unit: Optional[str] = None,
    time_zone: str = "UTC",
    day_start: float = 7.0,
    day_end: float = 19.0,
    split_date: Optional[str] = None,
    annotations: Optional[dict] = None,
    outfile: Optional[str] = None,
    show: bool = True,
    loglevel: str = "INFO",
    resample_freq: str = "auto",
    agg_func: str = "mean",
) -> None:
    """``msnoise stats plot-psd-rms``: load the RMS of ``psd_<psd_id>/psd_rms_<psd_rms_id>``
    (*seed_ids* empty: all stations) and draw *plot_type* (``timeseries``,
    ``clockplot``, ``hourmap``, ``gridmap``, ``dailyplot``, ``seasonal``,
    ``calendar``, ``decomposition``, ``breaks``, ``periodogram``, ``overview``
    or ``all``: one
    file per type, ``_<type>`` added to *outfile*). *day_start*/*day_end*
    build the :class:`DayNightWindow`; other arguments as the plot functions.
    """
    from ..core.db import connect, get_logger

    logger = get_logger("msnoise.plots.psd_rms", loglevel)
    db = connect()
    from ..results import MSNoiseResult
    result = MSNoiseResult.from_ids(db, psd=psd_id, psd_rms=psd_rms_id)

    data = load_rms(result, seed_ids if seed_ids else None)
    db.close()

    if not data:
        logger.error(
            "No RMS data found for psd=%d psd_rms=%d %s -- "
            "have you run `msnoise stats compute-psd-rms`?",
            psd_id, psd_rms_id, seed_ids or "(all stations)",
        )
        return

    dnw = DayNightWindow(day_start=day_start, day_end=day_end)

    several = plot_type in ("all", "*")

    def _outfile(suffix: str) -> Optional[str]:
        if not outfile:
            return None
        if not several:                 # one figure: the name as given
            return outfile if "." in outfile else f"{outfile}.png"
        base, _, ext = outfile.rpartition(".")
        return f"{base}_{suffix}.{ext}" if ext else f"{outfile}_{suffix}.png"

    _dispatch = {
        "timeseries": lambda: plot_timeseries(
            data, band=band, scale=scale, unit=unit,
            annotations=annotations, time_zone=time_zone,
            day_night=dnw, resample_freq=resample_freq, agg_func=agg_func,
            show=show, outfile=_outfile("timeseries"),
        ),
        "clockplot": lambda: plot_clockplot(
            data, band=band, scale=scale, unit=unit,
            split_date=split_date, time_zone=time_zone,
            day_night=dnw, resample_freq=resample_freq, agg_func=agg_func,
            show=show, outfile=_outfile("clockplot"),
        ),
        "hourmap": lambda: plot_hourmap(
            data, band=band, scale=scale, unit=unit,
            annotations=annotations, time_zone=time_zone,
            day_night=dnw, resample_freq=resample_freq, agg_func=agg_func,
            show=show, outfile=_outfile("hourmap"),
        ),
        "gridmap": lambda: plot_gridmap(
            data, band=band, scale=scale, unit=unit,
            annotations=annotations, time_zone=time_zone,
            day_night=dnw, resample_freq=resample_freq, agg_func=agg_func,
            show=show, outfile=_outfile("gridmap"),
        ),
        "dailyplot": lambda: plot_dailyplot(
            data, band=band, scale=scale, unit=unit,
            split_date=split_date, time_zone=time_zone,
            day_night=dnw, resample_freq=resample_freq, agg_func=agg_func,
            show=show, outfile=_outfile("dailyplot"),
        ),
    }
    for _k in ("seasonal", "calendar", "decomposition", "breaks", "periodogram", "overview"):
        _dispatch[_k] = (lambda k=_k: _plot_generic(
            k, data, band=band, scale=scale, unit=unit, split_date=split_date,
            time_zone=time_zone, resample_freq=resample_freq, agg_func=agg_func,
            show=show, outfile=_outfile(k)))

    types = (
        list(_dispatch.keys())
        if plot_type in ("all", "*")
        else [plot_type]
    )

    for pt in types:
        if pt not in _dispatch:
            logger.warning(f"Unknown plot type {pt!r}: skipping")
            continue
        logger.info(f"Plotting {pt}")
        _dispatch[pt]()
