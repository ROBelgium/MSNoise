r"""Plot: virtual source
--------------------

dv/v of the pairs of one station, the *virtual source*: a map with a line to
every receiver coloured by its dv/v over a period, and the dv/v of each pair
against time, coloured by distance. :func:`plot_virtual_sources` draws one
panel per station (median of its pairs), to see where a change comes from.

From Python, with a dv/v result ``r`` (:ref:`msnoise_result`)::

    from msnoise.plots.virtual_source import plot_virtual_source, plot_virtual_sources
    plot_virtual_source(r, "TOW2", "ZZ", ("5D", "1D"),
                        period=("2019-07-10", "2019-07-20"), max_err=0.1)
    plot_virtual_sources(r, "ZZ", ("5D", "1D"))

.. image:: /.static/virtual_source.png
    :alt: Virtual source LDH at Lassen: map of its pairs coloured by mean dv/v, and their dv/v against time coloured by distance

The CCFs of the pairs of one station sorted by distance (a virtual-source
gather): ``msnoise cc plot distance --virtual-source STA``
(:mod:`msnoise.plots.distance`).

Reads the per-pair dv/v (:meth:`~msnoise.results.MSNoiseResult.get_dvv_pairs`);
station coordinates from the database or, for an archive, ``project.yaml``.
"""
import numpy as np

from . import NothingToPlot
from .theme import ink, tok, reversed_cmap


def _station(r, sid):
    """Station of *sid* (NET.STA[.LOC]) with X, Y, coordinates."""
    net, sta = sid.split(".")[:2]
    if getattr(r, "_db", None) is not None:
        from ..core.stations import get_station
        st = get_station(r._db, net, sta)
    else:
        st = r._station_map().get(f"{net}.{sta}")
    if st is None:
        raise KeyError(f"No coordinates for station {net}.{sta}")
    return st


def _receiver(pair, source):
    """The station of *pair* that is not *source* (same station: itself)."""
    from ..results import _station_matches
    a, b = str(pair).split(":")
    return b if _station_matches(source, a) else a


def _pairs(r, source, components, mov_stack, pair_type, max_err):
    ds = r.get_dvv_pairs(pair_type, components, mov_stack, stations=source)
    if ds is None or ds.sizes.get("pair", 0) == 0:
        raise NothingToPlot(f"No {pair_type} {components} pairs with {source!r} "
                            f"for mov_stack {mov_stack}")
    dvv = ds["dvv"]
    if max_err is not None:
        dvv = dvv.where(ds["err"] <= max_err)
    return ds, dvv


def plot_virtual_source(r, source, components="ZZ", mov_stack=("1D", "1D"),
                        pair_type="CC", period=None, max_err=None, cmap=None,
                        vmax=None, outfile=None, show=True):
    """Map and time series of the pairs of one station (see module text).

    :param r: dv/v :class:`~msnoise.results.MSNoiseResult`.
    :param source: the station, ``STA``, ``NET.STA`` or ``NET.STA.LOC``.
    :param period: ``(start, end)`` dates averaged for the map colours;
        default: the last 10 % of the record.
    :param max_err: mask values whose error is larger (same unit as dv/v).
    :param vmax: colour limit of the map (default: the largest absolute mean).
    :returns: the matplotlib Figure.
    """
    import matplotlib.pyplot as plt
    import pandas as pd

    ds, dvv = _pairs(r, source, components, mov_stack, pair_type, max_err)
    unit = "%" if ds.attrs.get("dvv_unit") == "percent" else ""
    pairs = [str(p) for p in ds["pair"].values]
    from ..results import _station_matches
    a, b = pairs[0].split(":")
    src = _station(r, a if _station_matches(source, a) else b)
    recv = {p: _station(r, _receiver(p, source)) for p in pairs}
    dist = {p: r.get_distance(p) for p in pairs}

    times = pd.to_datetime(dvv["times"].values)
    if period is None:
        t0 = times[int(len(times) * 0.9)] if len(times) else None
        sel = dvv.sel(times=slice(t0, None))
        period = (t0, times[-1]) if len(times) else ("", "")
    else:
        sel = dvv.sel(times=slice(pd.Timestamp(period[0]), pd.Timestamp(period[1])))
    mean = sel.mean("times")
    lim = vmax or float(np.nanmax(np.abs(mean.values))) or 1.0

    fig, (axm, axt) = plt.subplots(1, 2, figsize=(14, 5.5),
                                   gridspec_kw={"width_ratios": [1, 1.6]})
    norm = plt.Normalize(-lim, lim)
    cm = plt.get_cmap(cmap or reversed_cmap(tok("div")))   # negative dv/v: warm end
    for p in pairs:
        v = float(mean.sel(pair=p))
        color = tok("faint") if np.isnan(v) else cm(norm(v))
        axm.plot([src.X, recv[p].X], [src.Y, recv[p].Y], color=color, lw=3, zorder=1)
        axm.plot(recv[p].X, recv[p].Y, "v", color=ink(), ms=7, zorder=2)
        axm.annotate(_receiver(p, source).split(".")[1], (recv[p].X, recv[p].Y),
                     xytext=(4, 4), textcoords="offset points", fontsize=8)
    axm.plot(src.X, src.Y, "*", color=tok("alert"), mec=ink(), ms=18, zorder=3)
    axm.set_title(f"{source}: mean dv/v {pd.Timestamp(period[0]):%Y-%m-%d} – "
                  f"{pd.Timestamp(period[1]):%Y-%m-%d}")
    axm.set_xlabel("longitude" if getattr(src, "coordinates", "DEG") == "DEG" else "X (m)")
    axm.set_ylabel("latitude" if getattr(src, "coordinates", "DEG") == "DEG" else "Y (m)")
    axm.set_aspect("equal" if getattr(src, "coordinates", "DEG") != "DEG"
                   else 1 / np.cos(np.radians(src.Y)))
    fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cm), ax=axm,
                 label=f"dv/v ({unit})" if unit else "dv/v")

    dmax = max(dist.values()) or 1.0
    cd = plt.get_cmap(tok("seq"))
    for p in sorted(pairs, key=dist.get):
        axt.plot(times, dvv.sel(pair=p).values, color=cd(0.85 * dist[p] / dmax), lw=0.8,
                 label=f"{_receiver(p, source).split('.')[1]} ({dist[p]:.0f} km)")
    axt.plot(times, dvv.median("pair").values, color=ink(), lw=1.8, label="median")
    axt.axvspan(pd.Timestamp(period[0]), pd.Timestamp(period[1]), color=tok("fill"), zorder=0)
    axt.set_ylabel(f"dv/v ({unit})" if unit else "dv/v")
    axt.set_title(f"{pair_type} {components} {mov_stack[0]}/{mov_stack[1]}, "
                  f"{len(pairs)} pairs" + (f", err ≤ {max_err}" if max_err is not None else ""))
    axt.legend(ncol=2 if len(pairs) > 8 else 1, loc="best")
    _dates(axt)
    fig.tight_layout()
    return _finish(fig, outfile, show)


def plot_virtual_sources(r, components="ZZ", mov_stack=("1D", "1D"), pair_type="CC",
                         max_err=None, stations=None, outfile=None, show=True):
    """One panel per station: dv/v of its pairs (grey) and their median (black).

    :param stations: stations to draw (default: every station of the file).
    :returns: the matplotlib Figure.
    """
    import matplotlib.pyplot as plt
    import pandas as pd

    ds = r.get_dvv_pairs(pair_type, components, mov_stack)
    if ds is None or ds.sizes.get("pair", 0) == 0:
        raise NothingToPlot(f"No {pair_type} {components} pairs for mov_stack {mov_stack}")
    if stations is None:
        stations = sorted({s.rsplit(".", 1)[0] for p in ds["pair"].values for s in str(p).split(":")})
    n = len(stations)
    ncol = min(3, n)
    nrow = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(5 * ncol, 2.6 * nrow),
                             sharex=True, sharey=True, squeeze=False)
    times = pd.to_datetime(ds["times"].values)
    for ax, st in zip(axes.flat, stations):
        _, dvv = _pairs(r, st, components, mov_stack, pair_type, max_err)
        for p in dvv["pair"].values:
            ax.plot(times, dvv.sel(pair=p).values, color=tok("faint"), lw=0.6)
        ax.plot(times, dvv.median("pair").values, color=ink(), lw=1.4)
        ax.set_title(f"{st} ({dvv.sizes['pair']} pairs)", fontsize=9)
    for ax in list(axes.flat)[n:]:
        ax.set_visible(False)
    for i, ax in enumerate(list(axes.flat)[:n]):
        _dates(ax)
        if i + ncol >= n:          # no panel below: show its dates
            ax.xaxis.set_tick_params(labelbottom=True)
    unit = "%" if ds.attrs.get("dvv_unit") == "percent" else ""
    fig.supylabel(f"dv/v ({unit})" if unit else "dv/v")
    fig.suptitle(f"Virtual sources: {pair_type} {components} {mov_stack[0]}/{mov_stack[1]}")
    fig.tight_layout()
    return _finish(fig, outfile, show)


def _dates(ax):
    import matplotlib.dates as mdates
    loc = mdates.AutoDateLocator(minticks=3, maxticks=7)
    ax.xaxis.set_major_locator(loc)
    ax.xaxis.set_major_formatter(mdates.ConciseDateFormatter(loc))


def _finish(fig, outfile, show):
    import matplotlib.pyplot as plt
    if outfile:
        fig.savefig(outfile, dpi=120, bbox_inches="tight")
    if show:
        plt.show()
    return fig
