"""Plots of CCF-based source location (:func:`msnoise.core.srcloc.locate_ccfs`).

- :func:`plot_locate_map`: one window (or a period mean) with stations, peak
  and uncertainty ellipse;
- :func:`plot_locate_track`: peak position and contrast versus time;
- :func:`plot_locate_density`: 2-D histogram of the peaks over a period;
- :func:`plot_hyperbolas`: per pair, the locus of the lag of the CCF
  maximum (Nowé et al. 2021 diagnostic);
- :func:`plot_vscan`: scanned velocity metric versus time.

All take the Dataset returned by ``locate_ccfs`` / ``MSNoiseResult.locate``
and draw in the local plane (km); station labels and lon/lat ticks come from
the Dataset.
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse

__all__ = ["plot_locate_map", "plot_locate_track", "plot_locate_density",
           "plot_hyperbolas", "plot_vscan"]


def _km(ds):
    """Scale (divisor) and unit of the plane axes: km above 5 km aperture."""
    span = float(max(np.ptp(ds.x.values), np.ptp(ds.y.values)))
    return (1000.0, "km") if span > 5000 else (1.0, "m")


def _stations(ax, ds, k):
    ax.plot(ds.station_x / k, ds.station_y / k, "v", color="k", ms=6, mec="w")
    for n, x, y in zip(ds.station.values, ds.station_x.values, ds.station_y.values):
        ax.annotate(str(n).split(".")[-1], (x / k, y / k), xytext=(3, 3),
                    textcoords="offset points", fontsize=7)


def plot_locate_map(ds, time=None, start=None, end=None, ax=None, cmap="viridis",
                    show=False, outfile=None):
    """Map of one window (*time*) or the mean over *start*–*end*.

    The mean of ``product`` maps is a mean of probabilities (not a joint
    probability): it shows where sources were, not one source's uncertainty.
    """
    if "map" not in ds:
        raise ValueError("no maps in this Dataset (save_maps=False)")
    k, unit = _km(ds)
    if time is not None:
        m = ds["map"].sel(times=np.datetime64(time, "ns"), method="nearest")
        title = str(m.times.values)[:16]
        row = ds.sel(times=m.times)
    else:
        sel = ds["map"].sel(times=slice(start, end))
        m = sel.mean("times")
        title = f"mean {str(sel.times.values[0])[:10]} – {str(sel.times.values[-1])[:10]} " \
                f"({sel.sizes['times']} windows)"
        row = None
    own = ax is None
    if own:
        fig, ax = plt.subplots(figsize=(6.5, 5.5))
    im = ax.pcolormesh(ds.x / k, ds.y / k, m, cmap=cmap, shading="auto")
    plt.colorbar(im, ax=ax, label=ds.attrs.get("map_type", "map"))
    _stations(ax, ds, k)
    if row is not None:
        ax.plot(float(row.peak_x) / k, float(row.peak_y) / k, "+", color="r", ms=14, mew=2)
        if np.isfinite(float(row.unc68_major)):
            ax.add_patch(Ellipse((float(row.peak_x) / k, float(row.peak_y) / k),
                                 2 * float(row.unc68_major) / k, 2 * float(row.unc68_minor) / k,
                                 angle=90 - float(row.unc68_az), fill=False, color="r"))
    ax.set_aspect("equal")
    ax.set_xlabel(f"x east ({unit})")
    ax.set_ylabel(f"y north ({unit})")
    ax.set_title(f"{ds.attrs.get('components', '')} {ds.attrs.get('mov_stack', '')} {title}",
                 fontsize=9)
    if own:
        fig.tight_layout()
        if outfile:
            fig.savefig(outfile, dpi=150)
        if show:
            plt.show()
    return ax


def plot_locate_track(ds, min_contrast=None, show=False, outfile=None):
    """Peak x, y (km or m) and contrast versus time, coloured by contrast."""
    k, unit = _km(ds)
    c = ds.contrast.values
    ok = np.isfinite(c) & ~ds.edge.values.astype(bool)
    if min_contrast is not None:
        ok &= c >= min_contrast
    t = pd.to_datetime(ds.times.values)
    fig, axs = plt.subplots(3, 1, sharex=True, figsize=(9, 6))
    for ax, v, lab in ((axs[0], ds.peak_x.values / k, f"x ({unit})"),
                       (axs[1], ds.peak_y.values / k, f"y ({unit})")):
        ax.scatter(t[ok], v[ok], c=c[ok], s=8, cmap="viridis")
        ax.set_ylabel(lab)
    axs[2].plot(t, c, ".", ms=3, color="0.4")
    axs[2].set_ylabel("contrast")
    if min_contrast is not None:
        axs[2].axhline(min_contrast, color="r", lw=0.8)
    fig.tight_layout()
    if outfile:
        fig.savefig(outfile, dpi=150)
    if show:
        plt.show()
    return fig


def plot_locate_density(ds, start=None, end=None, min_contrast=None, bins=None,
                        ax=None, show=False, outfile=None):
    """2-D histogram of the peaks over a period, weighted by contrast
    (``mode="product"``: counted; its contrast is a ratio of probabilities and
    one window would hold all the weight)."""
    k, unit = _km(ds)
    d = ds.sel(times=slice(start, end))
    ok = np.isfinite(d.contrast.values) & ~d.edge.values.astype(bool)
    if min_contrast is not None:
        ok &= d.contrast.values >= min_contrast
    own = ax is None
    if own:
        fig, ax = plt.subplots(figsize=(6.5, 5.5))
    bins = bins or [np.append(ds.x.values, ds.x.values[-1] + float(ds.attrs.get("dx_m", 1))) / k,
                    np.append(ds.y.values, ds.y.values[-1] + float(ds.attrs.get("dx_m", 1))) / k]
    count = ds.attrs.get("mode") == "product"
    h = ax.hist2d(d.peak_x.values[ok] / k, d.peak_y.values[ok] / k, bins=bins,
                  weights=None if count else d.contrast.values[ok], cmap="magma_r", cmin=1e-9)
    plt.colorbar(h[3], ax=ax, label="number of windows" if count else "sum of contrast")
    _stations(ax, ds, k)
    ax.set_aspect("equal")
    ax.set_xlabel(f"x east ({unit})")
    ax.set_ylabel(f"y north ({unit})")
    ax.set_title(f"peaks: {int(ok.sum())} of {d.sizes['times']} windows", fontsize=9)
    if own:
        fig.tight_layout()
        if outfile:
            fig.savefig(outfile, dpi=150)
        if show:
            plt.show()
    return ax


def plot_hyperbolas(ds, lags, velocity, ax=None, background=None, show=False,
                    outfile=None):
    """Hyperbolas ``t(x->b) - t(x->a) = lag`` of each pair (constant velocity).

    :param lags: ``{pair: lag_s}`` (:func:`msnoise.core.srcloc.hyperbola_lags`).
    :param background: optional 2-D map drawn below (e.g. a period mean).
    """
    k, unit = _km(ds)
    names = list(ds.station.values)
    sx, sy = ds.station_x.values, ds.station_y.values
    X, Y = np.meshgrid(ds.x.values, ds.y.values)
    own = ax is None
    if own:
        fig, ax = plt.subplots(figsize=(6.5, 5.5))
    if background is not None:
        ax.pcolormesh(ds.x / k, ds.y / k, background, cmap="Greys", shading="auto")
    colors = plt.cm.tab10(np.linspace(0, 1, 10))
    for n, (pair, lag) in enumerate(lags.items()):
        a, b = (".".join(s.split(".")[:2]) for s in pair.split(":"))
        if a not in names or b not in names:
            continue
        i, j = names.index(a), names.index(b)
        f = (np.hypot(X - sx[j], Y - sy[j]) - np.hypot(X - sx[i], Y - sy[i])) / velocity - lag
        ax.contour(X / k, Y / k, f, levels=[0], colors=[colors[n % 10]], linewidths=1)
    _stations(ax, ds, k)
    ax.set_aspect("equal")
    ax.set_xlabel(f"x east ({unit})")
    ax.set_ylabel(f"y north ({unit})")
    ax.set_title(f"hyperbolas, v = {velocity:g} m/s, {len(lags)} pairs", fontsize=9)
    if own:
        fig.tight_layout()
        if outfile:
            fig.savefig(outfile, dpi=150)
        if show:
            plt.show()
    return ax


def plot_vscan(ds, show=False, outfile=None):
    """Velocity-scan metric per window (image) and the chosen velocity."""
    if "vscan" not in ds:
        raise ValueError("no velocity scan in this Dataset")
    fig, ax = plt.subplots(figsize=(9, 3.5))
    t = pd.to_datetime(ds.times.values)
    ax.pcolormesh(t, ds.v.values, ds.vscan.values.T, shading="auto", cmap="viridis")
    ax.plot(t, ds.v_used.values, "r.", ms=3)
    ax.set_ylabel("velocity (m/s)")
    fig.tight_layout()
    if outfile:
        fig.savefig(outfile, dpi=150)
    if show:
        plt.show()
    return fig
