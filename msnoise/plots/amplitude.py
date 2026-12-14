r"""Plot: amplitude, noise classes and SARA
---------------------------------------

From the outputs of :mod:`msnoise.s22_amplitude_compute`:

- ``envelope``: RSAM of each envelope band (mean per ``--window``), log scale;
- ``classes``: peak factor of each window of the distribution statistics
  (Gaussian = 1.5; log scale for a wide range), coloured by its noise class (Groos & Ritter
  2009), for one stats band (``--band``, default the first);
- ``fractions``: fraction of the windows in each class, per day;
- ``all``: the three panels.

``plot-sara``: amplitude ratio of one band at two channels (median-normalised
by default).

.. code-block:: sh

    msnoise stats plot-amplitude XX.AAA..HHZ -o aaa.png
    msnoise stats plot-amplitude XX.AAA..HHZ --type classes --start 2019-07-01
    msnoise stats plot-sara XX.AAA..HHZ XX.BBB..HHZ --band 5-15 --window 10min

Options
~~~~~~~

.. include:: /clickhelp/msnoise-stats-plot-amplitude.rst

.. include:: /clickhelp/msnoise-stats-plot-sara.rst
"""
import matplotlib.pyplot as plt
import numpy as np

from ..core.db import connect, get_logger
from .theme import ink

#: colours of the noise classes (-1 no data is not drawn)
CLASS_COLORS = {0: "#bbbbbb", 1: "#1a9850", 2: "#91cf60", 3: "#fee08b", 4: "#d73027",
                5: "#4575b4", 6: "#984ea3", 10: "#000000", 11: "#555555",
                12: "#8c510a", 13: "#f781bf"}


def _result(amplitude_id):
    from ..results import MSNoiseResult
    db = connect()
    return db, MSNoiseResult.from_ids(db, amplitude=amplitude_id)


def _panel_envelope(ax, r, seed_id, start, end, window):
    ssam = r.get_ssam(seed_id, start, end, window=window)
    if ssam is None:
        ax.text(0.5, 0.5, "no envelope", transform=ax.transAxes, ha="center")
        return
    for b in ssam["band"].values:
        ax.semilogy(ssam["times"].values, ssam.sel(band=b).values, lw=0.8,
                    label=f"{b} Hz")
    ax.set_ylabel(f"RSAM ({window}) [{ssam.attrs.get('units', '')}]".replace(" []", ""))
    ax.legend(loc="upper left", fontsize=8, ncol=4)
    ax.grid(True, which="both", alpha=0.3)


def _short(name):
    """'NC4 positive kurtosis (transients)' → 'NC4 transients'."""
    short = {1: "Gaussian", 2: "small deviations", 3: "moderate kurtosis", 4: "transients",
             5: "negative kurtosis", 6: "asymmetric", 10: "zero trace", 11: "mainly zero",
             12: "extreme / clipping", 13: "artefacts", 0: "unclassified", -1: "no data"}
    from ..core.amplitude import CLASS_NAMES
    k = {v: c for c, v in CLASS_NAMES.items()}.get(name, name)
    return (f"NC{k} " if isinstance(k, int) and k > 0 else "") + short.get(k, str(name))


def _panel_classes(ax, r, seed_id, start, end, band=None):
    from ..core.amplitude import CLASS_NAMES
    st = r.get_amplitude_stats(seed_id, start, end)
    if st is None:
        ax.text(0.5, 0.5, "no distribution", transform=ax.transAxes, ha="center")
        return
    b = band if band is not None else str(st["band"].values[0])
    s = st.sel(band=b if isinstance(b, str) else f"{b[0]:g}-{b[1]:g}")
    t, pf, c = s["times"].values, s["pf"].values, s["noise_class"].values
    for k, col in CLASS_COLORS.items():
        m = (c == k) & np.isfinite(pf)
        if m.any():
            ax.scatter(t[m], pf[m], s=5, color=col, label=_short(CLASS_NAMES[k]), linewidths=0)
    ax.axhline(1.5, color="0.4", lw=0.8, ls="--")
    ok = np.isfinite(pf) & (pf > 0)
    if ok.any() and np.nanmax(pf[ok]) / np.nanmin(pf[ok]) > 3:   # log only for a wide range
        ax.set_yscale("log")
    ax.set_ylabel("peak factor I99/I95")
    ax.set_title(f"Noise class per window, {b} Hz (Groos & Ritter 2009; Gaussian: 1.5)",
                 fontsize=9)
    ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=7, markerscale=2.5)


def _panel_fractions(ax, r, seed_id, start, end, band):
    from ..core.amplitude import CLASS_NAMES
    frac = r.get_noise_class_counts(seed_id, band, start, end)
    if frac is None or frac.empty:
        ax.text(0.5, 0.5, "no classes", transform=ax.transAxes, ha="center")
        return
    names = {v: k for k, v in CLASS_NAMES.items()}
    bottom = np.zeros(len(frac))
    for col in frac.columns:
        ax.bar(frac.index, frac[col].values, bottom=bottom, width=0.9, align="edge",
               color=CLASS_COLORS.get(names[col], "#999999"), label=_short(col))
        bottom += frac[col].values
    ax.set_ylim(0, 1)
    ax.set_ylabel("fraction of windows")
    ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=7)


TSA_TYPES = ("timeseries", "clockplot", "hourmap", "gridmap", "dailyplot", "seasonal",
             "calendar", "decomposition", "breaks", "periodogram", "overview")


def main(seed_id, amplitude_id=1, plot_type="all", band=None, start=None, end=None,
         window="10min", show=False, outfile=None, loglevel="INFO", time_zone="UTC",
         split=None):
    """Plot envelopes, noise classes and class fractions of *seed_id* (NET.STA.LOC.CHAN);
    or, with a *plot_type* of :mod:`msnoise.plots.tsa`, that plot of the RSAM of
    envelope *band* (*window* means, *time_zone*, *split*)."""
    logger = get_logger("msnoise.plot_amplitude", loglevel, with_pid=True)
    if plot_type in TSA_TYPES:
        from . import psd_rms as pr
        db, r = _result(amplitude_id)
        try:
            env = r.get_envelope(seed_id, start, end)
            if env is None:
                logger.error(f"No envelope for {seed_id} in amplitude_{amplitude_id}.")
                return None
            b = band or str(env["band"].values[0])
            rsam = r.get_rsam(seed_id, b, start, end, window=window).to_series()
        finally:
            db.close()
        unit = env["ENV"].attrs.get("units", "")
        data = {seed_id: rsam.to_frame(f"RSAM {b} Hz")}
        kw = dict(scale=1.0, unit=unit, time_zone=time_zone, show=show, outfile=outfile)
        if plot_type in ("timeseries", "clockplot", "hourmap", "gridmap", "dailyplot"):
            fn = getattr(pr, f"plot_{plot_type}")
            extra = {"split_date": split} if plot_type in ("clockplot", "dailyplot") else {}
            return fn(data, **kw, **extra)
        return pr._plot_generic(plot_type, data, split_date=split, **kw)
    if plot_type not in ("envelope", "classes", "fractions", "all"):
        raise ValueError(f"type must be envelope, classes, fractions, all or one of {TSA_TYPES}, "
                         f"not {plot_type!r}")
    db, r = _result(amplitude_id)
    try:
        if r.get_envelope(seed_id, start, end) is None and \
                r.get_amplitude_stats(seed_id, start, end) is None:
            logger.error(f"No amplitude output for {seed_id} in amplitude_{amplitude_id}: "
                         "run 'msnoise stats compute-amplitude' first (or check the "
                         "SEED id NET.STA.LOC.CHAN).")
            return None
        panels = ["envelope", "classes", "fractions"] if plot_type == "all" else [plot_type]
        fig, axes = plt.subplots(len(panels), 1, figsize=(10, 2.8 * len(panels) + 0.6),
                                 sharex=True, squeeze=False,
                                 layout="constrained")
        for ax, p in zip(axes[:, 0], panels):
            if p == "envelope":
                _panel_envelope(ax, r, seed_id, start, end, window)
            elif p == "classes":
                _panel_classes(ax, r, seed_id, start, end, band)
            else:
                _panel_fractions(ax, r, seed_id, start, end, band)
        fig.suptitle(f"{seed_id} — amplitude_{amplitude_id}")
        plt.setp(axes[-1, 0].get_xticklabels(), rotation=30, ha="right")
    finally:
        db.close()
    if outfile:
        logger.info(f"Saving to: {outfile}")
        fig.savefig(outfile)
    if show:
        plt.show()
    return fig


def main_sara(seed_a, seed_b, band, amplitude_id=1, start=None, end=None,
              window="10min", normalise="median", show=False, outfile=None,
              loglevel="INFO"):
    """Plot the SARA of *band* between *seed_a* and *seed_b* (A/B)."""
    logger = get_logger("msnoise.plot_sara", loglevel, with_pid=True)
    db, r = _result(amplitude_id)
    try:
        sara = r.get_sara_ratio(seed_a, seed_b, band, start, end,
                                normalise=normalise, window=window)
    finally:
        db.close()
    if sara is None or sara.size == 0:
        logger.error(f"No envelopes of band {band} for {seed_a} and {seed_b} in "
                     f"amplitude_{amplitude_id}.")
        return None
    fig, ax = plt.subplots(figsize=(10, 3.6), layout="constrained")
    v = sara.values
    ax.plot(sara["times"].values, v, lw=0.8, color=ink())
    lo, hi = np.nanmin(v), np.nanmax(v)
    if lo > 0 and hi / lo > 10:          # log scale only for a wide range
        ax.set_yscale("log")
    ax.axhline(1.0, color="0.5", lw=0.8, ls="--")
    ax.set_ylabel(f"{seed_a} / {seed_b}")
    ax.grid(True, which="both", alpha=0.3)
    ax.set_title(f"SARA {band} Hz, {window or 'raw'} windows, "
                 f"normalise={normalise}", fontsize=10)
    plt.setp(ax.get_xticklabels(), rotation=30, ha="right")
    if outfile:
        logger.info(f"Saving to: {outfile}")
        fig.savefig(outfile)
    if show:
        plt.show()
    return fig
