r"""Plot: amplitude of one channel (envelopes, noise classes), SARA
-------------------------------------------------------------

From the outputs of :mod:`msnoise.s22_amplitude_compute`:

- ``envelope``: RSAM of each envelope band (mean per ``--window``), log scale;
- ``classes``: noise class of each window of the distribution statistics
  (Groos & Ritter 2009), one row per stats band;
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


def _panel_classes(ax, r, seed_id, start, end):
    from ..core.amplitude import CLASS_NAMES
    st = r.get_amplitude_stats(seed_id, start, end)
    if st is None:
        ax.text(0.5, 0.5, "no distribution", transform=ax.transAxes, ha="center")
        return
    c = st["noise_class"]
    t = c["times"].values
    bands = list(st["band"].values)
    for ib, b in enumerate(bands):
        v = c.isel(band=ib).values
        for k, col in CLASS_COLORS.items():
            m = v == k
            if m.any():
                ax.scatter(t[m], np.full(m.sum(), ib), s=6, marker="s", color=col,
                           label=CLASS_NAMES[k] if ib == 0 else None, linewidths=0)
    ax.set_yticks(range(len(bands)), [f"{b} Hz" for b in bands])
    ax.set_ylim(-0.6, len(bands) - 0.4)
    ax.set_title("Noise class per window (Groos & Ritter 2009)", fontsize=9)
    ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=7, markerscale=2)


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
               color=CLASS_COLORS.get(names[col], "#999999"), label=col)
        bottom += frac[col].values
    ax.set_ylim(0, 1)
    ax.set_ylabel("fraction of windows")
    ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=7)


def main(seed_id, amplitude_id=1, plot_type="all", band=None, start=None, end=None,
         window="10min", show=False, outfile=None, loglevel="INFO"):
    """Plot envelopes, noise classes and class fractions of *seed_id* (NET.STA.LOC.CHAN)."""
    logger = get_logger("msnoise.plot_amplitude", loglevel, with_pid=True)
    if plot_type not in ("envelope", "classes", "fractions", "all"):
        raise ValueError(f"type must be envelope, classes, fractions or all, not {plot_type!r}")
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
                _panel_classes(ax, r, seed_id, start, end)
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
    ax.plot(sara["times"].values, v, lw=0.8, color="k")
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
