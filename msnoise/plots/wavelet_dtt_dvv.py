r"""Plot: dv/v (wavelet coherence)
------------------------------

Two styles (``--visualize``):

- ``timeseries`` (default): the network dv/v against time, one panel per
  moving stack (from :ref:`step_dvv`);
- ``heatmap``: dt/t (= −dv/v), error and coherence of one pair against time
  and frequency (from :ref:`step_wct_dtt`): see which frequencies, hence
  depths, change.

.. code-block:: sh

    msnoise cc dtt dvv plot wavelet-dvv
    msnoise cc dtt dvv plot wavelet-dvv -v heatmap -f 1 -w 1 -d 1

.. image:: /.static/wavelet_dvv.png
    :alt: Example wavelet dv/v plot: network dv/v against time for two moving stacks

.. image:: /.static/wavelet_heatmap.png
    :alt: Example wavelet heatmap: dt/t, error and coherence of one pair against time and frequency

Options
~~~~~~~

.. include:: /clickhelp/msnoise-cc-dtt-dvv-plot-wavelet-dvv.rst
"""

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.dates as mdates

from ..core.db import connect, get_logger
from ..core.stations import get_station_pairs
from . import dvv_timeseries, find_result, finish, mov_stacks_of
from .theme import tok


def _plot_heatmap(result, mov_stack, comp, logger):
    """2-D time × frequency heatmap for the first available pair."""
    db = result._db
    ds = None
    pair_label = ""
    for sta1, sta2 in get_station_pairs(db):
        for loc1 in sta1.locs():
            s1 = "%s.%s.%s" % (sta1.net, sta1.sta, loc1)
            for loc2 in sta2.locs():
                s2 = "%s.%s.%s" % (sta2.net, sta2.sta, loc2)
                try:
                    ds = result.get_wct_dtt(f"{s1}:{s2}", comp, mov_stack)
                    pair_label = "%s – %s" % (s1, s2)
                    break
                except FileNotFoundError:
                    continue
            if ds is not None:
                break
        if ds is not None:
            break

    if ds is None:
        logger.error("No WCT-DTT data found for heatmap.")
        return None

    var = "DTT" if "DTT" in ds else "dtt"
    dtt_df = (ds[var].to_dataframe()
              .unstack(level="frequency")
              .droplevel(0, axis=1))
    full_idx = dtt_df.index
    freqs = dtt_df.columns.astype(float)

    fig, axes = plt.subplots(3, 1, figsize=(14, 10), sharex=True)
    variables = [("dtt", "dt/t (= −dv/v)", tok("div"), None, None),         # diverging around 0
                 ("err", "Error", tok("seq"), 0, None),
                 ("coh", "Coherence", tok("seq"), 0, 1)]

    for ax, (var, label, cmap, vmin, vmax) in zip(axes, variables):
        var = var.upper() if var.upper() in ds else var   # DTT, ERR, COH
        vdf = (ds[var].to_dataframe()
               .unstack(level="frequency")
               .droplevel(0, axis=1))
        vdata = np.ma.masked_invalid(vdf.values)
        if vmin is None:
            vmin = np.nanpercentile(vdf.values, 2)
        if vmax is None:
            vmax = np.nanpercentile(vdf.values, 98)
        if var.lower() == "dtt":            # the middle colour is zero
            vmax = max(abs(vmin), abs(vmax))
            vmin = -vmax
        mesh = ax.pcolormesh(full_idx, freqs, vdata.T,
                             cmap=cmap, vmin=vmin, vmax=vmax)
        cb = fig.colorbar(mesh, ax=ax, shrink=0.8)
        cb.set_label(label, rotation=270, labelpad=15)
        ax.set_ylabel("Frequency (Hz)")
        ax.set_title(var.upper())

    axes[-1].set_xlabel("Date")
    axes[-1].xaxis.set_major_formatter(mdates.DateFormatter("%Y-%m"))
    axes[-1].xaxis.set_major_locator(mdates.MonthLocator(interval=2))
    plt.setp(axes[-1].get_xticklabels(), rotation=45)

    stack_label = "%s_%s" % (mov_stack[0], mov_stack[1])
    fig.suptitle("WCT dt/t – %s  %s  stack=%s" % (pair_label, comp, stack_label),
                 fontsize=13)
    plt.tight_layout()
    plt.subplots_adjust(top=0.93)
    return fig


def main(mov_stackid=0, components="ZZ", pair_type="CC", filterid=1, wctid=1, dttid=1,
         refstackid=None, dvvid=1, visualize="timeseries", show=True,
         outfile=None, loglevel="INFO"):
    """Network dv/v of the ``wavelet_dtt_dvv`` step against time
    (``timeseries``), or dt/t, error and coherence of the first pair against
    time and frequency (``heatmap``, from ``wavelet_dtt``).

    :param mov_stackid: 1-based moving stack (0: all; heatmap: the first).
    :param components: comma-separated component pairs.
    :param refstackid: ``refstack`` set (``None``: the first lineage found).
    :param outfile: save path (``?``: automatic name).
    """
    logger = get_logger("msnoise.cc_dtt_plot_wct", loglevel, with_pid=True)
    db = connect()
    try:
        steps = [f"filter_{filterid}", f"wavelet_{wctid}", f"wavelet_dtt_{dttid}"]
        if visualize == "heatmap":
            result = find_result(db, "wavelet_dtt", steps, refstackid)
        else:
            result = find_result(db, "wavelet_dtt_dvv",
                                 steps + [f"wavelet_dtt_dvv_{dvvid}"], refstackid)
        logger.info("Using lineage: %s", "/".join(result.lineage_names))
        p = result.params
        mov_stacks = mov_stacks_of(p, mov_stackid)
        comps = [c.strip() for c in components.split(",")]
        if visualize == "heatmap":
            fig = _plot_heatmap(result, mov_stacks[0], comps[0], logger)
            if fig is None:
                return
        else:
            title = ("%s  |  Filter %d (%.2f–%.2f Hz)  |  WCT [%.2f–%.2f Hz band]"
                     % (",".join(comps), filterid, p.filter.freqmin, p.filter.freqmax,
                        p.wavelet_dtt.wct_dtt_freqmin, p.wavelet_dtt.wct_dtt_freqmax))
            fig = dvv_timeseries(result, mov_stacks, comps, pair_type, title,
                                 logger, stack_index=mov_stackid)
        finish(fig, outfile, "dvv_wavelet", result, show, logger,
               components=",".join(comps), extra=visualize)
    finally:
        db.close()
