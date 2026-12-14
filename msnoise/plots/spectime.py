r"""Plot: spectrum of the CCFs against time
---------------------------------------

The amplitude spectrum of each CCF of one pair, time going up. Shows which
frequencies carry the correlation and how the noise sources change with the
seasons: choose the filter, MWCS, stretching and WCT bands where the spectrum
is stable.

.. code-block:: sh

    msnoise cc plot spectime YA.UV05 YA.UV11
    msnoise cc plot spectime YA.UV05 YA.UV11 -a 10 -r 0.7:1.0

.. image:: /.static/spectime.png
    :alt: Example of msnoise cc plot spectime: spectrum of the CCFs of one pair against time

Data from :ref:`step_stack`.

Options
~~~~~~~

.. include:: /clickhelp/msnoise-cc-plot-spectime.rst
"""

import datetime
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
from matplotlib.widgets import Cursor
import numpy as np
from obspy.signal.filter import bandpass

from ..core.db import connect, get_logger
from ..core.workflow import build_movstack_datelist
from ..core.signal import prepare_abs_positive_fft
from . import finish, load_pair_ccf
from .theme import ink

def main(sta1, sta2, preprocessid=1, ccid=1, filterid=1, stackid=1, stackid_item=1,
         components="ZZ", ampli=5, show=True, outfile=None,  refilter=None,
         loglevel="INFO", **kwargs):
    """Plot the amplitude spectrum of the moving-stack CCFs of one pair against time.

    Same lineage selection as :func:`msnoise.plots.ccftime.main`.
    """
    logger = get_logger('msnoise.cc_plot_spectime', loglevel,
                        with_pid=True)

    db = connect()
    got = load_pair_ccf(db, logger, sta1, sta2, components, stackid_item,
                        refilter, preprocess=preprocessid, cc=ccid,
                        filter=filterid, stack=stackid)
    if got is None:
        return
    result, mov_stack, sta1, sta2, stack_total, band = got
    params = result.params
    if band:
        freqmin, freqmax = band
    start, end, datelist = build_movstack_datelist(db)

    pair = "_".join([sta1, sta2])

    # Convert times coord to matplotlib date numbers for y-axis
    _times_num = mdates.date2num(stack_total.coords["times"].values.astype("datetime64[ms]").astype(object))

    if stack_total.sizes["times"] == 0:
        logger.error("No CCF found for this request")
        return

    fig, ax = plt.subplots(1, 1, figsize=(12, 9))
    plt.subplots_adjust(bottom=0.06, hspace=0.3)

    for i, row in zip(_times_num, stack_total.values):
        line = row.copy()
        if np.all(np.isnan(line)):
            continue

        if refilter:
            line = bandpass(line, freqmin, freqmax, params.cc.cc_sampling_rate,
                            zerophase=True)

        freq, line = prepare_abs_positive_fft(line, params.cc.cc_sampling_rate)
        line /= line.max()

        ax.plot(freq, line * ampli + i, c=ink(), lw=1)

    low = float(params.filter.freqmin)
    high = float(params.filter.freqmax)

    ax.set_ylim(start-datetime.timedelta(days=ampli),
                end+datetime.timedelta(days=ampli))
    ax.yaxis.set_major_formatter(mdates.DateFormatter('%Y-%m-%d'))

    if "xlim" in kwargs:
        plt.xlim(kwargs["xlim"][0],kwargs["xlim"][1])

    ax.set_xlabel("Frequency [Hz]")
    ax.set_xscale('log')
    ax.grid()

    title = '%s : %s, %s\n Preprocess %i - CC %i - Filter %d (%.2f - %.2f Hz) - Stack %i (%s_%s)' %\
            (sta1, sta2, components, preprocessid, ccid,
             filterid, low, high, stackid, mov_stack[0], mov_stack[1])
    if refilter:
        title += ", Re-filtered (%.2f - %.2f Hz)" % (freqmin, freqmax)
    ax.set_title(title)

    if show:
        cursor = Cursor(ax, useblit=True, color='red', linewidth=1)  # noqa: F841
    finish(plt.gcf(), outfile, "spectime", result, show, logger,
           pair=pair, components=components, mov_stack=mov_stack)
