r"""Plot: interferogram
-------------------

The same CCFs as an image (lag × time, amplitude in colour): easier to read
than wiggles for long periods. Look for gaps, sudden changes (instrument,
station move, clock) and slow drifts of the coda.

.. code-block:: sh

    msnoise cc plot interferogram YA.UV06 YA.UV11
    msnoise cc plot interferogram YA.UV06 YA.UV11 -mi 2 -c ZE   # second mov_stack, ZE

.. image:: /.static/interferogram.png
    :alt: Example of msnoise cc plot interferogram: moving stacks of one pair against time, lag on the vertical axis

Data from :ref:`step_stack`.

Options
~~~~~~~

.. include:: /clickhelp/msnoise-cc-plot-interferogram.rst
"""
# plot interferogram
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.dates import AutoDateLocator, ConciseDateFormatter, date2num
from matplotlib.widgets import Cursor

from obspy.signal.filter import bandpass

from ..core.db import connect, get_logger
from ..core.config import get_config_set_details
from . import finish, load_pair_ccf
from .theme import ink, tok


def regular_rows(data, step):
    """*data* with one row every *step*, NaN where there is no stack: an image
    has equal rows, so a gap must keep its place on the time axis."""
    t = pd.DatetimeIndex(data.coords["times"].values)
    return data.reindex(times=pd.date_range(t[0], t[-1], freq=pd.to_timedelta(step)),
                        method="nearest", tolerance=pd.to_timedelta(step) / 4)


def main(sta1, sta2, preprocessid=1, ccid=1, filterid=1, stackid=1, stackid_item=1,
         components="ZZ", show=True,
         outfile=None, refilter=None, loglevel="INFO", **kwargs):
    """Plot the moving-stack CCFs of one pair as an image (lag × time).

    Same lineage selection as :func:`msnoise.plots.ccftime.main`.
    """
    logger = get_logger('msnoise.cc_plot_interferogram', loglevel,
                        with_pid=True)
    db = connect()
    got = load_pair_ccf(db, logger, sta1, sta2, components, stackid_item,
                        refilter, preprocess=preprocessid, cc=ccid,
                        filter=filterid, stack=stackid)
    if got is None:
        return
    result, mov_stack, sta1, sta2, data, band = got
    params = result.params
    if band:
        freqmin, freqmax = band
    fig = plt.figure(figsize=(12, 9))
    pair = "%s:%s" % (sta1, sta2)
    data = regular_rows(data, mov_stack[1])
    _t = date2num(data.coords["times"].values)
    _half = 0.5 * pd.to_timedelta(mov_stack[1]) / pd.Timedelta("1D")
    # each row centred on its label
    xextent = (_t[0] - _half, _t[-1] + _half, -params.cc.maxlag, params.cc.maxlag)
    ax = plt.subplot(111)
    if refilter:
        _arr = data.values.copy()
        for i in range(_arr.shape[0]):
            _arr[i] = bandpass(_arr[i], freqmin, freqmax, params.cc.cc_sampling_rate,
                               zerophase=True)
        data = data.copy(data=_arr)
    vmax = np.nanmax(data.values) * 0.9
    plt.imshow(data.values.T, extent=xextent, aspect="auto",
               interpolation='none', origin='lower', cmap=tok("div"),
               vmin=-vmax, vmax=vmax)
    plt.grid(False)                     # no grid over an image
    plt.ylabel("Lag Time (s)")
    plt.axhline(0, lw=0.5, c=ink())

    # concise labels: no repeated day when ticks fall within one day
    _loc = AutoDateLocator()
    ax.xaxis.set_major_locator(_loc)
    ax.xaxis.set_major_formatter(ConciseDateFormatter(_loc))

    filter_params = get_config_set_details(db, 'filter', filterid, format='AttribDict')
    if filter_params:
        low = float(filter_params.freqmin)
        high = float(filter_params.freqmax)
    else:
        low = high = 0.0

    if "ylim" in kwargs:
        plt.ylim(kwargs["ylim"][0],kwargs["ylim"][1])
    else:
        plt.ylim(-params.cc.maxlag, params.cc.maxlag)

    title = '%s : %s, %s, Filter %d (%.2f - %.2f Hz), Stack %i (%s_%s)' % \
            (sta1, sta2, components,
             filterid, low, high, stackid, mov_stack[0], mov_stack[1])
    if refilter:
        title += ", Re-filtered (%.2f - %.2f Hz)" % (freqmin, freqmax)
    plt.title(title)
    fig.autofmt_xdate()
    plt.tight_layout()
    if show:
        cursor = Cursor(ax, useblit=True, color=tok("alert"), linewidth=1)  # noqa: F841
    finish(plt.gcf(), outfile, "interferogram", result, show, logger,
           pair=pair, components=components, mov_stack=mov_stack)
