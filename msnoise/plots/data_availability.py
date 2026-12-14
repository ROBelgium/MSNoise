r"""Plot: data availability
-----------------------

Which stations have data on which days, from the data availability table
(:ref:`step_scan_archive`): a coloured mark per station and day with data.
Check it before processing: gaps here are gaps in every result.

.. code-block:: sh

    msnoise plot data-availability
    msnoise plot data-availability -c "?HZ"

.. image:: /.static/data_availability.png
    :alt: Example of msnoise plot data-availability: data per station and day

Options
~~~~~~~

.. include:: /clickhelp/msnoise-plot-data-availability.rst
"""

import datetime
import logging
import re

import numpy as np
import pandas as pd
import matplotlib.dates
import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
from matplotlib.dates import date2num
from pandas.plotting import register_matplotlib_converters

from ..core.db import connect, get_logger
from ..core.stations import get_data_availability, get_stations
from ..core.workflow import build_movstack_datelist
from .theme import tok

register_matplotlib_converters()


def main(chan, show=False, outfile=None, loglevel="INFO"):
    """Plot which station/channel has data on which day.

    :param chan: channel code (``HHZ``); ``?`` matches any character
        (``HH?``: all HH channels).
    """
    logger = get_logger('msnoise.plot_da', loglevel,
                        with_pid=True)
    db = connect()
    start, end, datelist = build_movstack_datelist(db)
    dates = []
    stations = []
    used_stations = get_stations(db, format="seed_id")
    if not len(used_stations):
        logging.info("There seems to be no configured stations\n"
                     "Did you run 'msnoise db update-loc-chan'\n"
                     "to populate the channels/location codes?")
        return
    # this is needed in case users use classic FDSN requests with ? as wildcard
    wild = "?" in chan
    matcher = re.compile(re.escape(chan).replace(r"\?", "."))
    for day in datelist:
        daystart = datetime.datetime.combine(day, datetime.time(0, 0, 0))
        dayend = datetime.datetime.combine(day, datetime.time(23, 59, 59))
        data = get_data_availability(db, starttime=daystart, endtime=dayend)
        for di in data:
            if wild and matcher.fullmatch(di.chan):
                pass
            elif di.chan != chan:
                continue
            _ = "%s.%s.%s.%s" % (di.net, di.sta, di.loc, di.chan)
            if _ in used_stations:
                stations.append(_)
                dates.append(di.starttime)

    data = pd.DataFrame({"stations": stations}, index=dates)
    data = data.groupby('stations')

    llen = (end-start).days + 1
    ngroups = len(data.groups.keys())
    matrix = np.zeros((ngroups, llen))
    start = datetime.datetime.combine(start, datetime.time(0, 0, 0))

    for i, group in enumerate(sorted(data.groups.keys())):
        new = True
        for di in data.groups[group]:
            if new:
                logger.info("Loading: %s : %s" % (group, di))
                new = False
            dt = (di-start).days
            matrix[i, dt] = 1

    gs = gridspec.GridSpec(2, 1, height_ratios=[4, 1])

    plt.figure(figsize=(12, 9))
    ax = plt.subplot(gs[0])
    from matplotlib.colors import ListedColormap, to_hex
    present = ListedColormap([tok("fill"), to_hex("C0")])      # 0: missing, 1: data
    plt.imshow(matrix, interpolation="none", aspect='auto', cmap=present,
               vmin=0, vmax=1, extent=(date2num(start), date2num(end),
                                        0, ngroups),
               origin='lower')
    plt.grid(False)                     # no grid over an image

    plt.yticks(np.arange(ngroups)+0.5, sorted(data.groups.keys()))
    ax.xaxis.set_major_locator(
        matplotlib.dates.MonthLocator())

    ax.xaxis.set_major_formatter(
        matplotlib.dates.DateFormatter('%Y-%m-%d')
    )
    plt.gcf().autofmt_xdate()

    ax = plt.subplot(gs[1], sharex=ax)
    plt.plot(datelist, np.sum(matrix, axis=0))
    ax.set_ylim((-0.1, np.amax(np.sum(matrix, axis=0))+0.1))
    plt.ylabel('N stations')
    plt.gcf().autofmt_xdate()
    plt.tight_layout()
    if outfile:
        if outfile.startswith("?"):
            now = datetime.datetime.now()
            now = now.strftime('data availability on %Y-%m-%d %H.%M.%S')
            outfile = outfile.replace('?', now)
        logger.info("output to: %s" % outfile)
        plt.savefig(outfile)
    if show:
        plt.show()
    else:
        plt.close()
