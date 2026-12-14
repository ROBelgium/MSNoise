r"""Plot: references against distance
---------------------------------

The reference CCF of every pair at its interstation distance (a record
section). The direct waves line up on straight lines whose slope is the
apparent velocity: use it to set ``dtt_v`` / ``stretching_v`` / ``wct_v`` and
the start of the coda window (``dynamic`` lag). ``--virtual-source`` keeps the
pairs of one station (``STA``, ``NET.STA`` or ``NET.STA.LOC``): a virtual-source
gather, flipped where needed so that positive lags are waves leaving the source.

.. code-block:: sh

    msnoise cc plot distance
    msnoise cc plot distance -r 0.1:0.5 --virtual-source UCC

.. image:: /.static/distance.png
    :alt: Example of msnoise cc plot distance: reference CCFs of all pairs against interstation distance

Data from :ref:`step_refstack`.

Options
~~~~~~~

.. include:: /clickhelp/msnoise-cc-plot-distance.rst
"""

import matplotlib.pyplot as plt
from obspy import Trace
from ..core.db import connect, get_logger
from ..core.stations import get_interstation_distance, get_station_pairs
from ..core.workflow import get_refstack_lineage_for_filter
from ..results import MSNoiseResult, _station_matches
from . import finish

import numpy as np
from .theme import ink

def main(filterid, components, ampli=1, show=True, outfile=None,
         refilter=None, virtual_source=None, loglevel="INFO", **kwargs):
    """Plot the reference CCFs of every pair against interstation distance.

    :param refilter: ``"fmin:fmax"`` band-pass before plotting.
    :param virtual_source: keep only the pairs that include this station.
    """
    logger = get_logger('msnoise.plotdistance_child', loglevel,
                        with_pid=True)
    db = connect()

    lineage = get_refstack_lineage_for_filter(db, filterid)
    result = MSNoiseResult.from_names(db, lineage)
    params = result.params

    cc_sampling_rate = float(params.cc.cc_sampling_rate)
    maxlag = float(params.cc.maxlag)
    from ..core.workflow import get_t_axis
    taxis = get_t_axis(params)

    pairs = get_station_pairs(db)

    if refilter:
        freqmin, freqmax = refilter.split(':')
        freqmin = float(freqmin)
        freqmax = float(freqmax)

    plt.figure()
    dists = []
    for pair in pairs:
        station1, station2 = pair
        # TODO get distance for LOCids!!
        try:
            dist = get_interstation_distance(station1, station2,
                                             station1.coordinates)
        except ValueError as e:     # degrees against metres
            logger.warning("%s: pair skipped" % e)
            continue
        if dist == 0 and station1 != station2:
            logger.warning("Distance is 0.0 km for %s.%s:%s.%s" % (station1.net, station1.sta, station2.net, station2.sta))
        for loc1 in station1.locs():
            for loc2 in station2.locs():
                sta1 = "%s.%s.%s" % (station1.net, station1.sta, loc1)
                sta2 = "%s.%s.%s" % (station2.net, station2.sta, loc2)

                flip = False
                if virtual_source is not None:
                    if _station_matches(virtual_source, sta1):
                        receiver = station2.sta
                    elif _station_matches(virtual_source, sta2):
                        receiver, flip = station1.sta, True   # source second: flip,
                    else:                                      # positive lags = from the source
                        continue

                try:
                    ds = result.get_ref(f"{sta1}:{sta2}", components)
                    ref = Trace(data=ds.values.copy())
                    ref.stats.sampling_rate = cc_sampling_rate
                except FileNotFoundError as fullpath:
                    logger.error("FILE DOES NOT EXIST: %s, skipping" % fullpath)
                    continue

                if refilter:
                    ref.detrend("simple")
                    ref.taper(0.02)
                    ref.filter("bandpass", freqmin=freqmin, freqmax=freqmax,
                               zerophase=True)
                ref.normalize()
                ref = ref.data * ampli
                if flip:
                    ref = ref[::-1]
                plt.plot(taxis, ref + dist, c=ink(), lw=0.4)
                dists.append(dist)
                if virtual_source is not None:
                    plt.annotate(receiver, (taxis[-1], dist), xytext=(3, 0),
                                 textcoords="offset points", fontsize=7, va="center",
                                 annotation_clip=False)

    plt.ylabel("Interstation Distance in km")
    plt.xlabel("Lag Time")
    low = float(params.filter.freqmin)
    high = float(params.filter.freqmax)
    title = '%s, Filter %d (%.2f - %.2f Hz)' % \
            (components, filterid, low, high,)
    if refilter:
        title += ", Re-filtered (%.2f - %.2f Hz)" % (freqmin, freqmax)
    if virtual_source is not None:
        title = "Virtual source %s\n%s" % (virtual_source, title)
    plt.title(title)


    if not dists:
        from . import NothingToPlot
        raise NothingToPlot("No reference CCF to plot"
                            + (f" for virtual source {virtual_source!r}" if virtual_source else ""))
    colors = ['r', 'g', 'b']
    for i, velocity in enumerate([3.0, 2.0, 1.0]):
        plt.plot([0, -1*np.max(dists)/velocity], [0, np.max(dists)],
                 c=colors[i], label='%.1f $km s^{-1}$' % velocity)
        plt.plot([0, np.max(dists)/velocity], [0, np.max(dists)], c=colors[i])

    if "xlim" in kwargs:
        plt.xlim(kwargs["xlim"][0], kwargs["xlim"][1])
    else:
        plt.xlim(-maxlag, maxlag)
    plt.xlabel("Time Lag (s)" + (", positive: away from the source" if virtual_source else ""))
    plt.grid(True)
    plt.legend(loc=4)
    finish(plt.gcf(), outfile, "distance", result, show, logger,
           components=components)
