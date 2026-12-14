r"""Plot: dt against t for one day
------------------------------

The MWCS delays of one pair and day against lag time, with the two fitted
lines of :ref:`step_mwcs_dtt` (``m``: free intercept, ``m0``: through the
origin). The slope is dt/t = −dv/v; a large intercept points to a clock
error.

.. code-block:: sh

    msnoise cc dtt plot mwcs-dtt-day BE.UCC.-- BE.MEM.-- 2023-06-15 -f 1 -w 1 -d 1

.. image:: /.static/dtt.png
    :alt: Example of msnoise cc dtt plot mwcs-dtt-day: MWCS delays against lag and the fitted line

Data from :ref:`step_mwcs_dtt`.

Options
~~~~~~~

.. include:: /clickhelp/msnoise-cc-dtt-plot-mwcs-dtt-day.rst
"""

from .theme import ink, tok
import matplotlib.pyplot as plt
import numpy as np

from ..core.db import connect, get_logger
from ..core.stations import check_stations_uniqueness, get_interstation_distance, get_station
from ..results import MSNoiseResult
from . import finish

def main(sta1, sta2, filterid=1, components="ZZ", day=None,
         preprocessid=1, ccid=1, stackid=1, stackid_item=1, refstackid=1,
         mwcsid=1, mwcsdttid=1,
         show=True, outfile=None, loglevel="INFO"):
    """Plot dt vs t scatter and regression lines for a single day.

    :param sta1: Station 1 (NET.STA.LOC).
    :param sta2: Station 2 (NET.STA.LOC, ≥ sta1 alphabetically).
    :param filterid: Filter set number.
    :param components: Component pair string.
    :param day: Date string in ``YYYY-MM-DD`` format.
    :param preprocessid: Preprocessing step set number.
    :param ccid: CC step set number.
    :param stackid: Stack step set number.
    :param stackid_item: 1-based index into ``params.stack.mov_stack``.
    :param mwcsid: MWCS step set number.
    :param mwcsdttid: MWCS-DTT step set number.
    :param show: Display interactively.
    :param outfile: Save path (``?`` = auto-name).
    :param loglevel: Logging verbosity.
    """
    logger = get_logger("msnoise.cc_dtt_plot_dtt", loglevel, with_pid=True)
    db = connect()

    if sta2 < sta1:
        logger.error("Stations STA1 STA2 should be sorted alphabetically")
        return

    sta1 = check_stations_uniqueness(db, sta1)
    sta2 = check_stations_uniqueness(db, sta2)

    # MWCS result — for raw scatter points
    mwcs_result = MSNoiseResult.from_ids(db, preprocess=preprocessid, cc=ccid,
                                         filter=filterid, stack=stackid,
                                         refstack=refstackid, mwcs=mwcsid)
    params = mwcs_result.params
    mov_stack = params.stack.mov_stack[stackid_item - 1]

    # DTT result — for regression lines
    dtt_result = MSNoiseResult.from_ids(db, preprocess=preprocessid, cc=ccid,
                                        filter=filterid, stack=stackid,
                                        refstack=refstackid, mwcs=mwcsid,
                                        mwcs_dtt=mwcsdttid)

    # DTT lag window params (from the mwcs_dtt lineage)
    params = dtt_result.params
    dtt_lag    = params.mwcs_dtt.dtt_lag
    dtt_v      = params.mwcs_dtt.dtt_v
    dtt_minlag = params.mwcs_dtt.dtt_minlag
    dtt_width  = params.mwcs_dtt.dtt_width
    maxlag     = params.cc.maxlag

    dist = 0.0
    if dtt_lag == "dynamic" and sta1 != sta2:
        st1 = get_station(db, *sta1.split(".")[:2])
        st2 = get_station(db, *sta2.split(".")[:2])
        dist = get_interstation_distance(st1, st2, st1.coordinates)
    from ..core.compute import coda_lag_start
    minlag = coda_lag_start(dtt_lag, dtt_minlag, dtt_v, dist, single=sta1 == sta2,
                            ac_minlag=params.mwcs_dtt.dtt_ac_minlag)
    maxlag2 = minlag + dtt_width

    # Load MWCS for the requested day
    logger.info(f"Loading MWCS for {sta1}-{sta2} comp={components} day={day} mov={mov_stack}")
    try:
        mwcs_all = mwcs_result.get_mwcs(f"{sta1}:{sta2}", components, mov_stack)
    except FileNotFoundError as fp:
        logger.error(f"MWCS FILE DOES NOT EXIST: {fp}")
        return

    import pandas as pd
    times = pd.DatetimeIndex(mwcs_all.MWCS.coords["times"].values)
    # DAY: a date (the first window of that day) or a time (that window);
    # moving stacks shorter than a day have several windows per day
    if len(str(day)) > 10:
        chosen = times[times == pd.Timestamp(day)]
    else:
        chosen = times[times.strftime("%Y-%m-%d") == str(day)]
    if not len(chosen):
        logger.error(f"No MWCS data found for {day}")
        return
    if len(chosen) > 1:
        logger.info(f"{len(chosen)} windows on {day}: plotting {chosen[0]} "
                    f"(give DAY as YYYY-MM-DDTHH:MM for another)")
    when = chosen[0]
    _mwcs_day = mwcs_all.MWCS.sel(times=when)
    t   = _mwcs_day.coords["taxis"].values.astype(float)
    dt  = _mwcs_day.sel(keys="M").values.squeeze()
    err = _mwcs_day.sel(keys="EM").values.squeeze()

    # Load DTT regression for the requested day
    try:
        dtt_all = dtt_result.get_mwcs_dtt(f"{sta1}:{sta2}", components, mov_stack)
    except FileNotFoundError as fp:
        logger.error(f"DTT FILE DOES NOT EXIST: {fp}")
        dtt_all = None

    fig, ax = plt.subplots(figsize=(10, 6))
    ax.scatter(t, dt, zorder=3, label="MWCS dt")
    ax.errorbar(t, dt, yerr=err, linestyle="None", alpha=0.5)

    ax.axvspan(-maxlag2, -minlag, color=tok("fill"), label="regression window")
    ax.axvspan(minlag, maxlag2, color=tok("fill"))

    xline = np.linspace(-maxlag, maxlag, 200)
    if dtt_all is not None:
        dtt_times = pd.DatetimeIndex(dtt_all.DTT.coords["times"].values)
        if (dtt_times == when).any():
            _dtt_day = dtt_all.DTT.sel(times=when)
            M   = float(_dtt_day.sel(keys="m"))
            M0  = float(_dtt_day.sel(keys="m0"))
            A   = float(_dtt_day.sel(keys="a"))
            EM  = float(_dtt_day.sel(keys="em"))
            EM0 = float(_dtt_day.sel(keys="em0"))

            ax.plot(xline, M0 * xline,             "C1", label="M0=%.4f" % M0)
            ax.plot(xline, (M0-EM0) * xline,       "C1", alpha=0.3)
            ax.plot(xline, (M0+EM0) * xline,       "C1", alpha=0.3)
            ax.plot(xline, M * xline + A, color=ink(), label="M=%.4f" % M)
            ax.plot(xline, (M-EM) * xline + A, color=ink(), alpha=0.3)
            ax.plot(xline, (M+EM) * xline + A, color=ink(), alpha=0.3)

    ax.set_xlim(-maxlag, maxlag)
    ax.set_xlabel("Time lag (s)")
    ax.set_ylabel("Delay time dt (s)")
    ax.legend()

    title = ("%s – %s  |  comp=%s  |  %s\n"
             "Preprocess %i – CC %i – Filter %i – Stack %i item %i"
             " – MWCS %i – DTT %i") % (
        sta1, sta2, components, when,
        preprocessid, ccid, filterid, stackid, stackid_item,
        mwcsid, mwcsdttid,
    )
    ax.set_title(title)
    plt.tight_layout()

    finish(plt.gcf(), outfile, "dtt", dtt_result, show, logger,
           pair=f"{sta1}:{sta2}", components=components, extra=day)

if __name__ == "__main__":
    main("", "")
