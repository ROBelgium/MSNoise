r"""Plot: dv/v (stretching)
-----------------------

The network dv/v from stretching against time, as :mod:`msnoise.plots.mwcs_dtt_dvv`.

.. code-block:: sh

    msnoise cc dtt dvv plot stretching-dvv
    msnoise cc dtt dvv plot stretching-dvv -f 2 -m 1 -c ZZ

.. image:: /.static/stretching_dvv.png
    :alt: Example stretching dv/v plot: network dv/v against time for two moving stacks

Data from :ref:`step_dvv`.

Options
~~~~~~~

.. include:: /clickhelp/msnoise-cc-dtt-dvv-plot-stretching-dvv.rst
"""
from ..core.db import connect, get_logger
from . import dvv_timeseries, find_result, finish, mov_stacks_of


def main(mov_stackid=None, components="ZZ", pair_type="CC", filterid=1, stretchingid=1,
         refstackid=None, dvvid=1, show=False, outfile=None, loglevel="INFO"):
    """Network dv/v of the ``stretching_dvv`` step against time.

    :param mov_stackid: 1-based moving stack (``None`` or 0: all).
    :param components: comma-separated component pairs.
    :param refstackid: ``refstack`` set (``None``: the first lineage found).
    :param outfile: save path (``?``: automatic name).
    """
    logger = get_logger("msnoise.cc_dtt_plot_dvvs", loglevel, with_pid=True)
    db = connect()
    try:
        result = find_result(db, "stretching_dvv",
                             [f"filter_{filterid}", f"stretching_{stretchingid}",
                              f"stretching_dvv_{dvvid}"], refstackid)
        logger.info("Using lineage: %s", "/".join(result.lineage_names))
        p = result.params
        comps = [c.strip() for c in components.split(",")]
        title = ("%s  |  Filter %d (%.2f – %.2f Hz)  |  Stretching dv/v"
                 % (",".join(comps), filterid, p.filter.freqmin, p.filter.freqmax))
        fig = dvv_timeseries(result, mov_stacks_of(p, mov_stackid), comps,
                             pair_type, title, logger, stack_index=mov_stackid)
        finish(fig, outfile, "dvv_stretching", result, show, logger,
               components=",".join(comps))
    finally:
        db.close()
