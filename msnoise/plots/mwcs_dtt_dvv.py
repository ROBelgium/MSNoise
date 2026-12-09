r"""Plot: dv/v (MWCS)
-----------------

The network dv/v from MWCS against time: mean, weighted and trimmed means and
the spread across pairs, one panel per moving stack. Same layout for the
stretching and wavelet methods.

.. code-block:: sh

    msnoise cc dtt dvv plot mwcs_dvv
    msnoise cc dtt dvv plot mwcs_dvv -f 2 -mi 1 -c ZZ -P CC

.. image:: /.static/dvv.png
    :alt: Example dv/v plot: dv/v of the network against time, with the spread across pairs

Data from :ref:`step_dvv`.

Options
~~~~~~~

.. include:: /clickhelp/msnoise-cc-dtt-dvv-plot-mwcs_dvv.rst
"""
from ..core.db import connect, get_logger
from ..results import MSNoiseResult
from . import dvv_timeseries, finish, mov_stacks_of


def main(preprocessid=1, ccid=1, filterid=1, stackid=1, stackid_item=None, refstackid=1,
         mwcsid=1, mwcsdttid=1, dvvid=1,
         components='ZZ', pair_type="CC", show=False, outfile=None, loglevel="INFO"):
    """Network dv/v of the ``mwcs_dtt_dvv`` step against time.

    :param stackid_item: 1-based moving stack (``None`` or 0: all).
    :param components: comma-separated component pairs.
    :param outfile: save path (``?``: automatic name).
    """
    logger = get_logger('msnoise.cc_dtt_plot_dvv', loglevel, with_pid=True)
    db = connect()
    result = MSNoiseResult.from_ids(
        db, preprocess=preprocessid, cc=ccid, filter=filterid, stack=stackid,
        refstack=refstackid, mwcs=mwcsid, mwcs_dtt=mwcsdttid, mwcs_dtt_dvv=dvvid)
    logger.info("Using lineage: %s", "/".join(result.lineage_names))
    p = result.params
    comps = [c.strip() for c in components.split(",")]
    title = ("dv/v — MWCS-DTT | filter %i (%.3f-%.3f Hz) | %s"
             % (filterid, p.filter.freqmin, p.filter.freqmax,
                "/".join(result.lineage_names)))
    try:
        fig = dvv_timeseries(result, mov_stacks_of(p, stackid_item), comps,
                             pair_type, title, logger, stack_index=stackid_item)
        finish(fig, outfile, "dvv_mwcs", result, show, logger,
               components=components)
    finally:
        db.close()
