"""Plot functions behind the ``msnoise ... plot`` commands (one module each)."""
from .theme import THEMES, set_theme, use_theme  # noqa: F401  (plot looks)


class NothingToPlot(ValueError):
    """Raised by a plot when the requested results do not exist."""


def find_result(db, category, steps, refstackid=None):
    """The :class:`~msnoise.results.MSNoiseResult` of *category* whose lineage
    holds every step name of *steps* and ends with the last one (and
    ``refstack_<refstackid>`` if given). Raises :class:`NothingToPlot`
    listing the lineages available."""
    from ..results import MSNoiseResult
    results = MSNoiseResult.list(db, category)
    for r in results:
        if (all(s in r.lineage_names for s in steps)
                and r.lineage_names[-1] == steps[-1]
                and (refstackid is None
                     or f"refstack_{refstackid}" in r.lineage_names)):
            return r
    raise NothingToPlot(
        f"No {category} result for {' / '.join(steps)}. Available: "
        f"{['/'.join(r.lineage_names) for r in results] or 'none (run the step first)'}")


def dvv_timeseries(result, mov_stacks, components, pair_type, title, logger,
                   stack_index=None):
    """Network dv/v of a ``*_dvv`` result against time, one subplot per moving
    stack: median (solid), means (faded), 5–95 % (light), in percent. The
    median leads: a few pairs with a bad day swing the mean and the
    weighted mean by far more than the network signal (Salton Sea, 28 pairs:
    ±4 % against ~0.1 %). The y axis is set by the median and the trimmed
    mean. Raises :class:`NothingToPlot` without data."""
    import matplotlib.pyplot as plt
    from matplotlib.dates import DateFormatter
    import numpy as np
    styles = [("median", 1.0), ("trimmed_mean", 0.6), ("weighted_mean", 0.6),
              ("mean", 0.4), ("q05", 0.3), ("q95", 0.3)]
    fig, axes = plt.subplots(len(mov_stacks), 1, sharex=True, figsize=(12, 9),
                             squeeze=False)
    fig.subplots_adjust(bottom=0.06, hspace=0.3)
    n_plotted = 0
    for i, (ax, ms) in enumerate(zip(axes[:, 0], mov_stacks)):
        robust = []
        for comp in components:
            try:
                ds = result.get_dvv(pair_type=pair_type, components=comp,
                                    mov_stack=ms)
            except (FileNotFoundError, ValueError):
                logger.warning("No %s data for mov_stack=%s comp=%s pair_type=%s",
                               result.category, ms, comp, pair_type)
                continue
            # stored as a fraction unless dvv_output_percent=Y
            scale = 1.0 if ds.attrs.get("dvv_unit") == "percent" else 100.0
            n_plotted += 1
            for stat, alpha in styles:
                if stat in ds:
                    ax.plot(ds["times"].values, ds[stat].values * scale,
                            label=f"{comp}: {stat}", alpha=alpha)
                    if stat in ("median", "trimmed_mean"):
                        robust.append(np.asarray(ds[stat].values, float) * scale)
        vals = np.concatenate(robust) if robust else np.array([])
        vals = vals[np.isfinite(vals)]
        if vals.size > 1:
            lo, hi = np.percentile(vals, [0.5, 99.5])
            pad = 0.2 * (hi - lo) or 0.01
            ax.set_ylim(lo - pad, hi + pad)
        ax.set_ylabel("dv/v (%)")
        ax.grid(True)
        ax.xaxis.set_major_formatter(DateFormatter("%Y-%m-%d %H:%M"))
        ax.set_title("Stack %i (%s_%s)" % (stack_index or i + 1, ms[0], ms[1]))
    if not n_plotted:
        plt.close(fig)
        raise NothingToPlot(
            f"Nothing to plot: no dv/v data for pair_type={pair_type}, "
            f"components={','.join(components)}. Check the ids (filter, "
            "stack, ...) and that the dv/v step has run.")
    axes[0, 0].legend(bbox_to_anchor=(0.0, 1.02, 1.0, 0.102), loc=4, ncol=2,
                      borderaxespad=0.0)
    fig.autofmt_xdate()
    fig.suptitle(title)
    return fig


def load_pair_ccf(db, logger, sta1, sta2, components, stackid_item, refilter,
                  **ids):
    """Moving-stack CCFs of one pair for the pair-CCF plots.

    :param stackid_item: ``mov_stack`` entry, 1-based (``None``: the first).
    :param refilter: ``"fmin:fmax"`` or ``None``.
    :param ids: set numbers for :meth:`MSNoiseResult.from_ids`.
    :returns: ``(result, mov_stack, sta1, sta2, data, band)`` (stations
        resolved, *band* ``(fmin, fmax)`` or ``None``), or ``None`` after
        logging the error (stations not sorted, no file).
    """
    from ..core.stations import check_stations_uniqueness
    from ..results import MSNoiseResult
    if sta2 < sta1:
        logger.error("Stations STA1 STA2 should be sorted alphabetically")
        return None
    result = MSNoiseResult.from_ids(db, **ids)
    mov_stack = result.params.stack.mov_stack[(stackid_item or 1) - 1]
    band = tuple(float(f) for f in refilter.split(":")) if refilter else None
    sta1 = check_stations_uniqueness(db, sta1)
    sta2 = check_stations_uniqueness(db, sta2)
    logger.info("Fetching CCF data for %s:%s-%s-%s" % (sta1, sta2, components,
                                                      mov_stack))
    try:
        data = result.get_ccf(f"{sta1}:{sta2}", components, mov_stack)
    except FileNotFoundError as fullpath:
        logger.error("FILE DOES NOT EXIST: %s, exiting" % fullpath)
        return None
    return result, mov_stack, sta1, sta2, data, band


def mov_stacks_of(params, index):
    """The moving stacks to plot: the *index*-th (1-based) or all (0/None)."""
    return [params.stack.mov_stack[index - 1]] if index else params.stack.mov_stack


def finish(fig, outfile, plot_name, result, show, logger, **tags):
    """Save *fig* to *outfile* (``?``: name built by
    :func:`~msnoise.core.config.build_plot_outfile` from *plot_name*, the
    lineage and *tags*), then show or close it."""
    import matplotlib.pyplot as plt
    from ..core.config import build_plot_outfile
    if outfile:
        outfile = build_plot_outfile(outfile, plot_name, result.lineage_names,
                                     **tags)
        if outfile:
            logger.info("Saving to: %s", outfile)
            fig.savefig(outfile)
    if show:
        plt.show()
    else:
        plt.close(fig)
