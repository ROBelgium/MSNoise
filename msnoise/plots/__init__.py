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


def lineage_label(db, names):
    """Menu label of a lineage: the step names, filters with their band."""
    from ..core.config import get_config_set_details
    out = []
    for n in names:
        cat, _, num = n.rpartition("_")
        if cat == "filter":
            try:
                f = get_config_set_details(db, "filter", int(num), format="AttribDict")
                n = f"{n} ({float(f.freqmin):g}–{float(f.freqmax):g} Hz)"
            except Exception:  # noqa: BLE001 - label only
                pass
        if cat not in ("preprocess", "cc"):
            out.append(n)
    return "  ".join(out)


def resolve_lineage(db, categories, spec=None, interactive=None, echo=print,
                    ask=input):
    """The :class:`~msnoise.results.MSNoiseResult` a plot uses.

    :param categories: result categories that fit the plot (e.g. the three
        dv/v steps).
    :param spec: ``-l``: a menu number, step names (``filter_2,stretching_1``,
        all in the lineage) or a full path (``preprocess_1/…/stretching_dvv_1``);
        ``None``: all.
    :param interactive: ask in a menu when several match (default: stdin is
        a terminal); otherwise raise :class:`NothingToPlot` listing them.
    """
    import sys
    from ..results import MSNoiseResult
    found = [r for c in categories for r in MSNoiseResult.list(db, c)]
    if not found:
        raise NothingToPlot(f"No {' / '.join(categories)} result yet (run the step first).")
    cand = found
    if spec:
        spec = str(spec).strip()
        if spec.isdigit():
            i = int(spec)
            if not 1 <= i <= len(found):
                raise NothingToPlot(f"-l {i}: there are {len(found)} lineages (1–{len(found)}).")
            cand = [found[i - 1]]
        elif "/" in spec:
            cand = [r for r in found if "/".join(r.lineage_names) == spec.strip("/")]
        else:
            want = [w.strip() for w in spec.split(",") if w.strip()]
            cand = [r for r in found if all(w in r.lineage_names for w in want)]
    if len(cand) == 1:
        return cand[0]
    pool = cand or found
    lines = [f"  {found.index(r) + 1:>2}  {lineage_label(db, r.lineage_names)}" for r in pool]
    if interactive is None:
        interactive = sys.stdin.isatty()
    if not cand:
        raise NothingToPlot(f"No lineage matches -l {spec}. Lineages:\n" + "\n".join(lines))
    if not interactive:
        raise NothingToPlot(f"{len(cand)} lineages match; pass -l with a number "
                            f"or step names:\n" + "\n".join(lines))
    echo("Several lineages match. Pick one (or pass -l):")
    echo("\n".join(lines))
    nums = [found.index(r) + 1 for r in pool]
    while True:
        a = ask(f"Lineage [{nums[0]}–{nums[-1]}]: ").strip()
        if a.isdigit() and int(a) in nums:
            return found[int(a) - 1]
        echo(f"Type one of: {', '.join(map(str, nums))}")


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
