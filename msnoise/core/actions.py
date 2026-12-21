"""Guided actions shared by the CLI and the web interface.

Each action changes several config sets / workflow steps at once, the way a
user thinks about it ("add a frequency band"), instead of the raw
"create a set, create a step, link it" operations.
"""
import os

# Parameters that hold the analysis band in each downstream category:
# (freqmin name, freqmax name)
BAND_PARAMS = {
    "filter": ("freqmin", "freqmax"),
    "mwcs": ("freqmin", "freqmax"),
    "wavelet": ("wct_freqmin", "wct_freqmax"),
    "wavelet_dtt": ("wct_dtt_freqmin", "wct_dtt_freqmax"),
    "wavelet_dtt_dvv": ("dvv_freqmin", "dvv_freqmax"),
}


def _downstream(session, step_id):
    """Steps reachable from *step_id* (excluded), and the links among them."""
    from ..msnoise_table_def import WorkflowLink
    links = session.query(WorkflowLink).all()
    nxt = {}
    for l in links:
        nxt.setdefault(l.from_step_id, []).append(l.to_step_id)
    seen, todo = set(), [step_id]
    while todo:
        s = todo.pop()
        for t in nxt.get(s, []):
            if t not in seen:
                seen.add(t)
                todo.append(t)
    sub = seen | {step_id}
    return seen, [l for l in links if l.from_step_id in sub and l.to_step_id in sub]


def _check_new_band(session, base, freqmin, freqmax):
    """Refuse a band a filter already uses, or at or above a Nyquist frequency."""
    from ..msnoise_table_def import Config, WorkflowStep
    from .workflow import get_lineages_to_step_id
    for s in session.query(WorkflowStep).filter(WorkflowStep.category == "filter"):
        vals = {c.name: c.value for c in session.query(Config).filter(
            Config.category == "filter", Config.set_number == s.set_number)}
        try:
            same = (abs(float(vals["freqmin"]) - freqmin) < 1e-9
                    and abs(float(vals["freqmax"]) - freqmax) < 1e-9)
        except (KeyError, TypeError):
            same = False
        if same:
            raise ValueError(f"{s.step_name} already uses {freqmin:g}–{freqmax:g} Hz.")
    for path in get_lineages_to_step_id(session, base.step_id, include_self=True)[:1]:
        for st in path:
            if st.category not in ("cc", "preprocess"):
                continue
            sr = session.query(Config.value).filter(
                Config.category == st.category, Config.set_number == st.set_number,
                Config.name == "cc_sampling_rate").scalar()
            if sr and freqmax >= float(sr) / 2:
                raise ValueError(f"{freqmax:g} Hz is at or above the Nyquist frequency "
                                 f"({float(sr) / 2:g} Hz) of {st.step_name}.")


def _set_copied_band(session, step, new_set, freqmin, freqmax):
    """Set the band of *new_set*, the copy of *step*.

    Always on a filter; elsewhere only where the original band was explicit
    (an empty band follows the filter, :data:`msnoise.params.AUTO_BANDS`).
    """
    from ..msnoise_table_def import Config
    from .config import set_config_value
    for name, val in zip(BAND_PARAMS.get(step.category, ()), (freqmin, freqmax)):
        old = session.query(Config.value).filter(
            Config.category == step.category, Config.set_number == step.set_number,
            Config.name == name).scalar()
        if step.category == "filter" or (old not in (None, "") and float(old) != 0):
            set_config_value(session, step.category, new_set, name, str(val), commit=False)


def add_frequency_band(session, freqmin, freqmax, from_filter=1):
    """Add a frequency band as a complete, independent processing branch.

    Copies ``filter_<from_filter>`` and every step downstream of it
    (stacks, reference, MWCS, stretching, wavelet, dv/v) into new config
    sets, sets the band parameters of the copies to *freqmin*–*freqmax*,
    and links the copies exactly like the originals. The existing branch
    is not touched.

    :returns: ``{old_step_name: new_step_name}``
    :raises ValueError: on a bad band or a missing filter step.
    """
    from ..msnoise_table_def import WorkflowStep, WorkflowLink
    from .config import copy_config_set
    from .workflow import create_workflow_step, create_workflow_link, copy_link_scopes

    freqmin, freqmax = float(freqmin), float(freqmax)
    if not (0 < freqmin < freqmax):
        raise ValueError(f"Bad band {freqmin:g}–{freqmax:g} Hz: need 0 < freqmin < freqmax.")
    base = (session.query(WorkflowStep)
            .filter(WorkflowStep.category == "filter",
                    WorkflowStep.set_number == int(from_filter)).first())
    if base is None:
        raise ValueError(f"No workflow step filter_{from_filter}.")
    _check_new_band(session, base, freqmin, freqmax)
    down_ids, links = _downstream(session, base.step_id)
    steps = {s.step_id: s for s in session.query(WorkflowStep).all()}
    to_copy = [base] + [steps[i] for i in sorted(down_ids)]

    mapping = {}      # old step_id -> new WorkflowStep
    names = {}
    try:
        for s in to_copy:
            n = copy_config_set(session, s.category, s.set_number)
            _set_copied_band(session, s, n, freqmin, freqmax)
            new = create_workflow_step(session, f"{s.category}_{n}", s.category, n,
                                       description=f"{freqmin:g}–{freqmax:g} Hz branch "
                                                   f"(copy of {s.step_name})",
                                       validate=False)
            mapping[s.step_id] = new
            names[s.step_name] = new.step_name
        # links into the base filter (from cc steps) are mirrored as-is
        for l in session.query(WorkflowLink).filter(
                WorkflowLink.to_step_id == base.step_id).all():
            create_workflow_link(session, l.from_step_id,
                                 mapping[base.step_id].step_id, validate=False)
        step_map = {old: new.step_id for old, new in mapping.items()}
        for l in links:
            nl = create_workflow_link(session, mapping[l.from_step_id].step_id,
                                      mapping[l.to_step_id].step_id, validate=False)
            copy_link_scopes(session, l, nl, step_map)
        session.commit()
    except Exception:
        session.rollback()
        raise
    return names


def follow_filter_band(session, step_names):
    """Clear the band limits of *step_names*: they follow their parent band.

    :data:`msnoise.params.AUTO_BANDS`; a ``filter_N`` name stands for every
    step of its branch that has such a band.

    :returns: the step names whose band was explicit and is now empty.
    """
    from ..msnoise_table_def import Config, WorkflowStep
    from ..params import AUTO_BANDS
    from .config import set_config_value
    keys = {cat: (lo, hi) for cat, lo, hi, *_ in AUTO_BANDS}
    steps = {s.step_name: s for s in session.query(WorkflowStep).all()}
    todo = []
    for name in step_names:
        st = steps.get(name)
        if st is None:
            raise ValueError(f"No workflow step {name!r}.")
        if st.category == "filter":
            down, _ = _downstream(session, st.step_id)
            todo += [s for s in steps.values() if s.step_id in down]
        else:
            todo.append(st)
    changed = []
    for st in todo:
        if st.category not in keys:
            continue
        explicit = False
        for k in keys[st.category]:
            v = session.query(Config.value).filter(
                Config.category == st.category, Config.set_number == st.set_number,
                Config.name == k).scalar()
            if v not in (None, "") and float(v) != 0:
                explicit = True
                set_config_value(session, st.category, st.set_number, k, "", commit=False)
        if explicit:
            changed.append(st.step_name)
    session.commit()
    return changed


def outdated_after_change(session, category, set_number, all_branches=False):
    """What a parameter change of *category*_*set_number* makes stale.

    :returns: ``(n_done, n_steps, command)``: Done jobs of the step and its
        downstream steps, number of such steps, and the reset command to
        recompute them (``None`` when nothing is computed yet, or for
        ``global``).
    :param all_branches: count every job downstream of the seed step (a
        filter change recomputes the CC step, hence every band's branch).
    """
    from sqlalchemy import func
    from ..msnoise_table_def import Job, WorkflowStep
    if category == "global":
        return 0, 0, None
    step = session.query(WorkflowStep).filter_by(
        category=category, set_number=set_number).first()
    if step is None:
        return 0, 0, None
    seed = step
    if category == "filter":
        # filters are applied inside the CC step
        from ..msnoise_table_def import WorkflowLink
        up = [l.from_step_id for l in session.query(WorkflowLink)
              .filter(WorkflowLink.to_step_id == step.step_id)]
        cc = session.query(WorkflowStep).filter(WorkflowStep.step_id.in_(up),
                                                WorkflowStep.category == "cc").first()
        if cc is None:
            return 0, 0, None
        seed = cc
    from .workflow import lineage_ids_through
    ids, _ = _downstream(session, seed.step_id)
    # downstream steps shared with other branches: only the jobs whose
    # lineage passes through the changed step
    n = session.query(func.count(Job.ref)).filter(
        Job.step_id == seed.step_id, Job.flag == "D").scalar() or 0
    if ids:
        q = session.query(func.count(Job.ref)).filter(
            Job.step_id.in_(ids), Job.flag == "D")
        if not all_branches:
            through = lineage_ids_through(session, {step.step_name})
            q = q.filter(Job.lineage_id.in_(through) | Job.lineage_id.is_(None))
        n += q.scalar() or 0
    ids = set(ids) | {seed.step_id}
    if not n:
        return 0, len(ids), None
    return n, len(ids), f"msnoise reset {seed.step_name} -a -d"


def step_output_dirs(root, step_names, through=None):
    """Output folders written by the steps *step_names* (all lineages).

    *through*: step names; keep only the folders of steps in *through* and
    those whose lineage path passes through one of them (``reset -d
    --clear`` on one branch leaves the results of the other branches).

    Every step writes to ``<root>/<lineage>/<step>/_output``, except CC,
    which writes to ``<lineage>/<cc_N>/<filter_M>/_output``; a filter step
    has no results of its own (its ``_output`` holds the CC results and is
    only returned with its CC step).

    :returns: sorted list of existing directories.
    """
    import glob
    out = set()
    for name in step_names:
        cat = name.rsplit("_", 1)[0]
        if cat == "filter":
            continue
        pat = (os.path.join(root, "**", name, "filter_*", "_output") if cat == "cc"
               else os.path.join(root, "**", name, "_output"))
        out.update(d for d in glob.glob(pat, recursive=True) if os.path.isdir(d))
    if through:
        keep = set(through)
        out = {d for d in out
               if keep & set(os.path.relpath(d, root).split(os.sep))}
    return sorted(out)


def getting_started(session, issues=None):
    """Getting-started checklist of a project.

    Shared by ``msnoise info`` and the web overview.

    :returns: list of ``(label, done, command)``; *issues* (from
        :func:`~msnoise.core.checks.check_project`) adds the "fix the
        parameter problems" item.
    """
    from sqlalchemy import func
    from ..msnoise_table_def import DataAvailability, DataSource, Job, Station
    from .config import get_params
    gp = get_params(session).global_
    srcs = session.query(DataSource).all()
    n_sta = session.query(Station).filter(Station.used == True).count()  # noqa: E712
    n_files = session.query(func.count(DataAvailability.ref)).scalar() or 0
    flags = dict(session.query(Job.flag, func.count(Job.ref)).group_by(Job.flag).all())
    n_jobs = sum(flags.values())
    default_dates = (str(gp.startdate).startswith("1970")
                     or str(gp.enddate).startswith("2100"))
    out = [
        ("Tell MSNoise where the waveforms are",
         bool(srcs) and all((x.uri or "").strip() for x in srcs),
         "msnoise datasource set local --uri /path/to/SDS --structure SDS"),
        ("Import the stations", n_sta > 0,
         "msnoise utils import-stationxml /path/to/stationxml/"),
        ("Choose the processing period", not default_dates,
         "msnoise config set global.startdate YYYY-MM-DD (and global.enddate)"),
        ("Create the jobs", n_jobs > 0, "msnoise new-jobs --init"),
    ]
    from .fdsn import is_remote_source
    if not srcs or not all(is_remote_source(x.uri or "") for x in srcs):
        # a local archive is scanned; FDSN/EIDA data are fetched when processed
        out.insert(3, ("Scan the archive", n_files > 0, "msnoise scan-archive --init"))
    if issues is not None:
        out.append(("Fix the parameter problems",
                    not any(i.level == "error" for i in issues),
                    "msnoise config check"))
    out.append(("Run the workflow",
                n_jobs > 0 and not flags.get("T") and not flags.get("I")
                and flags.get("D", 0) > 0,
                "msnoise utils run-workflow"))
    return out


def band_steps(session, filter_number):
    """Steps that belong only to the band of ``filter_<filter_number>``.

    The filter and every step after it that no other path reaches.

    :returns: list of :class:`~msnoise.msnoise_table_def.WorkflowStep`
        (filter first), empty when the filter step does not exist.
    """
    from ..msnoise_table_def import WorkflowLink, WorkflowStep
    base = (session.query(WorkflowStep)
            .filter(WorkflowStep.category == "filter",
                    WorkflowStep.set_number == int(filter_number)).first())
    if base is None:
        return []
    down, _ = _downstream(session, base.step_id)
    # steps reachable from the roots without going through this filter
    nxt, has_parent = {}, set()
    for l in session.query(WorkflowLink).all():
        nxt.setdefault(l.from_step_id, []).append(l.to_step_id)
        has_parent.add(l.to_step_id)
    steps = {s.step_id: s for s in session.query(WorkflowStep).all()}
    roots = [i for i in steps if i not in has_parent and i != base.step_id]
    seen, todo = set(roots), list(roots)
    while todo:
        for t in nxt.get(todo.pop(), []):
            if t != base.step_id and t not in seen:
                seen.add(t)
                todo.append(t)
    own = [i for i in sorted(down) if i not in seen]
    return [base] + [steps[i] for i in own]


def remove_frequency_band(session, filter_number):
    """Delete a frequency band.

    ``filter_<filter_number>`` and the steps that only it feeds (stacks,
    reference, MWCS, … of that band), with their config sets, links and jobs.
    Steps shared with other bands are kept. Result files on disk are not
    deleted.

    :returns: names of the deleted steps.
    :raises ValueError: no such filter, or it is the only one.
    """
    from ..msnoise_table_def import WorkflowStep
    from .config import delete_config_set
    n_filters = session.query(WorkflowStep).filter(
        WorkflowStep.category == "filter").count()
    steps = band_steps(session, filter_number)
    if not steps:
        raise ValueError(f"No workflow step filter_{filter_number}.")
    if n_filters <= 1:
        raise ValueError("This is the only frequency band of the project.")
    names = [s.step_name for s in steps]
    # downstream first, so no step is left without its parent in between
    for s in reversed(steps):
        delete_config_set(session, s.category, s.set_number, cascade=True)
    return names
