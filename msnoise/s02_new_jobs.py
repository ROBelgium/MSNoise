r""".. _step_new_jobs:

New jobs
========

Turns new or modified data into :term:`jobs <job>`: one preprocess (and PSD)
job per station and day covered by the files that ``scan_archive`` flagged.
The later steps create their own jobs as they finish, except in :term:`hpc`
mode, where this command does it between steps (``--after``).

Run
---

.. code-block:: sh

    msnoise new_jobs --init              # first time: bulk insert
    msnoise new_jobs                     # then, after each scan_archive
    msnoise new_jobs --after cc          # hpc mode: stack and refstack jobs
                                         # from the Done cc jobs

``--init`` only once: it inserts without checking for existing jobs.
``--after`` takes a step category (``cc``, ``stack``, ``refstack``, ``mwcs``,
``psd``…). ``msnoise utils run_workflow`` runs every step in order, and with
``--hpc`` inserts the ``new_jobs --after`` calls between them (options:
``--from``, ``--until``, ``--dry-run``, ``--export-script``,
``--on-failure``).

Parameters
----------

.. msnoise-params:: global
   :only: startdate, enddate, hpc

Outputs
-------

Rows of the ``jobs`` table, flag ``T`` (to do); jobs that already existed are
set back to ``T``. The files are flagged ``A`` in the data availability.

Check
-----

- ``msnoise info -j``: number of jobs per step and flag.

How it works
------------

.. msnoise-flow:: msnoise.s02_new_jobs.main
   :caption: Drawn from the ``# flow:`` comments in the code.
"""
from .msnoise_table_def import Lineage

import datetime

import pandas as pd

from .core.db import connect, get_logger
from .core.config import get_config, get_config_set_details, get_params
from .core.stations import get_new_files, get_stations, mark_data_availability
from .core.workflow import (build_movstack_datelist, _get_or_create_lineage_id, filter_within_daterange, get_lineages_to_step_id, get_workflow_chains, get_workflow_order, get_workflow_steps, lineage_str_to_step_names, massive_insert_job, update_job, query_active_steps, resolve_lineage_ids, bulk_upsert_jobs)


# Module-level logger used by propagation functions (propagate_stack_jobs_from_cc_done, etc.)
# that are called before main() has a chance to configure a logger.
logger = get_logger('msnoise.new_jobs', loglevel="INFO")

# Module-level schema — declare_tables() is idempotent and cheap after the first call.
from .msnoise_table_def import declare_tables as _declare_tables  # noqa: E402
_schema = _declare_tables()
_Job = _schema.Job
_WorkflowStep = _schema.WorkflowStep
_WorkflowLink = _schema.WorkflowLink


def _naive(t):
    """lastmod as a naive UTC datetime (SQLite returns naive, others aware)."""
    if t is None:
        return None
    if getattr(t, "tzinfo", None) is not None:
        t = t.astimezone(datetime.timezone.utc).replace(tzinfo=None)
    return t

def _newer_upstream(existing_rows, up_time, existing_keys):
    """Fill *existing_keys* and return refs of Done jobs whose upstream
    (time in *up_time*, by (step_id, day, pair, lineage_id)) is newer."""
    refs = []
    for r in existing_rows:
        k = (r.step_id, r.day, r.pair, r.lineage_id)
        existing_keys.add(k)
        t = _naive(r.lastmod)
        if r.flag == "D" and t and up_time.get(k) and up_time[k] > t:
            refs.append(r.ref)
    return refs


def _filter_allows_pair(session, cache, lineage_step_names, is_auto):
    """Filter applicability (``filter.CC``, ``AC``, ``SC``) of a pair type for
    a lineage: True if the last ``filter_N`` of *lineage_step_names* computes
    single-station pairs (*is_auto*) or inter-station pairs; True without a
    filter step. *cache* maps filter step name -> (allow_cross, allow_auto)."""
    filter_name = None
    for name in reversed(lineage_step_names):
        if name.startswith("filter_"):
            filter_name = name
            break
    if not filter_name:
        return True
    if filter_name not in cache:
        filt_step = (session.query(_WorkflowStep)
                     .filter(_WorkflowStep.step_name == filter_name).first())
        if filt_step is None:
            raise ValueError(f"Lineage references filter step '{filter_name}' "
                             "which cannot be resolved")
        filt_cfg = get_config_set_details(session, filt_step.category,
                                          filt_step.set_number, format="AttribDict")
        allow_cc = bool(getattr(filt_cfg, "CC", False))
        allow_ac = bool(getattr(filt_cfg, "AC", False))
        allow_sc = bool(getattr(filt_cfg, "SC", False))
        cache[filter_name] = (allow_cc, allow_ac or allow_sc)
    allow_cross, allow_auto = cache[filter_name]
    return allow_auto if is_auto else allow_cross


def propagate_stack_jobs_from_cc_done(session, days=None):
    """
    From DONE CC jobs, create/update TODO MOV STACK jobs only:
      - day=<cc job day>  (normal per-day MOV stack recompute)

    REF jobs are now handled by ``refstack`` steps, triggered separately via
    :func:`propagate_refstack_jobs_from_stack_done` (``--after stack``).

    Jobs created are STACK jobs (jobtype = stack_step.step_name,
    step_id = stack_step.step_id) with lineage ending at that stack step
    (e.g. ``preprocess_1/cc_1/filter_1/stack_1``).

    Performance: fully batched — one SELECT to load all DONE CC jobs, one
    bulk SELECT to find existing STACK jobs, then bulk_insert_mappings +
    a single UPDATE … WHERE ref IN (…) for bumps.  No per-job DB round-trips.

    :param days: limit to the CC jobs of these days (and of the following
        days covered by the longest moving stack). Workers pass the days of
        the batch they just finished, so each batch costs O(batch) instead of
        O(project); ``None`` (``new_jobs --after cc``) scans everything.
    """
    Job = _Job
    WorkflowStep = _WorkflowStep

    now = datetime.datetime.now(datetime.timezone.utc)

    cc_steps   = query_active_steps(session, {"cc", "crosscorrelation", "cross-correlation"})
    stack_steps = query_active_steps(session, {"stack", "stacking"})

    logger.info(f"[--after cc] active cc_steps={len(cc_steps)} active stack_steps={len(stack_steps)}")

    if not cc_steps:
        logger.warning("[--after cc] No active CC steps found. Check WorkflowStep.category values.")
        return 0
    if not stack_steps:
        logger.warning("[--after cc] No active STACK steps found. Check WorkflowStep.category values (stack vs stacking).")
        return 0

    def _pair_is_auto(pair_str):
        a, b = pair_str.split(":")
        return a == b

    _filter_allowed_cache: dict = {}

    def _lineage_allowed_for_pair(lineage_step_names, is_auto):
        return _filter_allows_pair(session, _filter_allowed_cache,
                                   lineage_step_names, is_auto)

    # --- Pre-resolve all stack lineage strings and lineage_ids ----------------
    # Build: cc_lineage_prefix -> list of (lineage_to_stack, stack_step, lineage_id)
    # This is O(stack_steps * stack_paths) — tiny, done once.
    _cc_prefix_to_targets: dict = {}  # cc_lineage_str -> list[(lin_to_stack, stack_step, lid, priority)]

    for stack_step in stack_steps:
        stack_paths = get_lineages_to_step_id(session, step_id=stack_step.step_id, include_self=True)
        priority = getattr(stack_step, "priority", 0) or 0

        for path in stack_paths:
            lin_names = [s.step_name for s in path if s.step_name and "global" not in s.step_name]
            if not lin_names:
                continue
            lineage_to_stack = "/".join(lin_names)
            lineage_id = _get_or_create_lineage_id(session, lineage_to_stack)

            # The CC prefix is everything up to (but not including) the stack step.
            # lin_names ends with stack_N; everything before it is the CC lineage.
            cc_prefix_names = lin_names[:-1]
            # Also strip any trailing filter_ pass-through nodes so we can match
            # actual CC job lineage strings (which end at cc_N, not filter_N).
            while cc_prefix_names and cc_prefix_names[-1].startswith("filter_"):
                cc_prefix_names = cc_prefix_names[:-1]
            cc_prefix = "/".join(cc_prefix_names)

            if cc_prefix not in _cc_prefix_to_targets:
                _cc_prefix_to_targets[cc_prefix] = []
            _cc_prefix_to_targets[cc_prefix].append(
                (lineage_to_stack, lin_names, stack_step, lineage_id, priority)
            )

    logger.debug(f"[--after cc] resolved {len(_cc_prefix_to_targets)} distinct CC→STACK lineage mappings")

    # --- Build the full desired set of (step_id, day, pair, lineage_id) -------
    # desired: dict keyed by (step_id, day, pair, lineage_id) ->
    #          (lineage_to_stack, stack_step, priority)
    desired: dict = {}
    cc_time: dict = {}   # key -> latest lastmod of the Done CC job(s) behind it

    _day_filter = None
    if days:
        _span = max([_mov_stack_days(session, st) for st in stack_steps] or [1])
        _ext = set()
        for d in days:
            try:
                d0 = datetime.date.fromisoformat(str(d)[:10])
            except ValueError:
                continue
            _ext.update((d0 + datetime.timedelta(days=k)).isoformat()
                        for k in range(_span))
        _day_filter = sorted(_ext)

    for cc_step in cc_steps:
        # Single query: fetch only the columns we need (avoid loading full ORM objects)
        _q = (session.query(Job.day, Job.pair, Job.lineage_id, Job.lastmod)
              .filter(Job.step_id == cc_step.step_id)
              .filter(Job.flag == "D"))
        if _day_filter is not None:
            _q = _q.filter(Job.day.in_(_day_filter))
        done_cc_rows = _q.all()
        logger.info(f"[--after cc] cc_step={cc_step.step_name} done_cc_jobs={len(done_cc_rows)}")
        if not done_cc_rows:
            continue

        # Build a map lineage_id -> lineage_str for all CC jobs at once
        cc_lineage_ids = {row.lineage_id for row in done_cc_rows if row.lineage_id is not None}
        lid_to_str = resolve_lineage_ids(session, cc_lineage_ids)

        for row in done_cc_rows:
            lineage_str = lid_to_str.get(row.lineage_id, "")
            if not lineage_str:
                raise ValueError("DONE CC job has empty lineage (v2 assumption)")

            # Normalise: strip global_ nodes, keep the rest
            parent_names = [n for n in lineage_str_to_step_names(lineage_str, sep="/") if "global" not in n]
            cc_prefix = "/".join(parent_names)

            targets = _cc_prefix_to_targets.get(cc_prefix)
            if not targets:
                continue

            is_auto = _pair_is_auto(row.pair)

            for (lineage_to_stack, lin_names, stack_step, lineage_id, priority) in targets:
                if not _lineage_allowed_for_pair(lin_names, is_auto):
                    continue
                key = (stack_step.step_id, row.day, row.pair, lineage_id)
                if key not in desired:
                    desired[key] = (lineage_to_stack, stack_step, priority, lineage_id)
                _t = _naive(row.lastmod)
                if _t and (key not in cc_time or _t > cc_time[key]):
                    cc_time[key] = _t

    logger.info(f"[--after cc] desired STACK jobs: {len(desired)}")
    if not desired:
        session.commit()
        return 0

    # A moving stack longer than one day also contains the CC of the days
    # before it: a recomputed CC of day D makes the stacks of D+1..D+k-1 stale.
    _span = {st.step_id: _mov_stack_days(session, st) for st in stack_steps}
    for (sid, day, pair, lid), t in list(cc_time.items()):
        extra = _span.get(sid, 1) - 1
        if extra <= 0:
            continue
        d0 = datetime.date.fromisoformat(day[:10])
        for k in range(1, extra + 1):
            k2 = (sid, (d0 + datetime.timedelta(days=k)).isoformat(), pair, lid)
            if k2 in desired and t > cc_time.get(k2, t):
                cc_time[k2] = t

    # --- Find already-existing STACK jobs for these step_ids ------------------
    stack_step_ids = list({k[0] for k in desired})

    # Only load existing rows for the days we intend to insert — O(desired)
    # instead of O(all_jobs).  We cannot miss a match: any key NOT in
    # desired_days is, by construction, absent from desired too.
    desired_days = list({k[1] for k in desired})
    existing_rows = (
        session.query(Job.ref, Job.step_id, Job.day, Job.pair, Job.lineage_id, Job.flag,
                      Job.lastmod)
        .filter(Job.step_id.in_(stack_step_ids))
        .filter(Job.day.in_(desired_days))
        .all()
    )
    existing_map: dict = {}   # (step_id, day, pair, lineage_id) -> (ref, flag, lastmod)
    for r in existing_rows:
        existing_map[(r.step_id, r.day, r.pair, r.lineage_id)] = (r.ref, r.flag,
                                                                   _naive(r.lastmod))

    # --- Split desired into insert / bump / skip ------------------------------
    to_insert = []
    to_bump_refs = []

    for key, (lineage_to_stack, stack_step, priority, lineage_id) in desired.items():
        step_id, day, pair, lid = key
        existing = existing_map.get(key)
        if existing is None:
            to_insert.append({
                "day":        day,
                "pair":       pair,
                "jobtype":    stack_step.step_name,
                "step_id":    step_id,
                "priority":   priority,
                "flag":       "T",
                "lastmod":    now,
                "lineage_id": lineage_id,
            })
        else:
            ref, flag, t_stack = existing
            # Bump F (failed) jobs, and D (done) jobs whose CC was recomputed
            # after them (new or modified data). Done jobs with older CC are
            # left alone: no cascade, idempotent.
            if flag == "F":
                to_bump_refs.append(ref)
            elif flag == "D" and t_stack and cc_time.get(key) and cc_time[key] > t_stack:
                to_bump_refs.append(ref)

    logger.info(f"[--after cc] to_insert={len(to_insert)}, to_bump={len(to_bump_refs)}")

    created, bumped = bulk_upsert_jobs(session, to_insert, to_bump_refs, now)
    session.commit()
    logger.info(f"[--after cc] MOV STACK jobs: created={created}, bumped_to_T={bumped}")
    return created + bumped


def _mov_stack_days(session, stack_step):
    """Longest moving-stack window of a stack step, in whole days (>= 1)."""
    import math
    import pandas as pd
    try:
        cfg = get_config_set_details(session, "stack", stack_step.set_number,
                                     format="AttribDict")
        ms = cfg.mov_stack
        if isinstance(ms, str):
            from .core.config import cast_config_value
            ms = cast_config_value(ms, "tuple")
        windows = [pd.to_timedelta(w[0]) for w in ms]
        return max(1, max(math.ceil(w / pd.Timedelta("1D")) for w in windows))
    except Exception:
        return 1


def _ref_window(session, ref_step):
    """(start, end, rolling) of a refstack step; start/end are ISO date
    strings or None (open)."""
    try:
        b = str(get_config(session, "ref_begin", category="refstack",
                           set_number=ref_step.set_number))
        e = str(get_config(session, "ref_end", category="refstack",
                           set_number=ref_step.set_number))
    except Exception:
        return None, None, False
    if b.strip().startswith("-"):
        return None, None, True
    return (None if b.startswith("1970-01-01") else b[:10]), e[:10], False


def _ref_inputs_changed(window, t_ref, cc_day_times):
    """Is a Done REF older than a CC inside its period?

    A rolling reference has no REF file: nothing to redo (new days get their
    own jobs). Without a lastmod, assume it changed.
    """
    if window is None:
        return True
    start, end, rolling = window
    if rolling:
        return False
    for day, t in cc_day_times:
        if start and day < start:
            continue
        if end and day > end:
            continue
        if t_ref is None or t is None or t > t_ref:
            return True
    return False


def _rolling_ref_reach(session, ref_step, stack_step):
    """How far after a stack day a rolling reference reaches.

    The rolling reference of a row is built from the rows before it, so a
    stack day added or recomputed later (backfill) changes the reference of
    the rows after it. Returns ``None`` for a fixed reference, else
    ``(kind, n)``: ``("rows", n)`` the next *n* stack days of the pair
    (window offsets count rows and reach across gaps), ``("days", n)`` the
    next *n* calendar days (time spans). One day of margin for the labels.
    """
    import math
    import pandas as pd
    from .core.workflow import parse_rolling_ref
    try:
        b = str(get_config(session, "ref_begin", category="refstack",
                           set_number=ref_step.set_number)).strip()
        e = str(get_config(session, "ref_end", category="refstack",
                           set_number=ref_step.set_number)).strip()
    except Exception:
        return None
    if not b.startswith("-"):
        return None
    if not b.lstrip("-").isdigit() and e == "0":
        e = "0D"
    try:
        kind, rb, _ = parse_rolling_ref(b, e)
    except ValueError:
        return None
    if kind == "span":
        return "days", math.ceil(-rb / pd.Timedelta("1D")) + 1
    try:
        cfg = get_config_set_details(session, "stack", stack_step.set_number,
                                     format="AttribDict")
        ms = cfg.mov_stack
        if isinstance(ms, str):
            from .core.config import cast_config_value
            ms = cast_config_value(ms, "tuple")
        step = max(pd.to_timedelta(w[1]) for w in ms)
    except Exception:
        step = pd.Timedelta("1D")
    return "rows", math.ceil(-rb * step / pd.Timedelta("1D")) + 1


def _rolling_ref_later_days(sorted_days, reach):
    """``{day: [later days whose rolling reference uses it]}`` among the
    stack days *sorted_days* (ISO strings), for *reach* from
    :func:`_rolling_ref_reach`."""
    import bisect
    kind, n = reach
    out = {}
    for i, day in enumerate(sorted_days):
        if kind == "rows":
            out[day] = sorted_days[i + 1:i + 1 + n]
        else:
            try:
                d0 = datetime.date.fromisoformat(day[:10])
            except ValueError:
                continue
            lim = (d0 + datetime.timedelta(days=n)).isoformat()
            out[day] = sorted_days[i + 1:bisect.bisect_right(sorted_days, lim)]
    return out


def propagate_refstack_jobs_from_cc_done(session, days=None):
    """
    From DONE CC jobs, create TODO refstack jobs with day="REF".

    Refstack is now a sibling of stack (both children of filter/cc).
    For each distinct (pair, cc_lineage) among Done CC jobs, find all
    active refstack_M steps reachable from the filter pass-through and
    create one day="REF" sentinel per (pair, refstack_M) if one does not
    already exist.

    Lineage for refstack jobs: ``cc_lineage/filter_N/refstack_M``
    (same cc-prefix as stack jobs, diverging at the filter level).

    Called via msnoise new_jobs --after cc (and propagate_downstream on cc).

    :param days: limit to the CC jobs of these days (the batch a worker just
        finished); ``None`` scans every Done CC job.
    """
    Job = _Job

    now = datetime.datetime.now(datetime.timezone.utc)
    created = 0
    bumped = 0

    refstack_steps = query_active_steps(session, "refstack")
    if not refstack_steps:
        logger.warning("[--after cc] No active refstack steps found.")
        return 0

    cc_steps = query_active_steps(session, "cc")
    if not cc_steps:
        logger.warning("[--after cc] No active CC steps found.")
        return 0

    # One query per cc_step for Done jobs; keep the days and times so a
    # Done REF is recomputed only when a CC inside its period changed
    done_cc_rows = []
    cc_days: dict = {}   # (pair, cc_lineage_id) -> [(day, lastmod)]
    for cc_step in cc_steps:
        _q = (session.query(Job.pair, Job.lineage_id, Job.day, Job.lastmod)
              .filter(Job.step_id == cc_step.step_id)
              .filter(Job.flag == "D"))
        if days:
            _q = _q.filter(Job.day.in_([str(d)[:10] for d in days]))
        rows = _q.all()
        seen = set()
        for r in rows:
            cc_days.setdefault((r.pair, r.lineage_id), []).append(
                (r.day, _naive(r.lastmod)))
            if (r.pair, r.lineage_id) not in seen:
                seen.add((r.pair, r.lineage_id))
                done_cc_rows.append(r)

    if not done_cc_rows:
        session.commit()
        logger.info("[--after cc] REFSTACK jobs: created=0, bumped_to_T=0")
        return 0

    lid_to_str = resolve_lineage_ids(session, {r.lineage_id for r in done_cc_rows})

    # For each (pair, cc_lineage) × refstack_step, build the refstack lineage.
    # Refstack lineage = cc_lineage + "/filter_N/refstack_M" when filter is a
    # pass-through, but since filter is a pass-through node (no jobs, no worker)
    # the lineage string convention includes filter in the path only when it
    # appears in get_lineages_to_step_id paths.  We derive the refstack lineage
    # by querying graph paths from cc to refstack (via filter pass-through).
    from .core.workflow import get_lineages_to_step_id

    # desired: (ref_step_id, "REF", pair, lineage_id) -> (jobtype, lineage_str)
    desired: dict = {}
    triggers: dict = {}   # desired key -> {(pair, cc_lineage_id)}
    _ref_filter_cache: dict = {}

    for ref_step in refstack_steps:
        # All DAG paths from root to this refstack step
        ref_paths = get_lineages_to_step_id(session, step_id=ref_step.step_id, include_self=True)

        for row in done_cc_rows:
            pair = row.pair
            cc_lineage_str = lid_to_str.get(row.lineage_id, "")
            if not cc_lineage_str:
                continue
            cc_names = [n for n in cc_lineage_str.split("/") if n and "global" not in n]

            # Find a graph path that starts with the cc lineage names
            for path in ref_paths:
                path_names = [s.step_name for s in path if s.step_name and "global" not in s.step_name]
                if len(path_names) < len(cc_names):
                    continue
                if path_names[:len(cc_names)] != cc_names:
                    continue
                # refstack is a sibling of stack: ignore graph paths that
                # reach it through a stack step (legacy stack -> refstack
                # links), they are not lineages refstack writes to
                if any(n.startswith("stack_") for n in path_names[:-1]):
                    continue
                # pair types the filter does not compute (filter.CC/AC/SC
                # = N) have no stacks: no REF job for them
                _a, _b = pair.split(":") if ":" in pair else (pair, None)
                if not _filter_allows_pair(session, _ref_filter_cache, path_names,
                                           _a == _b):
                    continue
                # This path extends the cc lineage to refstack_M
                refstack_lineage = "/".join(path_names)
                lid = _get_or_create_lineage_id(session, refstack_lineage)
                key = (ref_step.step_id, "REF", pair, lid)
                if key not in desired:
                    desired[key] = (ref_step.step_name, refstack_lineage)
                triggers.setdefault(key, set()).add((pair, row.lineage_id))
                # no break: several filters (filter_1, filter_2, ...) lead
                # from the same cc lineage to this refstack step, each is a
                # separate lineage and needs its own REF job

    logger.info(f"[--after cc] desired REFSTACK REF jobs: {len(desired)}")
    if not desired:
        session.commit()
        logger.info("[--after cc] REFSTACK jobs: created=0, bumped_to_T=0")
        return 0

    # Bulk fetch existing refstack REF jobs
    ref_step_ids = list({k[0] for k in desired})
    existing_rows = (
        session.query(Job.ref, Job.step_id, Job.pair, Job.lineage_id, Job.flag,
                      Job.lastmod)
        .filter(Job.step_id.in_(ref_step_ids))
        .filter(Job.day == "REF")
        .all()
    )
    existing_map: dict = {}
    for r in existing_rows:
        existing_map[(r.step_id, "REF", r.pair, r.lineage_id)] = (
            r.ref, r.flag, _naive(r.lastmod))
    windows = {st.step_id: _ref_window(session, st) for st in refstack_steps}

    to_insert = []
    to_bump_refs = []
    for key, (jobtype, refstack_lineage) in desired.items():
        step_id, day, pair, lid = key
        existing = existing_map.get(key)
        if existing is None:
            to_insert.append({
                "day":        "REF",
                "pair":       pair,
                "jobtype":    jobtype,
                "step_id":    step_id,
                "priority":   0,
                "flag":       "T",
                "lastmod":    now,
                "lineage_id": lid,
            })
        else:
            ref_pk, flag, t_ref = existing
            if flag == "F" or (flag == "D" and _ref_inputs_changed(
                    windows.get(step_id), t_ref,
                    (d for k in triggers.get(key, ()) for d in cc_days.get(k, ())))):
                to_bump_refs.append(ref_pk)

    created, bumped = bulk_upsert_jobs(session, to_insert, to_bump_refs, now)
    session.commit()
    logger.info(f"[--after cc] REFSTACK jobs: created={created}, bumped_to_T={bumped}")
    return created + bumped


def propagate_mwcs_jobs_from_stack_done(session, pairs=None):
    """
    Create TODO mwcs/stretching/wavelet jobs directly from Done stack jobs,
    for the case where stack is linked directly to a dv/v step (no refstack).

    This handles the topology: filter_N -> stack_N -> mwcs_N  (no refstack).
    Lineage: …/stack_N/mwcs_1  (no refstack_M in the string).

    Called by propagate_downstream when stack Done has direct WorkflowLinks
    to mwcs/stretching/wavelet categories.

    Performance: fully batched — no per-job DB round-trips.
    """
    Job = _Job
    WorkflowStep = _WorkflowStep

    now = datetime.datetime.now(datetime.timezone.utc)
    created = 0

    _dvv_cats = set(get_workflow_chains().get("stack", {}).get("next_steps", [])) & \
                {"mwcs", "stretching", "wavelet"}
    if not _dvv_cats:
        return 0

    stack_steps = query_active_steps(session, "stack")
    if not stack_steps:
        return 0

    desired: dict = {}
    up_time: dict = {}

    # Pre-build: for each stack step, find refstack steps linked from it.
    # Used to exclude dvv steps already reachable via refstack (those are
    # handled by propagate_mwcs_jobs_from_refstack_done, not here).
    _refstack_targets_by_stack: dict = {}  # stack_step_id -> set of mwcs step_ids reachable via refstack
    WFLink = _WorkflowLink
    for stack_step in stack_steps:
        via_refstack_mwcs_ids: set = set()
        refstack_links = (
            session.query(WorkflowStep)
            .join(WFLink, WFLink.to_step_id == WorkflowStep.step_id)
            .filter(WFLink.from_step_id == stack_step.step_id)
            .filter(WFLink.is_active.is_(True))
            .filter(WorkflowStep.category == "refstack")
            .all()
        )
        for ref_step in refstack_links:
            mwcs_via_ref = (
                session.query(WorkflowStep.step_id)
                .join(WFLink, WFLink.to_step_id == WorkflowStep.step_id)
                .filter(WFLink.from_step_id == ref_step.step_id)
                .filter(WFLink.is_active.is_(True))
                .filter(WorkflowStep.category.in_(_dvv_cats))
                .all()
            )
            via_refstack_mwcs_ids.update(sid for (sid,) in mwcs_via_ref)
        _refstack_targets_by_stack[stack_step.step_id] = via_refstack_mwcs_ids

    for stack_step in stack_steps:
        via_refstack = _refstack_targets_by_stack.get(stack_step.step_id, set())
        dvv_successors = (
            session.query(WorkflowStep)
            .join(WFLink, WFLink.to_step_id == WorkflowStep.step_id)
            .filter(WFLink.from_step_id == stack_step.step_id)
            .filter(WFLink.is_active.is_(True))
            .filter(WorkflowStep.category.in_(_dvv_cats))
            .all()
        )
        # Exclude dvv steps reachable via refstack — handled by the refstack propagator
        dvv_successors = [s for s in dvv_successors if s.step_id not in via_refstack]
        if not dvv_successors:
            continue

        # Fetch Done stack jobs: (pair, day, lineage_id)
        done_rows = (
            session.query(Job.pair, Job.day, Job.lineage_id, Job.lastmod)
            .filter(Job.step_id == stack_step.step_id)
            .filter(Job.flag == "D")
            .filter(Job.day != "REF")
            .filter(Job.pair.in_(pairs) if pairs else True)
            .all()
        )
        if not done_rows:
            continue

        lid_to_str = resolve_lineage_ids(session, {r.lineage_id for r in done_rows})

        for row in done_rows:
            stack_lineage = lid_to_str.get(row.lineage_id, "")
            if not stack_lineage:
                continue
            for dvv_step in dvv_successors:
                dvv_lineage = stack_lineage + "/" + dvv_step.step_name
                lid = _get_or_create_lineage_id(session, dvv_lineage)
                key = (dvv_step.step_id, row.day, row.pair, lid)
                if key not in desired:
                    desired[key] = (dvv_step.step_name, 0)
                if _naive(row.lastmod):
                    up_time[key] = max(up_time.get(key) or _naive(row.lastmod),
                                       _naive(row.lastmod))

    if not desired:
        session.commit()
        return 0

    dvv_step_ids = list({k[0] for k in desired})
    desired_days = list({k[1] for k in desired})
    existing_keys: set = set()
    existing_rows = (
        session.query(Job.ref, Job.step_id, Job.day, Job.pair, Job.lineage_id,
                      Job.flag, Job.lastmod)
        .filter(Job.step_id.in_(dvv_step_ids))
        .filter(Job.day.in_(desired_days))
        .all()
    )
    to_bump_refs = _newer_upstream(existing_rows, up_time, existing_keys)

    to_insert = [
        {"day": day, "pair": pair, "jobtype": jobtype,
         "step_id": step_id, "priority": priority,
         "flag": "T", "lastmod": now, "lineage_id": lid}
        for key, (jobtype, priority) in desired.items()
        if key not in existing_keys
        for step_id, day, pair, lid in [key]
    ]

    created, bumped = bulk_upsert_jobs(session, to_insert, to_bump_refs, now)
    session.commit()
    logger.info(f"[stack->mwcs direct] MWCS/stretching/wavelet jobs created: {created}, "
                f"queued again (newer stack): {bumped}")
    return created + bumped


def propagate_mwcs_jobs_from_refstack_done(session, pairs=None):
    """
    Create TODO mwcs/stretching/wavelet jobs when both sides of the join are Done.

    Stack and refstack are now siblings.  A dv/v job (mwcs/stretching/wavelet)
    requires BOTH:
      - a Done refstack_M REF sentinel for the pair
      - Done stack_N day jobs for the pair

    All (stack_N × refstack_M) combos that share a common cc/filter lineage
    prefix and are both linked to the same mwcs/stretching/wavelet step via
    WorkflowLinks are considered.

    Lineage convention (option A1):
        …/cc_1/filter_1/stack_N/refstack_M/mwcs_1

    ``lineage_names_mov`` (strips refstack_*) resolves to the stack folder for
    CCF reads; the full lineage resolves to the refstack folder for REF reads.

    Called by propagate_downstream for both stack and refstack completion, and
    via msnoise new_jobs --after refstack (or --after stack).

    Performance: fully batched — no per-job DB round-trips. *pairs* limits
    the work to the station pairs of the batch a worker just finished.
    """
    Job = _Job
    WorkflowStep = _WorkflowStep
    WFLink = _WorkflowLink

    now = datetime.datetime.now(datetime.timezone.utc)
    created = 0

    refstack_steps = query_active_steps(session, "refstack")
    if not refstack_steps:
        logger.warning("[--after refstack] No active refstack steps found.")
        return 0

    stack_steps = query_active_steps(session, "stack")
    if not stack_steps:
        logger.warning("[--after refstack] No active stack steps found.")
        return 0

    ref_lineage_ids_all: set = set()
    done_ref_by_step: dict = {}
    for ref_step in refstack_steps:
        rows = (
            session.query(Job.pair, Job.lineage_id, Job.lastmod)
            .filter(Job.step_id == ref_step.step_id)
            .filter(Job.flag == "D")
            .filter(Job.day == "REF")
            .filter(Job.pair.in_(pairs) if pairs else True)
            .all()
        )
        if rows:
            done_ref_by_step[ref_step.step_id] = rows
            ref_lineage_ids_all.update(r.lineage_id for r in rows if r.lineage_id)

    if not done_ref_by_step:
        session.commit()
        logger.info("[--after refstack] No Done REF jobs found.")
        return 0

    ref_lid_to_str = resolve_lineage_ids(session, ref_lineage_ids_all)

    stack_days_by_step_pair: dict = {}
    stack_lin_ids_all: set = set()
    stack_time: dict = {}   # (stack step, pair, lineage, day) -> lastmod
    up_time: dict = {}      # desired key -> latest upstream (stack or REF) lastmod
    for stack_step in stack_steps:
        rows = (
            session.query(Job.pair, Job.day, Job.lineage_id, Job.lastmod)
            .filter(Job.step_id == stack_step.step_id)
            .filter(Job.flag == "D")
            .filter(Job.day != "REF")
            .filter(Job.pair.in_(pairs) if pairs else True)
            .all()
        )
        by_pair: dict = {}
        for r in rows:
            by_pair.setdefault(r.pair, {}).setdefault(r.lineage_id, set()).add(r.day)
            stack_lin_ids_all.add(r.lineage_id)
            stack_time[(stack_step.step_id, r.pair, r.lineage_id, r.day)] = _naive(r.lastmod)
        if by_pair:
            stack_days_by_step_pair[stack_step.step_id] = by_pair

    stack_lid_to_str = resolve_lineage_ids(session, stack_lin_ids_all)

    desired: dict = {}
    dvv_categories = set(get_workflow_chains().get("refstack", {}).get("next_steps", []))
    _reach_cache: dict = {}

    def _rolling_ref_reach_cached(ref_step, stack_step):
        k = (ref_step.step_id, stack_step.step_id)
        if k not in _reach_cache:
            _reach_cache[k] = _rolling_ref_reach(session, ref_step, stack_step)
        return _reach_cache[k]

    for ref_step in refstack_steps:
        dvv_successors = (
            session.query(WorkflowStep)
            .join(WFLink, WFLink.to_step_id == WorkflowStep.step_id)
            .filter(WFLink.from_step_id == ref_step.step_id)
            .filter(WFLink.is_active.is_(True))
            .filter(WorkflowStep.category.in_(dvv_categories))
            .all()
        )
        if not dvv_successors:
            continue

        ref_rows = done_ref_by_step.get(ref_step.step_id, [])
        if not ref_rows:
            continue

        for ref_row in ref_rows:
            pair = ref_row.pair
            refstack_lineage = ref_lid_to_str.get(ref_row.lineage_id, "")
            if not refstack_lineage:
                continue

            refstack_names = [n for n in refstack_lineage.split("/") if n and "global" not in n]
            cc_filter_prefix = refstack_names[:-1]

            for stack_step in stack_steps:
                by_pair = stack_days_by_step_pair.get(stack_step.step_id, {})
                pair_lids = by_pair.get(pair, {})
                if not pair_lids:
                    continue

                for stack_lid, days in pair_lids.items():
                    stack_lineage = stack_lid_to_str.get(stack_lid, "")
                    if not stack_lineage:
                        continue
                    stack_names = [n for n in stack_lineage.split("/") if n and "global" not in n]
                    if stack_names[:-1] != cc_filter_prefix:
                        continue

                    joint_prefix = stack_lineage + "/" + ref_step.step_name
                    # rolling reference: a stack day newer than the dv/v rows
                    # after it (backfill) re-queues them too
                    reach = _rolling_ref_reach_cached(ref_step, stack_step)
                    later = (_rolling_ref_later_days(sorted(days), reach)
                             if reach else {})
                    for day in days:
                        for dvv_step in dvv_successors:
                            dvv_lineage = joint_prefix + "/" + dvv_step.step_name
                            lid = _get_or_create_lineage_id(session, dvv_lineage)
                            key = (dvv_step.step_id, day, pair, lid)
                            if key not in desired:
                                desired[key] = (dvv_step.step_name, 0)
                            _ts = [t for t in (stack_time.get((stack_step.step_id, pair,
                                                               stack_lid, day)),
                                               _naive(ref_row.lastmod)) if t]
                            if _ts:
                                up_time[key] = max(_ts + ([up_time[key]] if key in up_time else []))
                            _t = stack_time.get((stack_step.step_id, pair, stack_lid, day))
                            for d2 in (later.get(day, ()) if _t else ()):
                                k2 = (dvv_step.step_id, d2, pair, lid)
                                if k2 not in up_time or _t > up_time[k2]:
                                    up_time[k2] = _t

    logger.info(f"[--after refstack] desired MWCS/stretching/wavelet jobs: {len(desired)}")
    if not desired:
        session.commit()
        return 0

    dvv_step_ids = list({k[0] for k in desired})
    desired_days = list({k[1] for k in desired})
    existing_keys: set = set()
    existing_rows = (
        session.query(Job.ref, Job.step_id, Job.day, Job.pair, Job.lineage_id,
                      Job.flag, Job.lastmod)
        .filter(Job.step_id.in_(dvv_step_ids))
        .filter(Job.day.in_(desired_days))
        .all()
    )
    to_bump_refs = _newer_upstream(existing_rows, up_time, existing_keys)

    to_insert = [
        {"day": day, "pair": pair, "jobtype": jobtype,
         "step_id": step_id, "priority": priority,
         "flag": "T", "lastmod": now, "lineage_id": lid}
        for key, (jobtype, priority) in desired.items()
        if key not in existing_keys
        for step_id, day, pair, lid in [key]
    ]

    created, bumped = bulk_upsert_jobs(session, to_insert, to_bump_refs, now)
    session.commit()
    logger.info(f"[--after refstack] MWCS/stretching/wavelet jobs created: {created}, "
                f"queued again (newer stack/REF): {bumped}")
    return created + bumped


def propagate_dvv_jobs_from_dtt_done(session, source_category: str, lineages=None) -> int:
    """Insert one ``day="DVV"`` job per unique lineage into each downstream
    DVV step when the parent DTT step has at least one DONE job.

    Unlike the per-day passthrough used for MWCS/stretching/WCT jobs,
    DVV aggregation operates over the **full time series** of all pairs at
    once, so a single sentinel job per lineage is sufficient.

    :param source_category: ``"mwcs_dtt"``, ``"stretching"``, or
        ``"wct_dtt"`` — the parent DTT step category.
    :param lineages: only these parent lineage strings (the batch a worker
        just finished); ``None`` scans every Done parent job.
    :returns: Number of new DVV jobs created or reset to ``"T"``.

    Performance: fully batched — no per-job DB round-trips.
    """
    # Derive the DVV target from the workflow topology (plugin-aware)
    _chains = get_workflow_chains()
    _next = _chains.get(source_category, {}).get("next_steps", [])
    target_category = next(
        (cat for cat in _next if _chains.get(cat, {}).get("is_terminal", False)),
        None,
    )
    if target_category is None:
        raise ValueError(
            f"Unknown or non-terminal source_category {source_category!r}. "
            f"Expected a DTT-like category with a terminal DVV successor."
        )

    Job = _Job
    WorkflowStep = _WorkflowStep
    WFLink = _WorkflowLink

    now = datetime.datetime.now(datetime.timezone.utc)
    created = 0

    parent_steps = query_active_steps(session, source_category)

    # desired: dvv_lineage_str -> (dvv_step_id, dvv_step_name, dvv_lineage_id)
    desired: dict = {}

    for parent_step in parent_steps:
        dvv_steps = (
            session.query(WorkflowStep)
            .join(WFLink, WFLink.to_step_id == WorkflowStep.step_id)
            .filter(WFLink.from_step_id == parent_step.step_id)
            .filter(WFLink.is_active.is_(True))
            .filter(WorkflowStep.category == target_category)
            .all()
        )
        if not dvv_steps:
            continue

        if lineages is not None:
            done_lineages = [l for l in lineages
                             if l.rstrip("/").split("/")[-1] == parent_step.step_name]
        else:
            done_lineages = (
                session.query(Lineage.lineage_str)
                .join(Job, Job.lineage_id == Lineage.lineage_id)
                .filter(Job.step_id == parent_step.step_id)
                .filter(Job.flag == "D")
                .distinct()
                .all()
            )
            done_lineages = [row[0] for row in done_lineages if row[0]]
        if not done_lineages:
            continue

        for dvv_step in dvv_steps:
            for parent_lineage_str in done_lineages:
                dvv_lineage_str = parent_lineage_str.rstrip("/") + "/" + dvv_step.step_name
                if dvv_lineage_str not in desired:
                    lid = _get_or_create_lineage_id(session, dvv_lineage_str)
                    desired[dvv_lineage_str] = (dvv_step.step_id, dvv_step.step_name, lid)

    if not desired:
        session.commit()
        logger.info(f"[--after {source_category}] DVV aggregate jobs created: 0")
        return 0

    # One bulk SELECT for all existing DVV sentinel jobs
    dvv_step_ids = list({v[0] for v in desired.values()})
    existing_rows = (
        session.query(Job.ref, Job.lineage_id, Job.flag)
        .filter(Job.step_id.in_(dvv_step_ids))
        .filter(Job.day == "DVV")
        .all()
    )
    existing_by_lid: dict = {}  # lineage_id -> (ref, flag)
    for r in existing_rows:
        existing_by_lid[r.lineage_id] = (r.ref, r.flag)

    to_insert = []
    to_bump_refs = []

    for dvv_lineage_str, (step_id, step_name, lid) in desired.items():
        existing = existing_by_lid.get(lid)
        if existing is None:
            to_insert.append({
                "day":        "DVV",
                "pair":       "ALL",
                "jobtype":    step_name,
                "step_id":    step_id,
                "priority":   0,
                "flag":       "T",
                "lastmod":    now,
                "lineage_id": lid,
            })
        else:
            ref, flag = existing
            if flag != "T":
                to_bump_refs.append(ref)

    created, bumped = bulk_upsert_jobs(session, to_insert, to_bump_refs, now)
    session.commit()
    logger.info(
        f"[--after {source_category}] DVV aggregate jobs created: {created}, bumped: {bumped}"
    )
    return created + bumped


def create_passthrough_jobs_from_done_parent(session, parent_step, child_step):
    """
    DONE parent_step jobs -> TODO child_step jobs, preserving (day, pair).

    This is the "HPC passthrough" rule used from CC downstream in your setup.

    Performance: fully batched — lineage paths and filter gating computed once,
    existing jobs fetched in one query, inserts via bulk_insert_mappings.
    """
    Job = _Job

    now = datetime.datetime.now(datetime.timezone.utc)
    created = 0

    done_parent_rows = (
        session.query(Job.day, Job.pair, Job.lineage_id, Job.lastmod)
        .filter(Job.step_id == parent_step.step_id)
        .filter(Job.flag == "D")
        .filter(Job.day != "REF")
        .filter(Job.day != "DVV")
        .all()
    )
    if not done_parent_rows:
        return 0

    lid_to_str = resolve_lineage_ids(session, {r.lineage_id for r in done_parent_rows})

    child_priority = getattr(child_step, "priority", 0) or 0

    # Build desired set: child lineage = parent lineage + child step name.
    # This is correct for all direct-successor transitions (mwcs→mwcs_dtt,
    # wavelet→wavelet_dtt, etc.) where there are no pass-through nodes between
    # parent and child.  The old graph-walk approach via get_lineages_to_step_id
    # broke when mwcs job lineages contain stack_N/refstack_M prefixes that
    # don't exist as WorkflowLink paths (convention A1 diverges from graph).
    desired: dict = {}  # (step_id, day, pair, lineage_id) -> child_lid
    up_time: dict = {}

    for row in done_parent_rows:
        parent_lineage_str = lid_to_str.get(row.lineage_id, "")
        if not parent_lineage_str:
            raise ValueError("DONE parent job has empty lineage (v2 assumption)")

        child_lin = parent_lineage_str + "/" + child_step.step_name
        child_lid = _get_or_create_lineage_id(session, child_lin)
        key = (child_step.step_id, row.day, row.pair, child_lid)
        if key not in desired:
            desired[key] = child_lid
        if _naive(row.lastmod):
            up_time[key] = _naive(row.lastmod)

    if not desired:
        return 0

    # Only load existing rows for the days we intend to insert — O(desired)
    desired_days = list({k[1] for k in desired})
    existing_keys: set = set()
    existing_rows = (
        session.query(Job.ref, Job.step_id, Job.day, Job.pair, Job.lineage_id,
                      Job.flag, Job.lastmod)
        .filter(Job.step_id == child_step.step_id)
        .filter(Job.day.in_(desired_days))
        .all()
    )
    to_bump_refs = _newer_upstream(existing_rows, up_time, existing_keys)

    to_insert = [
        {"day": day, "pair": pair, "jobtype": child_step.step_name,
         "step_id": step_id, "priority": child_priority,
         "flag": "T", "lastmod": now, "lineage_id": lid}
        for key, child_lid in desired.items()
        if key not in existing_keys
        for step_id, day, pair, lid in [key]
    ]

    created, bumped = bulk_upsert_jobs(session, to_insert, to_bump_refs, now)
    return created + bumped


def propagate_psd_rms_jobs_from_psd_done(session, days=None):
    """Create TODO psd_rms jobs from DONE psd jobs.

    For each DONE ``psd_N`` job (station, day), find all active ``psd_rms``
    successor steps linked to that psd step and create a matching
    ``psd_rms_M`` job for the same (station, day) if one does not already
    exist.

    The job ``lineage`` field is set to the upstream psd step name
    (e.g. ``"psd_1"``), so that :func:`~msnoise.s21_psd_compute_rms.main`
    knows where to look for NC files.

    Called via ``msnoise new_jobs --after psd``.

    Performance: fully batched — no per-job DB round-trips.

    :returns: Number of jobs created.
    :rtype: int
    """
    Job = _Job
    WorkflowStep = _WorkflowStep
    WFLink = _WorkflowLink

    now = datetime.datetime.now(datetime.timezone.utc)
    created = 0

    psd_steps = query_active_steps(session, "psd")

    if not psd_steps:
        logger.warning("[--after psd] No active psd steps found.")
        return 0

    # desired: (psd_rms_step_id, day, pair, lineage_id) -> (jobtype, priority)
    desired: dict = {}
    up_time: dict = {}

    for psd_step in psd_steps:
        psd_rms_steps = (
            session.query(WorkflowStep)
            .join(WFLink, WFLink.to_step_id == WorkflowStep.step_id)
            .filter(WFLink.from_step_id == psd_step.step_id)
            .filter(WFLink.is_active.is_(True))
            .filter(WorkflowStep.category == "psd_rms")
            .all()
        )
        if not psd_rms_steps:
            continue

        # Fetch only the columns we need (one query per psd_step)
        _q = (session.query(Job.day, Job.pair, Job.lastmod)
              .filter(Job.step_id == psd_step.step_id)
              .filter(Job.flag == "D"))
        if days:   # the batch a worker just finished
            _q = _q.filter(Job.day.in_([str(d)[:10] for d in days]))
        done_psd_rows = _q.all()
        if not done_psd_rows:
            continue

        for psd_rms_step in psd_rms_steps:
            # Lineage must include the current psd_rms step so that
            # get_next_lineage_batch builds MSNoiseParams with a 'psd_rms' layer.
            # Pattern matches all other propagate_* functions: parent/child.
            lineage = f"{psd_step.step_name}/{psd_rms_step.step_name}"
            lineage_id = _get_or_create_lineage_id(session, lineage)

            for row in done_psd_rows:
                key = (psd_rms_step.step_id, row.day, row.pair, lineage_id)
                if key not in desired:
                    desired[key] = (psd_rms_step.step_name, 0)
                if _naive(row.lastmod):
                    up_time[key] = _naive(row.lastmod)

    if not desired:
        session.commit()
        logger.info("[--after psd] PSD_RMS jobs created: 0")
        return 0

    # Only load existing rows for the days we intend to insert — O(desired)
    psd_rms_step_ids = list({k[0] for k in desired})
    desired_days = list({k[1] for k in desired})
    existing_keys: set = set()
    existing_rows = (
        session.query(Job.ref, Job.step_id, Job.day, Job.pair, Job.lineage_id,
                      Job.flag, Job.lastmod)
        .filter(Job.step_id.in_(psd_rms_step_ids))
        .filter(Job.day.in_(desired_days))
        .all()
    )
    # Done psd_rms jobs whose PSD was recomputed after them are queued again
    to_bump_refs = _newer_upstream(existing_rows, up_time, existing_keys)

    to_insert = [
        {"day": day, "pair": pair, "jobtype": jobtype,
         "step_id": step_id, "priority": priority,
         "flag": "T", "lastmod": now, "lineage_id": lid}
        for key, (jobtype, priority) in desired.items()
        if key not in existing_keys
        for step_id, day, pair, lid in [key]
    ]

    created, bumped = bulk_upsert_jobs(session, to_insert, to_bump_refs, now)
    session.commit()
    logger.info(f"[--after psd] PSD_RMS jobs created: {created}, queued again: {bumped}")
    return created + bumped
def propagate_first_runnable_from_category(session, source_category, skip_categories=None):
    """
    For each WorkflowStep in `source_category`:
      - find first runnable steps per branch (skipping categories like "filter")
      - create passthrough jobs for those runnable steps from DONE parent jobs

    Returns total number of created jobs.
    """
    if skip_categories is None:
        skip_categories = {"filter"}

    from .core.workflow import get_first_runnable_steps_per_branch
    WorkflowStep = _WorkflowStep

    parent_steps = (
        session.query(WorkflowStep)
        .filter(WorkflowStep.category == source_category)
        .filter(WorkflowStep.is_active.is_(True))
        .all()
    )

    total_created = 0
    for parent_step in parent_steps:
        runnable_children = get_first_runnable_steps_per_branch(
            session,
            source_step_id=parent_step.step_id,
            skip_categories=skip_categories,
        )
        for child_step in runnable_children:
            total_created += create_passthrough_jobs_from_done_parent(
                session=session,
                parent_step=parent_step,
                child_step=child_step,
            )

    session.commit()
    return total_created


def create_cc_jobs_from_preprocess(session, days=None):
    """
    Create CC jobs based on completed preprocess jobs.

    This function looks for preprocess jobs marked as 'D'one and creates
    corresponding CC jobs based on workflow links and CC step configurations.

    :param days: only these days (the batch a worker just finished; a
        preprocess batch holds every station of its day). ``None`` scans
        every Done preprocess job.
    """
    from .core.config import get_config_set_details
    from .core.workflow import get_step_successors

    Job = _Job
    WorkflowStep = _WorkflowStep

    logger.info('Creating CC jobs from completed preprocess jobs')

    # Get all preprocess steps
    preprocess_steps = session.query(WorkflowStep) \
        .filter(WorkflowStep.category == "preprocess") \
        .filter(WorkflowStep.is_active.is_(True)) \
        .all()

    all_jobs = []
    crap_all_jobs_text = set()  # set: O(1) lookup vs O(N) list — critical at large N
    count = 0
    now = datetime.datetime.now(datetime.timezone.utc)

    for preprocess_step in preprocess_steps:
        logger.debug(f'Processing preprocess step: {preprocess_step.step_name}')

        # Get CC steps that follow this preprocess step
        cc_successor_steps = get_step_successors(session, preprocess_step.step_id)
        cc_steps = [step for step in cc_successor_steps if step.category == "cc"]

        if not cc_steps:
            logger.debug(f'No CC successors found for {preprocess_step.step_name}')
            continue

        # Get all completed preprocess jobs for this step
        _q = session.query(Job) \
            .filter(Job.jobtype == preprocess_step.step_name) \
            .filter(Job.step_id == preprocess_step.step_id) \
            .filter(Job.flag == 'D')
        if days:
            _q = _q.filter(Job.day.in_([str(d)[:10] for d in days]))
        completed_jobs = _q.all()

        if not completed_jobs:
            logger.debug(f'No completed jobs found for {preprocess_step.step_name}')
            continue

        # Group completed jobs by day
        jobs_by_day = {}
        for job in completed_jobs:
            day = job.day
            if day not in jobs_by_day:
                jobs_by_day[day] = []
            jobs_by_day[day].append(job)

        # Create CC jobs for each CC step
        for cc_step in cc_steps:
            logger.debug(f'Creating jobs for CC step: {cc_step.step_name}')

            # Get CC step configuration
            cc_config = get_config_set_details(session, cc_step.category,
                                               cc_step.set_number, format='AttribDict')

            if not cc_config:
                logger.error(f'No configuration found for CC step: {cc_step.step_name}')
                continue

            # Determine job type based on configuration
            has_cross_station = bool(getattr(cc_config, 'components_to_compute', None))
            has_single_station = bool(getattr(cc_config, 'components_to_compute_single_station', None))

            for day, day_jobs in jobs_by_day.items():
                if has_cross_station:
                    # Create cross-station CC jobs (pair-based)
                    stations = [job.pair for job in day_jobs]
                    pairs = create_station_pairs(stations)

                    for pair in pairs:
                        # NEW: for CC jobs created from preprocess outputs, lineage begins at preprocess step
                        # and should include cc_step too.
                        # We keep it aligned with your folder tree: preprocess_X/cc_Y
                        lineage = f"{preprocess_step.step_name}/{cc_step.step_name}"
                        job_data = {
                            "day": day,
                            "pair": pair,
                            "jobtype": cc_step.step_name,
                            "step_id": cc_step.step_id,
                            "priority": getattr(cc_step, 'priority', 0),
                            "flag": "T",
                            "lastmod": now,
                            "category": cc_step.category,
                            "set_number": cc_step.set_number,
                            "lineage": lineage,  # <-- NEW
                        }

                        jobtxt = ''.join(str(x) for x in job_data.values())
                        if jobtxt not in crap_all_jobs_text:
                            all_jobs.append(job_data)
                            crap_all_jobs_text.add(jobtxt)
                            count += 1

                if has_single_station:
                    # Create single-station CC jobs
                    for job in day_jobs:
                        lineage = f"{preprocess_step.step_name}/{cc_step.step_name}"  # <-- NEW
                        job_data = {
                            "day": day,
                            "pair": f"{job.pair}:{job.pair}",  # Single station
                            "jobtype": cc_step.step_name,
                            "step_id": cc_step.step_id,
                            "priority": getattr(cc_step, 'priority', 0),
                            "flag": "T",
                            "lastmod": now,
                            "category": cc_step.category,
                            "set_number": cc_step.set_number,
                            "lineage": lineage,  # <-- NEW
                        }

                        jobtxt = ''.join(str(x) for x in job_data.values())
                        if jobtxt not in crap_all_jobs_text:
                            all_jobs.append(job_data)
                            crap_all_jobs_text.add(jobtxt)
                            count += 1

    return all_jobs, count

def create_station_pairs(stations):
    """
    Create station pairs for cross-station correlation.

    Station pairs are always sorted alphabetically (sta1 < sta2) to ensure
    consistent pair naming regardless of processing order — this is MSNoise's
    convention throughout the codebase.

    :param stations: List of station identifiers (NET.STA.LOC format)
    :return: List of station pairs
    """
    pairs = []
    sorted_stations = sorted(stations)
    for i in range(len(sorted_stations)):
        for j in range(i + 1, len(sorted_stations)):
            sta1, sta2 = sorted_stations[i], sorted_stations[j]
            pair = f"{sta1}:{sta2}"
            pairs.append(pair)
    return pairs


def main(init=False, nocc=False, after=False):
    """Create jobs from the DataAvailability table (``msnoise new_jobs``).

    New or modified data files make preprocess/CC jobs (or PSD jobs) for
    their days; ``init`` treats every file as new. Downstream jobs are
    created later, when upstream jobs finish (see :mod:`msnoise.core.workflow`).
    """
    logger.info('*** Starting: New Jobs (Workflow-aware) ***')

    db = connect()
    # params = get_params(db)

    # flow: ? --after <category> (hpc mode)?
    if after:
        source_category = str(after).strip().lower()

        params = get_params(db)
        # flow: Create the next step's jobs from the Done jobs of that category, then stop
        if not params.global_.hpc:
            logger.debug(
                f"new_jobs --after {source_category}: hpc=False, propagation is "
                "normally handled inline by worker scripts via propagate_downstream(). "
                "Running anyway for compatibility (e.g. manual re-runs, tests)."
            )
            # Fall through — run the propagation. In hpc=False mode this is
            # a reconciliation pass; inline workers already handle the hot path.

        # Optional validation: ensure it's a known config-set type/category
        allowed_categories = set(get_workflow_order())
        if source_category not in allowed_categories:
            raise ValueError(
                f"Invalid --after value '{after}'. Expected a config set type/category, "
                f"one of: {sorted(allowed_categories)}"
            )

        if source_category == "cc":
            # cc → stack jobs AND refstack REF sentinels (siblings under filter)
            created  = propagate_stack_jobs_from_cc_done(session=db)
            created += propagate_refstack_jobs_from_cc_done(session=db)
            logger.info(f'Propagation from category "cc" created/updated {created} STACK+REFSTACK job(s)')
            return

        if source_category == "stack":
            # stack Done → mwcs via refstack (join-gated) AND/OR directly
            created  = propagate_mwcs_jobs_from_refstack_done(session=db)
            created += propagate_mwcs_jobs_from_stack_done(session=db)
            logger.info(f'Propagation from category "stack" created {created} MWCS/stretching/wavelet job(s)')
            return

        # preprocess→cc is a fan-out: one single-station job → many station-pair jobs.
        # propagate_first_runnable_from_category can't handle that (it assumes pair format
        # is preserved), so we use the dedicated function instead.
        if source_category == "preprocess":
            cc_jobs, _ = create_cc_jobs_from_preprocess(session=db)
            created = 0
            if cc_jobs:
                Job = _Job
                now = datetime.datetime.now(datetime.timezone.utc)

                # Resolve all unique lineage strings → IDs in one batch,
                # then filter against existing jobs (handles re-runs).
                unique_lineages = {j['lineage'] for j in cc_jobs}
                lineage_id_map  = {
                    ls: _get_or_create_lineage_id(db, ls)
                    for ls in unique_lineages
                }

                # Build desired key set for dedup check
                cc_step_ids = list({j['step_id'] for j in cc_jobs})
                desired_days = list({j['day'] for j in cc_jobs})
                existing = set()
                existing_rows = (
                    db.query(Job.ref, Job.step_id, Job.day, Job.pair, Job.lineage_id,
                             Job.flag, Job.lastmod)
                    .filter(Job.step_id.in_(cc_step_ids))
                    .filter(Job.day.in_(desired_days))
                    .all()
                )
                # Done CC jobs whose station data were preprocessed again
                # after them (cron: modified data) are queued again
                pre_time = {}
                for r in (db.query(Job.day, Job.pair, Job.lastmod)
                          .join(_WorkflowStep, Job.step_id == _WorkflowStep.step_id)
                          .filter(_WorkflowStep.category == "preprocess")
                          .filter(Job.flag == "D")
                          .filter(Job.day.in_(desired_days))):
                    t = _naive(r.lastmod)
                    k = (r.day, r.pair)
                    if t and (k not in pre_time or t > pre_time[k]):
                        pre_time[k] = t
                to_bump = []
                for r in existing_rows:
                    existing.add((r.step_id, r.day, r.pair, r.lineage_id))
                    t_cc = _naive(r.lastmod)
                    if r.flag == "D" and t_cc and ":" in r.pair:
                        s1, s2 = r.pair.split(":", 1)
                        ts = [t for t in (pre_time.get((r.day, s1)),
                                          pre_time.get((r.day, s2))) if t]
                        if ts and max(ts) > t_cc:
                            to_bump.append(r.ref)

                to_insert = []
                for j in cc_jobs:
                    lid = lineage_id_map[j['lineage']]
                    key = (j['step_id'], j['day'], j['pair'], lid)
                    if key not in existing:
                        to_insert.append({
                            'day':        j['day'],
                            'pair':       j['pair'],
                            'jobtype':    j['jobtype'],
                            'step_id':    j['step_id'],
                            'priority':   j.get('priority', 0),
                            'flag':       'T',
                            'lastmod':    now,
                            'lineage_id': lid,
                        })

                created, bumped = bulk_upsert_jobs(db, to_insert, to_bump, now)
                db.commit()
                created += bumped
            logger.info(f'Propagation from category "preprocess" created or '
                        f'queued again {created} CC job(s)')
            return

        if source_category == "psd":
            created = propagate_psd_rms_jobs_from_psd_done(session=db)
            logger.info(f'Propagation from category "psd" created {created} PSD_RMS job(s)')
            return



        if source_category == "refstack":
            created = propagate_mwcs_jobs_from_refstack_done(session=db)
            logger.info(f'Propagation from category "refstack" created {created} MWCS/stretching/wavelet job(s)')
            return

        # Fire DVV propagation for any DTT-like category whose next step is terminal
        _chains = get_workflow_chains()
        _dtt_categories = {
            cat for cat, meta in _chains.items()
            if not meta.get("is_terminal", False)
            and any(_chains.get(n, {}).get("is_terminal", False)
                    for n in meta.get("next_steps", []))
        }
        if source_category in _dtt_categories:
            created = propagate_dvv_jobs_from_dtt_done(session=db,
                                                        source_category=source_category)
            logger.info(
                f'Propagation from category "{source_category}" '
                f'created {created} DVV aggregate job(s)'
            )
            return

        created = propagate_first_runnable_from_category(
            session=db,
            source_category=source_category,
            skip_categories={"filter"},
        )
        logger.info(f"HPC propagation from category \"{source_category}\" created {created} job(s)")
        return

    logger.debug("Checking plugins' entry points")
    plugins = get_config(db, "plugins", category='global', set_number=1)
    extra_jobtypes_scan_archive = []
    extra_jobtypes_new_files = ["PSD"]
    if plugins:
        from importlib.metadata import entry_points
        plugins = plugins.split(",")
        for ep in entry_points(group='msnoise.plugins.jobtypes'):
            module_name = ep.value.split(":")[0].split(".")[0]
            if module_name in plugins:
                jobtypes = ep.load()()
                for jobtype in jobtypes:
                    if jobtype["after"] == "scan_archive":
                        extra_jobtypes_scan_archive.append(jobtype["name"])
                    elif jobtype["after"] == "new_files":
                        extra_jobtypes_new_files.append(jobtype["name"])

    # Get all workflow steps with category "preprocess"
    workflow_steps = get_workflow_steps(db)
    # flow: Find the preprocess and psd steps
    preprocess_steps = [step for step in workflow_steps if step.category in ["preprocess", "psd"]]

    logger.info('Entry steps (jobs from the data): '
                + (', '.join(s.step_name for s in preprocess_steps) or 'none'))
    for step in preprocess_steps:
        logger.debug(f'  - {step.step_name} (ID: {step.step_id})')

    logger.info('Scanning New/Modified files')
    stations_to_analyse = []
    error = False
    for sta in get_stations(db, all=False):

        if not len(sta.locs()):
            logger.error("You haven't defined location codes to use for %s.%s, "
                         "you should run 'msnoise db update_loc_chan'; exiting." %
                         (sta.net, sta.sta))
            error = True
        for loc in sta.locs():
            stations_to_analyse.append("%s.%s.%s" % (sta.net, sta.sta, loc))
    if error:
        return

    all_jobs = []
    crap_all_jobs_text = set()  # set: O(1) lookup vs O(N) list — critical at large N
    updated_days = []
    nfs = get_new_files(db)
    now = datetime.datetime.now(datetime.timezone.utc)
    start_date, end_date, datelist = build_movstack_datelist(db)
    count = 0
    # Create jobs for single-station workflow steps (PSD, etc.)
    # flow: ? each file flagged N(ew) or M(odified) in the data availability
    for nf in nfs:
        tmp = "%s.%s.%s" % (nf.net, nf.sta, nf.loc)
        if tmp not in stations_to_analyse:
            continue

        _end = nf.endtime
        # a file ending exactly at 00:00:00 holds no sample of that day
        if (_end is not None and nf.starttime is not None and _end > nf.starttime
                and (_end.hour, _end.minute, _end.second, _end.microsecond) == (0, 0, 0, 0)):
            _end = _end - datetime.timedelta(microseconds=1)
        start, end = nf.starttime.date(), _end.date()
        # flow: One job per station and day it covers (inside startdate…enddate), for each preprocess and psd step
        for date in pd.date_range(start, end, freq="D"):
            if filter_within_daterange(date.date(), start_date, end_date):
                updated_days.append(date.date())

                # Create jobs for single-station preprocess steps
                for step in preprocess_steps:
                    #todo add filter on component if nf.chan[-1] in step.
                    if 1:
                        lineage = step.step_name  # <-- NEW: preprocess/qc jobs start lineage at themselves
                        job = {
                            "day": date.date().strftime("%Y-%m-%d"),
                            "pair": "%s.%s.%s" % (nf.net, nf.sta, nf.loc),
                            "jobtype": step.step_name,  # Use step name as jobtype
                            "step_id": step.step_id,
                            "priority": 0,
                            "flag": "T",
                            "lastmod": now,
                            "lineage": lineage,        # <-- NEW
                        }
                        jobtxt = ''.join(str(x) for x in job.values())
                        if jobtxt not in crap_all_jobs_text:
                            all_jobs.append(job)
                            crap_all_jobs_text.add(jobtxt)
                            count += 1

            if init and len(all_jobs) > 1e5:
                logger.debug('Already 100.000 jobs, inserting/updating')
                massive_insert_job(db, all_jobs)
                all_jobs = []


    # flow: Insert the jobs (bulk with --init), or set existing ones back to To do
    if len(all_jobs) != 0:
        logger.debug('Inserting/Updating %i jobs' % len(all_jobs))
        if init:
            massive_insert_job(db, all_jobs)
        else:
            for job in all_jobs:
                # new or modified data: Done days are processed again
                update_job(db, job['day'], job['pair'],
                                    job['jobtype'], job['flag'],
                                    step_id=job.get('step_id'),
                                    priority=job.get('priority', 0),
                                    lineage=job.get('lineage'),  # <-- NEW
                                    commit=False, force=True)
    db.commit()

    # flow: Flag the files A(rchived)
    for sta in get_stations(db, all=True):
        mark_data_availability(db, sta.net, sta.sta, flag='A')

    db.commit()
    logger.info("%i preprocess/PSD job(s) created or queued again for new or "
                "modified data" % count)
    logger.info('*** Finished: New Jobs (Workflow-aware) ***')

    # In hpc=True mode: propagate preprocess→cc explicitly.
    # In hpc=False mode: preprocess workers call propagate_downstream() inline.
    # flow: ? hpc and not --nocc?
    if not nocc:
        _params = get_params(db)
        if _params.global_.hpc:
            logger.info('Creating CC jobs from completed preprocess jobs')
            # flow: Create the cc jobs from the Done preprocess jobs
            cc_jobs, cc_count = create_cc_jobs_from_preprocess(db)
            if cc_jobs:
                logger.debug(f'Inserting/Updating {len(cc_jobs)} CC jobs')
                if init:
                    massive_insert_job(db, cc_jobs)
                else:
                    for job in cc_jobs:
                        update_job(db, job['day'], job['pair'],
                                            job['jobtype'], job['flag'],
                                            step_id=job.get('step_id'),
                                            priority=job.get('priority', 0),
                                            lineage=job.get('lineage'),
                                            commit=False)
                db.commit()
                logger.info(f"Created {cc_count} CC jobs")
        else:
            logger.debug('hpc=False: preprocess→cc propagation handled by propagate_downstream()')

    return count
