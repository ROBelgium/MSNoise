"""Cron re-queue gates: what is recomputed when upstream results change."""
import datetime

from msnoise.msnoise_table_def import Job, WorkflowStep

PAIR = "XX.AAA.00:XX.BBB.00"
T0 = datetime.datetime(2026, 1, 1, 0, 0)
T1 = datetime.datetime(2026, 1, 2, 0, 0)


def _step(db, name):
    return db.query(WorkflowStep).filter_by(step_name=name).first()


def _job(db, step, day, lineage, flag, lastmod, pair=PAIR):
    from msnoise.core.workflow import _get_or_create_lineage_id
    lid = _get_or_create_lineage_id(db, lineage)
    j = Job(day=day, pair=pair, jobtype=step.step_name, flag=flag,
            step_id=step.step_id, priority=0, lastmod=lastmod, lineage_id=lid)
    db.add(j)
    db.commit()
    return j


def _flag(db, job):
    db.expire_all()
    return db.query(Job.flag).filter(Job.ref == job.ref).scalar()


def test_stack_requeued_when_cc_newer(project):
    from msnoise.s02_new_jobs import propagate_stack_jobs_from_cc_done
    db = project
    cc, st = _step(db, "cc_1"), _step(db, "stack_1")
    _job(db, cc, "2026-01-10", "preprocess_1/cc_1", "D", T1)
    _job(db, cc, "2026-01-11", "preprocess_1/cc_1", "D", T0)
    lin = "preprocess_1/cc_1/filter_1/stack_1"
    new = _job(db, st, "2026-01-10", lin, "D", T0)   # CC newer → redo
    old = _job(db, st, "2026-01-11", lin, "D", T1)   # stack newer → keep
    propagate_stack_jobs_from_cc_done(db)
    assert _flag(db, new) == "T"
    assert _flag(db, old) == "D"


def test_fixed_ref_only_requeued_for_cc_inside_period(project):
    from msnoise.core.config import set_config_value
    from msnoise.s02_new_jobs import propagate_refstack_jobs_from_cc_done
    db = project
    set_config_value(db, "refstack", 1, "ref_begin", "2026-01-01")
    set_config_value(db, "refstack", 1, "ref_end", "2026-01-05")
    cc, rs = _step(db, "cc_1"), _step(db, "refstack_1")
    _job(db, cc, "2026-01-10", "preprocess_1/cc_1", "D", T1)   # outside REF period
    ref = _job(db, rs, "REF", "preprocess_1/cc_1/filter_1/refstack_1", "D", T0)
    propagate_refstack_jobs_from_cc_done(db)
    assert _flag(db, ref) == "D"
    _job(db, cc, "2026-01-03", "preprocess_1/cc_1", "D", T1)   # inside
    propagate_refstack_jobs_from_cc_done(db)
    assert _flag(db, ref) == "T"


def test_rolling_ref_never_requeued(project):
    from msnoise.core.config import set_config_value
    from msnoise.s02_new_jobs import propagate_refstack_jobs_from_cc_done
    db = project
    set_config_value(db, "refstack", 1, "ref_begin", "-5")
    set_config_value(db, "refstack", 1, "ref_end", "-1")
    cc, rs = _step(db, "cc_1"), _step(db, "refstack_1")
    _job(db, cc, "2026-01-03", "preprocess_1/cc_1", "D", T1)
    ref = _job(db, rs, "REF", "preprocess_1/cc_1/filter_1/refstack_1", "D", T0)
    propagate_refstack_jobs_from_cc_done(db)
    assert _flag(db, ref) == "D"


def test_update_job_lastmod_only_on_state_change(project):
    from msnoise.core.workflow import update_job
    db = project
    st = _step(db, "stack_1")
    j = _job(db, st, "2026-01-10", "preprocess_1/cc_1/filter_1/stack_1", "D", T0)
    update_job(db, "2026-01-10", PAIR, "stack_1", "T", step_id=st.step_id,
               lineage="preprocess_1/cc_1/filter_1/stack_1")   # not forced: stays D
    db.expire_all()
    r = db.query(Job).filter(Job.ref == j.ref).one()
    assert r.flag == "D" and r.lastmod.replace(tzinfo=None) == T0


def _rolling_setup(db, begin, end, stack_days, x):
    """Done stacks at T0 (day *x* recomputed at T2, backfill), Done mwcs
    rows at T1 between the two, a Done rolling REF."""
    from msnoise.core.config import set_config_value
    set_config_value(db, "refstack", 1, "ref_begin", begin)
    set_config_value(db, "refstack", 1, "ref_end", end)
    st, rs, mw = _step(db, "stack_1"), _step(db, "refstack_1"), _step(db, "mwcs_1")
    T2 = T1 + datetime.timedelta(hours=1)
    lin = "preprocess_1/cc_1/filter_1"
    _job(db, rs, "REF", lin + "/refstack_1", "D", T0)
    jobs = {}
    for d in stack_days:
        _job(db, st, d, lin + "/stack_1", "D", T2 if d == x else T0)
        jobs[d] = _job(db, mw, d, lin + "/stack_1/refstack_1/mwcs_1", "D",
                       T1 - datetime.timedelta(hours=12))
    return jobs


def _days(a, b):
    return [(datetime.date(2026, 1, 1) + datetime.timedelta(days=k)).isoformat()
            for k in range(a, b)]


def test_rolling_ref_backfill_requeues_later_rows(project):
    from msnoise.s02_new_jobs import propagate_mwcs_jobs_from_refstack_done
    db = project
    days = _days(0, 20)
    x = days[4]
    jobs = _rolling_setup(db, "-5", "-1", days, x)
    propagate_mwcs_jobs_from_refstack_done(db)
    flags = {d: _flag(db, j) for d, j in jobs.items()}
    # x itself, and the 5 rows after it (+1 day margin) are queued again
    assert [d for d in days if flags[d] == "T"] == days[4:11]
    assert all(flags[d] == "D" for d in days[:4] + days[11:])


def test_rolling_ref_rows_reach_across_gaps(project):
    from msnoise.s02_new_jobs import propagate_mwcs_jobs_from_refstack_done
    db = project
    days = _days(0, 5) + _days(10, 25)   # 5 days missing after day 4
    x = days[4]
    jobs = _rolling_setup(db, "-5", "-1", days, x)
    propagate_mwcs_jobs_from_refstack_done(db)
    queued = [d for d, j in jobs.items() if _flag(db, j) == "T"]
    # window offsets count rows: the next 6 stack days, across the gap
    assert queued == days[4:11]


def test_rolling_ref_span_reach_in_days(project):
    from msnoise.s02_new_jobs import propagate_mwcs_jobs_from_refstack_done
    db = project
    days = _days(0, 5) + _days(8, 25)
    x = days[4]                          # 2026-01-05
    jobs = _rolling_setup(db, "-5D", "-1D", days, x)
    propagate_mwcs_jobs_from_refstack_done(db)
    queued = [d for d, j in jobs.items() if _flag(db, j) == "T"]
    # time spans do not reach across gaps: calendar days up to x + 6
    assert queued == [x, "2026-01-09", "2026-01-10", "2026-01-11"]


def test_fixed_ref_backfill_requeues_only_its_day(project):
    from msnoise.s02_new_jobs import propagate_mwcs_jobs_from_refstack_done
    db = project
    days = _days(0, 10)
    jobs = _rolling_setup(db, "2026-01-01", "2026-01-03", days, days[4])
    propagate_mwcs_jobs_from_refstack_done(db)
    assert [d for d, j in jobs.items() if _flag(db, j) == "T"] == [days[4]]


def test_padded_days():
    import datetime as dt
    from msnoise.s04_stack_mov import _padded_days
    d = lambda k: dt.date(2020, 1, k)
    all_days, own = _padded_days(["2020-01-05", "2020-01-06", "2020-01-10"],
                                 [("3D", "1D"), ("1D", "1D")], False, "1D")
    assert list(own.astype(object)) == [d(5), d(6), d(10)]
    assert list(all_days.astype(object)) == [d(k) for k in range(2, 11)]
    # a 5-day step: up to the end of the step (grid from the epoch)
    all_days, own = _padded_days(["2020-01-04"], [("5D", "5D")], False, "1D")
    assert list(own.astype(object)) == [d(4)] and all_days[-1].astype(object) == d(8)
