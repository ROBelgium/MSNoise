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
