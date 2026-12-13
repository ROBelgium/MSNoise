"""A running job is never set back to To do (a second worker would start it);
it is marked dirty and goes back to To do when it finishes."""
import datetime

from msnoise.msnoise_table_def import Job, WorkflowStep

T0 = datetime.datetime(2026, 1, 1)


def _step(db, cat):
    return db.query(WorkflowStep).filter_by(category=cat).first()


def _flag(db, ref):
    db.expire_all()
    return db.query(Job.flag).filter(Job.ref == ref).scalar()


def _claim_one(db):
    from msnoise.core.workflow import get_next_job_for_step
    st = _step(db, "stack")
    db.add(Job(day="2026-01-01", pair="XX.A.00:XX.B.00", jobtype=st.step_name,
               step_id=st.step_id, flag="T", lastmod=T0, priority=0))
    db.commit()
    jobs, _ = get_next_job_for_step(db, "stack", group_by="pair")
    assert len(jobs) == 1 and _flag(db, jobs[0].ref) == "I"
    return jobs


def test_done_when_not_dirty(project):
    from msnoise.core.workflow import massive_update_job
    jobs = _claim_one(project)
    massive_update_job(project, jobs, "D")
    assert _flag(project, jobs[0].ref) == "D"


def test_dirty_back_to_todo(project):
    from msnoise.core.workflow import mark_dirty, massive_update_job
    jobs = _claim_one(project)
    assert mark_dirty(project, [Job.ref == jobs[0].ref]) == 1
    project.commit()
    assert _flag(project, jobs[0].ref) == "I"      # not started twice
    massive_update_job(project, jobs, "D")
    assert _flag(project, jobs[0].ref) == "T"


def test_dvv_requeue_skips_running(project):
    from msnoise.core.workflow import _get_or_create_lineage_id
    from msnoise.s02_new_jobs import propagate_dvv_jobs_from_dtt_done
    dtt = _step(project, "mwcs_dtt")
    dvv = (project.query(WorkflowStep).filter_by(category="mwcs_dtt_dvv").first()
           or _step(project, "dvv"))
    if dtt is None or dvv is None:
        import pytest
        pytest.skip("no mwcs_dtt -> dvv steps in the default project")
    lin = f"x/{dtt.step_name}"
    lid = _get_or_create_lineage_id(project, f"{lin}/{dvv.step_name}")
    j = Job(day="DVV", pair="ALL", jobtype=dvv.step_name, step_id=dvv.step_id,
            flag="I", lastmod=T0, priority=0, lineage_id=lid)
    project.add(j)
    project.commit()
    propagate_dvv_jobs_from_dtt_done(project, dtt.category, lineages=[lin])
    project.expire_all()
    row = project.query(Job).filter(Job.ref == j.ref).one()
    assert row.flag == "I"
    assert row.lastmod.replace(tzinfo=None) > datetime.datetime(2026, 6, 1)
