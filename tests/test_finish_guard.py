"""A job set back to To do while it runs keeps T when its batch finishes."""
import datetime


def test_requeued_while_running_stays_todo(project):
    from msnoise.core.workflow import get_next_job_for_step, massive_update_job
    from msnoise.msnoise_table_def import Job, WorkflowStep
    st = project.query(WorkflowStep).filter(WorkflowStep.category == "stack").first()
    t = datetime.datetime(2020, 1, 1)
    project.add_all(Job(day=f"2020-01-0{d}", pair="XX.A.--:XX.B.--", jobtype=st.step_name,
                        step_id=st.step_id, flag="T", lastmod=t, priority=0) for d in (1, 2))
    project.commit()
    jobs, _ = get_next_job_for_step(project, "stack", group_by="pair")
    assert len(jobs) == 2
    jobs[0].flag = "T"            # new upstream data while the worker runs
    project.commit()
    massive_update_job(project, jobs, "D")
    flags = sorted(f for (f,) in project.query(Job.flag).filter(Job.step_id == st.step_id))
    assert flags == ["D", "T"]
