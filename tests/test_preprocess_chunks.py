"""preprocess --chunk-size (#640) + CC job propagation (red team 2026-12-10).

Each preprocess chunk of a day calls create_cc_jobs_from_preprocess for the
whole day and update_job(force=True) for every pair of every Done station:
pairs between earlier chunks are re-forced to T (Done CC jobs re-queued) and
the per-pair upsert runs N/chunk times per day.
"""
import time


def _setup(project, n):
    from msnoise.core import workflow as wf
    from msnoise.core.stations import update_station
    from msnoise.msnoise_table_def import Job, WorkflowStep
    step = project.query(WorkflowStep).filter_by(step_name="preprocess_1").first()
    lin = wf._get_or_create_lineage_id(project, "preprocess_1")
    project.query(Job).delete()
    for i in range(n):
        update_station(project, "XX", f"S{i:03d}", 5.0 + i * 1e-3, 50.0, 0.0,
                       coordinates="DEG", used=1)
        project.add(Job(day="2020-01-01", pair=f"XX.S{i:03d}.--", jobtype="preprocess_1",
                        flag="T", step_id=step.step_id, lineage_id=lin, priority=0))
    project.commit()


def test_chunked_preprocess_requeues_done_cc_jobs(project):
    from msnoise.core import workflow as wf
    from msnoise.msnoise_table_def import Job, WorkflowStep
    _setup(project, 12)
    cc_step = project.query(WorkflowStep).filter_by(step_name="cc_1").first()
    t_prop = []
    n_chunks = 0
    while True:
        b = wf.get_next_lineage_batch(project, "preprocess", group_by="day_lineage",
                                      chunk_size=4)
        if b is None:
            break
        n_chunks += 1
        wf.massive_update_job(project, b["jobs"], "D")
        t0 = time.time()
        wf.propagate_downstream(project, b)
        t_prop.append(time.time() - t0)
        if n_chunks == 3:
            todo = [p for (p,) in project.query(Job.pair).filter(
                Job.step_id == cc_step.step_id, Job.flag == "T").all()]
        # the CC worker runs the pairs available so far
        project.query(Job).filter(Job.step_id == cc_step.step_id).update(
            {"flag": "D"}, synchronize_session=False)
        project.commit()
    assert n_chunks == 3
    # after the last chunk only the new pairs (involving its stations) should
    # be To do; pairs between the first 8 stations were already Done
    old = [p for p in todo if all(int(s.split(".")[1][1:]) < 8 for s in p.split(":"))]
    assert not old, f"{len(old)} Done CC jobs re-queued by the last chunk (of {len(todo)} T)"
