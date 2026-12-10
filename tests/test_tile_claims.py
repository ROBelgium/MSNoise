"""Tile claims: SQL variable limit, flag re-check (red team 2026-12-10)."""


def _stack_jobs(project, n_sta, days, B):
    from msnoise.core import workflow as wf
    from msnoise.core.config import update_config
    from msnoise.msnoise_table_def import Job, WorkflowStep
    update_config(project, "output_layout", "tile", category="cc", set_number=1)
    update_config(project, "tile_blocks", str(B), category="cc", set_number=1)
    wf._TILE_LAYOUT_CACHE.clear()
    step = project.query(WorkflowStep).filter_by(step_name="stack_1").first()
    lin = wf._get_or_create_lineage_id(project, "preprocess_1/cc_1/filter_1/stack_1")
    stas = [f"XX.S{i:02d}.--" for i in range(n_sta)]
    pairs = [f"{a}:{b}" for k, a in enumerate(stas) for b in stas[k + 1:]]
    project.query(Job).delete()
    project.bulk_insert_mappings(Job, [
        dict(day=d, pair=p, jobtype="stack_1", flag="T", step_id=step.step_id,
             lineage_id=lin, priority=0) for p in pairs for d in days])
    project.commit()
    return pairs


def test_stack_tile_claim_too_many_sql_variables(project):
    """28 pairs x 1200 days in one tile = 33600 jobs (more than SQLite binds
    in one IN): the claim is capped, in pair/day order, and does not fail."""
    import datetime
    from msnoise.core import workflow as wf
    d0 = datetime.date(2020, 1, 1)
    days = [str(d0 + datetime.timedelta(i)) for i in range(1200)]
    _stack_jobs(project, 8, days, 1)
    jobs, _ = wf.get_next_job_for_step(project, step_category="stack",
                                       group_by="pair_lineage")
    assert len(jobs) == wf._MAX_BATCH_REFS
    assert [(j.pair, j.day) for j in jobs] == sorted((j.pair, j.day) for j in jobs)


def test_cc_tile_claim_does_not_recheck_flag(project, monkeypatch):
    """Between listing the tile's refs and locking them, another worker
    claims/finishes them; the claim takes them again (flag not re-checked
    under FOR UPDATE: it must not take them again (Done stays Done)."""
    from msnoise.core import workflow as wf, io
    from msnoise.core.config import update_config
    from msnoise.core.db import connect
    from msnoise.msnoise_table_def import Job, WorkflowStep
    update_config(project, "output_layout", "tile", category="cc", set_number=1)
    update_config(project, "tile_blocks", "1", category="cc", set_number=1)
    step = project.query(WorkflowStep).filter_by(step_name="cc_1").first()
    lin = wf._get_or_create_lineage_id(project, "preprocess_1/cc_1")
    project.query(Job).delete()
    for p in ["XX.A.--:XX.B.--", "XX.A.--:XX.C.--"]:
        project.add(Job(day="2020-01-01", pair=p, jobtype="cc_1", flag="T",
                        step_id=step.step_id, lineage_id=lin, priority=0))
    project.commit()
    real = io.pair_tile
    state = {"done": False, "n": 0}

    def racing_pair_tile(pair, blocks):
        state["n"] += 1
        if state["n"] == 2:   # after the refs listing: the other worker wins
            state["done"] = True
            s = connect()
            s.query(Job).update({"flag": "D"}, synchronize_session=False)
            s.commit()
            s.close()
        return real(pair, blocks)
    monkeypatch.setattr(io, "pair_tile", racing_pair_tile)
    jobs, _ = wf.get_next_job_for_step(project, step_category="cc",
                                       group_by="day_lineage")
    project.expire_all()
    flags = sorted(f for (f,) in project.query(Job.flag).all())
    assert jobs == [] and flags == ["D", "D"], (len(jobs), flags)
