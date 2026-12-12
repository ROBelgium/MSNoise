"""Workers sharing a SQLite project never claim the same job twice.

SQLite ignores SELECT … FOR UPDATE: before the guarded claim, 6 workers
claimed 800 jobs up to 1000 times (two workers writing one stack file
corrupted it)."""
import datetime
import multiprocessing as mp
import os
import sys

import pytest


def _work(folder, q):
    os.chdir(folder)
    from msnoise.core.db import connect
    from msnoise.core.workflow import get_next_job_for_step
    db = connect()
    got = []
    while True:
        jobs, _ = get_next_job_for_step(db, "stack", group_by="pair")
        if not jobs:
            break
        got += [j.ref for j in jobs]
    q.put(got)


@pytest.mark.skipif(sys.platform != "linux", reason="fork start method")
def test_no_double_claim(tmp_path, monkeypatch):
    from conftest import _build_chk_project
    from msnoise.core.db import connect
    from msnoise.msnoise_table_def import Job, WorkflowStep
    monkeypatch.chdir(tmp_path)
    _build_chk_project(str(tmp_path))
    db = connect()
    st = db.query(WorkflowStep).filter(WorkflowStep.category == "stack").first()
    t = datetime.datetime(2020, 1, 1)
    db.add_all(Job(day=f"2020-01-{d + 1:02d}", pair=f"XX.A{p:02d}.--:XX.B.--",
                   jobtype=st.step_name, step_id=st.step_id, flag="T",
                   lastmod=t, priority=0) for p in range(40) for d in range(20))
    db.commit()
    db.close()
    ctx = mp.get_context("fork")
    q = ctx.Queue()
    ps = [ctx.Process(target=_work, args=(str(tmp_path), q)) for _ in range(6)]
    for p in ps:
        p.start()
    refs = [r for _ in ps for r in q.get(timeout=120)]
    for p in ps:
        p.join()
    assert len(refs) == len(set(refs)) == 800
