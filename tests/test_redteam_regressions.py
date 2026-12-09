"""Regressions found by the red-team review (2026-12-05)."""
import pytest


@pytest.fixture
def project(tmp_path, monkeypatch):
    from msnoise.core.db import create_database_inifile, connect
    from msnoise.core.config import create_config_set
    from msnoise.core.workflow import (create_workflow_steps_from_config_sets,
                                       create_workflow_links_from_steps)
    from msnoise.msnoise_table_def import declare_tables

    monkeypatch.chdir(tmp_path)
    create_database_inifile(tech=1, hostname="rt.sqlite", database="",
                            username="", password="", prefix="")
    db = connect()
    declare_tables().Base.metadata.create_all(db.get_bind())
    for cat in ["global", "preprocess", "cc", "filter", "stack", "refstack",
                "mwcs", "mwcs_dtt", "mwcs_dtt_dvv"]:
        create_config_set(db, cat)
    create_workflow_steps_from_config_sets(db)
    create_workflow_links_from_steps(db)
    yield db
    db.close()


def _links(db):
    from msnoise.msnoise_table_def import WorkflowLink, WorkflowStep
    name = {s.step_id: s.step_name for s in db.query(WorkflowStep).all()}
    return {(name[l.from_step_id], name[l.to_step_id])
            for l in db.query(WorkflowLink).all()}


def test_is_yes_accepts_parsed_bools():
    from msnoise.core.io import _is_yes
    assert _is_yes(True) and _is_yes("Y") and _is_yes("y") and _is_yes("True")
    assert not _is_yes(False) and not _is_yes("N") and not _is_yes(None)


def test_copy_config_set(project):
    from msnoise.core.config import copy_config_set, create_config_set
    from msnoise.msnoise_table_def import Config
    create_config_set(project, "filter")  # filter_2 exists already: copy to 3
    n = copy_config_set(project, "filter", 1)
    assert n == 3
    src = project.query(Config).filter_by(category="filter", set_number=1).count()
    dst = project.query(Config).filter_by(category="filter", set_number=3).count()
    assert src == dst > 0


def test_wiring_does_not_restore_removed_links(project):
    from msnoise.core.config import create_config_set
    from msnoise.core.workflow import wire_new_config_sets
    from msnoise.msnoise_table_def import WorkflowLink, WorkflowStep
    ids = {s.step_name: s.step_id for s in project.query(WorkflowStep).all()}
    project.query(WorkflowLink).filter_by(from_step_id=ids["mwcs_1"],
                                          to_step_id=ids["mwcs_dtt_1"]).delete()
    project.commit()
    create_config_set(project, "filter")
    n_steps, n_links = wire_new_config_sets(project)
    assert n_steps == 1 and n_links > 0
    links = _links(project)
    assert ("mwcs_1", "mwcs_dtt_1") not in links
    assert ("cc_1", "filter_2") in links and ("filter_2", "stack_1") in links
    # nothing new: no-op
    assert wire_new_config_sets(project) == (0, 0)


def test_cascade_delete_removes_downstream_jobs(project):
    from msnoise.core.config import create_config_set, delete_config_set
    from msnoise.core.workflow import (wire_new_config_sets,
                                       _get_or_create_lineage_id)
    from msnoise.msnoise_table_def import Job, WorkflowStep
    create_config_set(project, "filter")
    wire_new_config_sets(project)
    stack = project.query(WorkflowStep).filter_by(step_name="stack_1").one()
    for f in ("filter_1", "filter_2"):
        lid = _get_or_create_lineage_id(
            project, f"preprocess_1/cc_1/{f}/stack_1")
        project.add(Job(day="2020-01-01", pair="A:B", jobtype="stack_1",
                        step_id=stack.step_id, priority=0, flag="D",
                        lineage_id=lid))
    project.commit()
    delete_config_set(project, "filter", 2, cascade=True)
    left = project.query(Job).filter_by(step_id=stack.step_id).all()
    assert len(left) == 1


def test_drop_rows_without_rolling_ref():
    """The first windows of a series have no rolling reference: dropped, not NaN."""
    import numpy as np
    import pandas as pd
    import xarray as xr
    from msnoise.core.workflow import compute_rolling_ref, drop_rows_without_ref
    t = pd.date_range("2020-01-01", periods=6, freq="D")
    data = xr.DataArray(np.random.rand(6, 11), dims=("times", "taxis"),
                        coords={"times": t})
    ref = compute_rolling_ref(data, -5, -2)
    d2, r2 = drop_rows_without_ref(data, ref)
    assert d2.sizes["times"] == 4 and r2.shape[0] == 4
    assert np.isfinite(r2).all()


def test_resilient_worker_marks_crashed_batch_failed(project):
    """A batch that raises is marked F (not left I) and the worker goes on."""
    import datetime
    from msnoise.core import workflow as wf
    from msnoise.msnoise_table_def import Job, WorkflowStep
    db = project
    step = db.query(WorkflowStep).filter_by(category="mwcs").first()
    now = datetime.datetime.now()
    for d in ("2020-01-01", "2020-01-02"):
        db.add(Job(day=d, pair="A.B.00:A.C.00", jobtype=step.step_name, flag="T",
                   step_id=step.step_id, priority=0, lastmod=now))
    db.commit()
    calls = []

    @wf.resilient_worker
    def fake_main():
        while True:
            j = db.query(Job).filter_by(step_id=step.step_id, flag="T").first()
            if j is None:
                return "done"
            j.flag = "I"
            db.commit()
            wf._CLAIMED_REFS.add(j.ref)
            calls.append(j.day)
            if len(calls) == 1:
                raise ValueError("boom")
            wf.massive_update_job(db, [j], "D")

    assert fake_main() == "done"
    db.expire_all()
    flags = sorted(f for (f,) in db.query(Job.flag).filter_by(step_id=step.step_id))
    assert flags == ["D", "F"]


def test_resilient_worker_reraises_outside_batch():
    import pytest
    from msnoise.core import workflow as wf

    @wf.resilient_worker
    def setup_error():
        raise RuntimeError("no config")

    with pytest.raises(RuntimeError):
        setup_error()



def test_bad_stored_value_raises(project):
    import pytest
    from msnoise.core.config import get_config_set_details
    from msnoise.msnoise_table_def import Config
    row = project.query(Config).filter_by(category="cc", name="maxlag").first()
    row.value = "abc"                       # edited in the database
    project.commit()
    with pytest.raises(ValueError, match="cc_1.maxlag"):
        get_config_set_details(project, "cc", 1, format="AttribDict")


def test_single_pair_mov_stack_span(project):
    from msnoise.msnoise_table_def import Config, WorkflowStep
    from msnoise.s02_new_jobs import _mov_stack_days
    row = project.query(Config).filter_by(category="stack", name="mov_stack").first()
    row.value = "('10D','1D')"              # a single pair (accepted by config set)
    project.commit()
    step = project.query(WorkflowStep).filter_by(step_name="stack_1").one()
    assert _mov_stack_days(project, step) == 10   # was 1
