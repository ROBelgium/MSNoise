"""Workers: a batch that raises marks its jobs Failed."""
import datetime

import pytest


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
    from msnoise.core import workflow as wf

    @wf.resilient_worker
    def setup_error():
        raise RuntimeError("no config")

    with pytest.raises(RuntimeError):
        setup_error()


def test_wct_dtt_error_marks_batch_failed(project, monkeypatch):
    from msnoise import s09_compute_wct_dtt as s09
    from msnoise.core.workflow import _get_or_create_lineage_id
    from msnoise.msnoise_table_def import Job, WorkflowStep
    db = project
    lid = _get_or_create_lineage_id(
        db, "preprocess_1/cc_1/filter_1/stack_1/refstack_1/wavelet_1/wavelet_dtt_1")
    step = db.query(WorkflowStep).filter_by(category="wavelet_dtt").first()
    now = datetime.datetime.now()
    for d in ("2020-01-01", "2020-01-02"):
        db.add(Job(day=d, pair="XX.AAA.--:XX.BBB.--", jobtype=step.step_name,
                   flag="T", step_id=step.step_id, priority=0, lastmod=now,
                   lineage_id=lid))
    db.commit()

    def boom(*a, **k):
        raise OSError("corrupt file")

    monkeypatch.setattr(s09, "xr_load_wct", boom)
    calls = []
    monkeypatch.setattr(s09, "xr_load_wct", lambda *a, **k: (calls.append(1), boom())[1])
    s09.main()
    assert calls, "the batch did not reach the WCT load"
    db.expire_all()
    flags = {f for (f,) in db.query(Job.flag).filter_by(step_id=step.step_id)}
    assert flags == {"F"}


def test_step_mains_are_resilient():
    """Every step worker ``main`` is wrapped by resilient_worker, helpers are not.

    s03 once had the decorator on ``_correlate``: a failing day stopped the CC
    worker, and every correlation call cleared the claimed-job list.
    """
    import importlib
    names = ["s02_preprocessing", "s03_compute_no_rotation", "s04_stack_mov",
             "s04_stack_refstack", "s05_compute_mwcs", "s06_compute_mwcs_dtt",
             "s07_compute_dvv", "s08_compute_wct", "s09_compute_wct_dtt",
             "s10_stretching", "s20_psd_compute", "s21_psd_compute_rms"]
    for name in names:
        mod = importlib.import_module(f"msnoise.{name}")
        assert hasattr(mod.main, "__wrapped__"), f"{name}.main is not resilient"
    s03 = importlib.import_module("msnoise.s03_compute_no_rotation")
    assert not hasattr(s03._correlate, "__wrapped__")
