"""WCT dt/t: an unexpected error in a batch marks its jobs Failed, not Done."""
import datetime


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
