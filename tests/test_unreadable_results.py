"""MSNoiseResult: an unreadable output file is skipped with a warning and the
jobs that wrote it are flagged Failed."""
import datetime
import logging


def test_unreadable_ccf_flags_job_failed(project, caplog):
    from msnoise.core.workflow import _get_or_create_lineage_id
    from msnoise.msnoise_table_def import Job, WorkflowStep
    from msnoise.results import MSNoiseResult
    db = project
    lineage = ["preprocess_1", "cc_1", "filter_1", "stack_1"]
    step = db.query(WorkflowStep).filter_by(step_name="stack_1").one()
    now = datetime.datetime.now()
    for pair in ("XX.AAA.--:XX.BBB.--", "XX.AAA.--:XX.AAA.--"):
        db.add(Job(day="2020-01-01", pair=pair, jobtype="stack_1", flag="D",
                   step_id=step.step_id, priority=0, lastmod=now,
                   lineage_id=_get_or_create_lineage_id(db, "/".join(lineage))))
    db.commit()

    r = MSNoiseResult(db, lineage)
    d = r.output_folder
    import os
    nc_dir = os.path.join(d, *lineage, "_output", "1D_1D", "ZZ")
    os.makedirs(nc_dir)
    with open(os.path.join(nc_dir, "XX.AAA.--_XX.BBB.--.nc"), "w") as f:
        f.write("not a netcdf file")

    with caplog.at_level(logging.WARNING, logger="msnoise.results"):
        assert r.get_ccf() == {}
    assert "Skipped unreadable" in caplog.text and "1 job(s)" in caplog.text
    flags = dict(db.query(Job.pair, Job.flag))
    assert flags == {"XX.AAA.--:XX.BBB.--": "F", "XX.AAA.--:XX.AAA.--": "D"}
