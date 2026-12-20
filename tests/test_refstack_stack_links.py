"""A reference is used with the moving stacks linked to it, not with every stack."""
import datetime

from click.testing import CliRunner

from msnoise.scripts.msnoise import cli

YAML = """msnoise_project_version: 1
global_1: {startdate: '2020-01-01', enddate: '2020-01-10'}
preprocess_1: {after: global_1}
cc_1: {after: preprocess_1}
filter_1: {after: cc_1, freqmin: 1.0, freqmax: 2.0}
stack_1: {after: filter_1, mov_stack: "(('2D','1D'),)"}
stack_2: {after: filter_1, mov_stack: "(('5D','1D'),)"}
refstack_1: {after: [filter_1, stack_1], ref_begin: '-2D', ref_end: '-2D'}
refstack_2: {after: [filter_1, stack_2], ref_begin: '-5D', ref_end: '-5D'}
mwcs_1: {after: [refstack_1, refstack_2]}
"""


def _job(db, name, day, lineage):
    from msnoise.core.workflow import _get_or_create_lineage_id
    from msnoise.msnoise_table_def import Job, WorkflowStep
    st = db.query(WorkflowStep).filter_by(step_name=name).first()
    db.add(Job(day=day, pair="XX.A.00:XX.B.00", jobtype=name, flag="D",
               step_id=st.step_id, priority=0,
               lastmod=datetime.datetime(2020, 2, 1),
               lineage_id=_get_or_create_lineage_id(db, lineage)))
    db.commit()


def test_refstack_joins_only_linked_stacks(tmp_path, monkeypatch):
    from msnoise.core.db import connect
    from msnoise.core.workflow import resolve_lineage_ids
    from msnoise.msnoise_table_def import Job, WorkflowStep
    from msnoise.s02_new_jobs import propagate_mwcs_jobs_from_refstack_done
    monkeypatch.chdir(tmp_path)
    (tmp_path / "p.yaml").write_text(YAML)
    res = CliRunner().invoke(cli, ["db", "init", "--tech", "1", "-y", "--from-yaml",
                                   "p.yaml"], obj={})
    assert res.exit_code == 0, res.output
    db = connect()
    lin = "preprocess_1/cc_1/filter_1"
    for r in ("refstack_1", "refstack_2"):
        _job(db, r, "REF", f"{lin}/{r}")
    for s in ("stack_1", "stack_2"):
        for d in ("2020-01-05", "2020-01-06"):
            _job(db, s, d, f"{lin}/{s}")
    propagate_mwcs_jobs_from_refstack_done(db)
    mw = db.query(WorkflowStep).filter_by(step_name="mwcs_1").first()
    lids = {j.lineage_id for j in db.query(Job).filter(Job.step_id == mw.step_id)}
    got = {s.rsplit("/", 1)[0].split("filter_1/")[1]
           for s in resolve_lineage_ids(db, lids).values()}
    assert got == {"stack_1/refstack_1", "stack_2/refstack_2"}
    db.close()
