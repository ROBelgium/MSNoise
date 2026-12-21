"""reset -d on one branch keeps the jobs and results of the other branches
that share a downstream step (refstack_2 and refstack_3 both feed mwcs_1)."""
import datetime
import os

from click.testing import CliRunner

from msnoise.scripts.msnoise import cli

YAML = """msnoise_project_version: 1
global_1: {startdate: '2020-01-01', enddate: '2020-01-10', output_folder: OUT}
preprocess_1: {after: global_1}
cc_1: {after: preprocess_1}
filter_1: {after: cc_1, freqmin: 1.0, freqmax: 2.0}
stack_1: {after: filter_1, mov_stack: "(('2D','1D'),)"}
refstack_1: {after: [filter_1, stack_1]}
refstack_2: {after: [filter_1, stack_1], ref_begin: '2020-01-05', ref_end: '2020-01-08'}
mwcs_1: {after: [refstack_1, refstack_2]}
mwcs_dtt_1: {after: mwcs_1}
"""
LIN = "preprocess_1/cc_1/filter_1"


def _job(db, name, day, lineage):
    from msnoise.core.workflow import _get_or_create_lineage_id
    from msnoise.msnoise_table_def import Job, WorkflowStep
    st = db.query(WorkflowStep).filter_by(step_name=name).first()
    db.add(Job(day=day, pair="XX.A.00:XX.B.00", jobtype=name, flag="D",
               step_id=st.step_id, priority=0,
               lastmod=datetime.datetime(2020, 2, 1),
               lineage_id=_get_or_create_lineage_id(db, lineage)))
    db.commit()


def _project(tmp_path, monkeypatch):
    from msnoise.core.db import connect
    monkeypatch.chdir(tmp_path)
    (tmp_path / "p.yaml").write_text(YAML)
    res = CliRunner().invoke(cli, ["db", "init", "--tech", "1", "-y", "--from-yaml",
                                   "p.yaml"], obj={})
    assert res.exit_code == 0, res.output
    db = connect()
    for r in ("refstack_1", "refstack_2"):
        _job(db, r, "REF", f"{LIN}/{r}")
        for d in ("2020-01-05", "2020-01-06"):
            _job(db, "mwcs_1", d, f"{LIN}/stack_1/{r}/mwcs_1")
            _job(db, "mwcs_dtt_1", d, f"{LIN}/stack_1/{r}/mwcs_1/mwcs_dtt_1")
            os.makedirs(tmp_path / "OUT" / LIN / "stack_1" / r / "mwcs_1" / "_output", exist_ok=True)
    return db


def _flags(db):
    from msnoise.core.workflow import resolve_lineage_ids
    from msnoise.msnoise_table_def import Job
    db.expire_all()
    jobs = db.query(Job).all()
    names = resolve_lineage_ids(db, {j.lineage_id for j in jobs})
    return {(j.jobtype, "refstack_2" in names[j.lineage_id], j.day): j.flag for j in jobs}


def test_reset_downstream_keeps_other_branch(tmp_path, monkeypatch):
    from msnoise.core.workflow import reset_jobs
    db = _project(tmp_path, monkeypatch)
    reset_jobs(db, "refstack_2", alljobs=True, downstream=True)
    for (step, branch2, _), flag in _flags(db).items():
        if step == "refstack_1":
            assert flag == "D"
        elif step == "refstack_2":
            assert flag == "T"
        else:                                   # mwcs_1, mwcs_dtt_1 (shared steps)
            assert flag == ("T" if branch2 else "D"), (step, branch2, flag)
    # a category resets every branch, as before
    reset_jobs(db, "refstack", alljobs=True, downstream=True)
    assert set(_flags(db).values()) == {"T"}
    db.close()


def test_reset_clear_and_stale_count_per_branch(tmp_path, monkeypatch):
    from msnoise.core.actions import outdated_after_change, step_output_dirs
    db = _project(tmp_path, monkeypatch)
    n, _, cmd = outdated_after_change(db, "refstack", 2)
    assert n == 1 + 2 + 2 and cmd == "msnoise reset refstack_2 -a -d"   # not refstack_1's
    root = str(tmp_path / "OUT")
    allm = step_output_dirs(root, ["mwcs_1"])
    only2 = step_output_dirs(root, ["mwcs_1"], through=["refstack_2"])
    assert len(allm) == 2 and len(only2) == 1 and "refstack_2" in only2[0]
    db.close()
    res = CliRunner().invoke(cli, ["reset", "refstack_2", "-a", "-d", "--clear", "-y"], obj={})
    assert res.exit_code == 0, res.output
    assert (tmp_path / "OUT" / LIN / "stack_1" / "refstack_1" / "mwcs_1" / "_output").is_dir()
    assert not (tmp_path / "OUT" / LIN / "stack_1" / "refstack_2" / "mwcs_1" / "_output").exists()


def test_reset_global_seed_resets_everything(tmp_path, monkeypatch):
    """global_N is in no lineage string: no branch restriction for it."""
    from msnoise.core.workflow import reset_jobs
    db = _project(tmp_path, monkeypatch)
    reset_jobs(db, "global_1", alljobs=True, downstream=True)
    assert set(_flags(db).values()) == {"T"}
    db.close()
    res = CliRunner().invoke(cli, ["reset", "global_1", "-a", "-d", "--clear", "-y"], obj={})
    assert res.exit_code == 0, res.output
    for r in ("refstack_1", "refstack_2"):
        assert not (tmp_path / "OUT" / LIN / "stack_1" / r / "mwcs_1" / "_output").exists()


def test_stale_count_all_branches_for_add_band(tmp_path, monkeypatch):
    """add-band recomputes the CC step, hence every band: count them all."""
    from msnoise.core.actions import outdated_after_change
    db = _project(tmp_path, monkeypatch)
    _job(db, "mwcs_1", "2020-01-07", "preprocess_1/cc_1/filter_9/stack_1/refstack_1/mwcs_1")
    assert outdated_after_change(db, "filter", 1, all_branches=True)[0] == 11
    assert outdated_after_change(db, "filter", 1)[0] == 10
    db.close()
