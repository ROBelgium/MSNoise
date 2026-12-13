"""Regression tests for the second round of audit fixes (2026-12-13)."""
import datetime

import pytest
from click.testing import CliRunner

from msnoise.msnoise_table_def import Job, WorkflowStep


# ── db execute ──────────────────────────────────────────────────────────

def test_split_sql_quotes_and_comments():
    from msnoise.scripts.msnoise import split_sql
    assert split_sql("select 1; select ';' ;\n-- a;b\n select 'it''s;' ;  ") == [
        "select 1", "select ';'", "select 'it''s;'"]


def test_db_execute_colon_in_value(chk_project):
    from msnoise.scripts.msnoise import cli
    st = chk_project.query(WorkflowStep).filter_by(category="stack").first()
    chk_project.add(Job(day="2020-01-01", pair="A.B.00:A.C.00", jobtype=st.step_name,
                        step_id=st.step_id, flag="T", priority=0,
                        lastmod=datetime.datetime(2020, 1, 1)))
    chk_project.commit()
    r = CliRunner().invoke(cli, ["db", "execute",
                                 "UPDATE jobs SET lastmod='2021-02-03 10:00:00'; "
                                 "SELECT flag FROM jobs"], obj={})
    assert r.exit_code == 0, r.output
    chk_project.expire_all()
    assert chk_project.query(Job).one().lastmod.year == 2021


# ── workflow links / params ─────────────────────────────────────────────

def test_link_skipping_a_step_refused(chk_project):
    from msnoise.core.workflow import validate_workflow_link
    s = {st.category: st for st in chk_project.query(WorkflowStep)}
    with pytest.raises(ValueError, match="skips a step"):
        validate_workflow_link(chk_project, s["cc"].step_id, s["mwcs"].step_id)
    validate_workflow_link(chk_project, s["stack"].step_id, s["mwcs"].step_id)
    validate_workflow_link(chk_project, s["filter"].step_id, s["stack"].step_id)


def test_params_refuse_repeated_category():
    from obspy.core.util import AttribDict
    from msnoise.params import _build_msnoise_params

    class S:
        def __init__(self, n, c):
            self.step_name, self.category = n, c
    with pytest.raises(ValueError, match="both 'filter'"):
        _build_msnoise_params(AttribDict(), [S("filter_1", "filter"), S("filter_2", "filter")],
                              ["filter_1", "filter_2"], [AttribDict(), AttribDict()])


# ── jobs ────────────────────────────────────────────────────────────────

def test_bulk_upsert_counts_real_bumps(chk_project):
    from msnoise.core.workflow import bulk_upsert_jobs
    st = chk_project.query(WorkflowStep).filter_by(category="stack").first()
    js = [Job(day=f"2020-01-0{i}", pair="A.B.00:A.C.00", jobtype=st.step_name,
              step_id=st.step_id, flag=f, priority=0, lastmod=datetime.datetime(2020, 1, 1))
          for i, f in ((1, "D"), (2, "I"))]
    chk_project.add_all(js)
    chk_project.commit()
    _, bumped = bulk_upsert_jobs(chk_project, [], [j.ref for j in js],
                                 datetime.datetime.now(), bump_flag_filter="D")
    assert bumped == 1


def test_lineage_race_keeps_pending_work(chk_project, monkeypatch):
    """A lineage inserted meanwhile by another worker undoes only that insert."""
    from sqlalchemy.exc import IntegrityError
    from msnoise.core import workflow as wf
    from msnoise.msnoise_table_def import Lineage
    db = chk_project
    db.add(Lineage(lineage_str="keep/me"))
    db.flush()                                    # pending, not committed
    real_flush = db.flush
    calls = {"n": 0}

    def flaky_flush(*a, **k):
        if calls["n"] == 0:
            calls["n"] += 1
            raise IntegrityError("INSERT lineages", {}, Exception("UNIQUE"))
        return real_flush(*a, **k)
    monkeypatch.setattr(db, "flush", flaky_flush)
    wf._get_or_create_lineage_id(db, "other/one")
    monkeypatch.setattr(db, "flush", real_flush)
    assert db.query(Lineage).filter_by(lineage_str="keep/me").count() == 1


def test_claim_lost_batches_loop(monkeypatch):
    from msnoise.core import workflow as wf
    seq = iter([(None, "s"), (None, "s"), (["job"], "s")])
    monkeypatch.setattr(wf, "_claim_batch", lambda *a, **k: next(seq))
    monkeypatch.setattr(wf.time, "sleep", lambda s: None)
    assert wf.get_next_job_for_step(object(), "stack") == (["job"], "s")
