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


# ── red-team round 2 (2026-12-13) ──────────────────────────────────────

def test_force_never_demotes_running_job(chk_project):
    from msnoise.core.workflow import update_job
    st = chk_project.query(WorkflowStep).filter_by(category="preprocess").first()
    j = Job(day="2020-01-01", pair="A.B.00", jobtype=st.step_name, step_id=st.step_id,
            flag="I", priority=0, lastmod=datetime.datetime(2020, 1, 1))
    chk_project.add(j)
    chk_project.commit()
    update_job(chk_project, "2020-01-01", "A.B.00", st.step_name, "T", step_id=st.step_id,
               lineage=None, force=True)
    chk_project.expire_all()
    row = chk_project.query(Job).one()
    assert row.flag == "I" and row.lastmod.replace(tzinfo=None) > datetime.datetime(2026, 1, 1)


def test_mov_stack_days_sub_daily():
    import pandas as pd
    from msnoise import s02_new_jobs as nj
    cases = {(("12h", "6h"),): 2, (("1D", "1D"),): 1, (("2D", "1D"),): 2,
             (("5D", "5D"),): 5, (("12h", "12h"),): 1, (("1D", "12h"),): 2}
    for ms, want in cases.items():
        nj_ms = [(pd.to_timedelta(w), pd.to_timedelta(s)) for w, s in ms]
        orig = nj._mov_stacks
        nj._mov_stacks = lambda session, step, v=nj_ms: v
        try:
            assert nj._mov_stack_days(None, None) == want, ms
        finally:
            nj._mov_stacks = orig


def test_int_config_not_truncated():
    from msnoise.core.config import cast_config_value
    assert cast_config_value("3", "int") == 3 and cast_config_value("1e2", "int") == 100
    with pytest.raises(ValueError):
        cast_config_value("3.7", "int")


def test_papers_refuses_bad_scheme_and_names(tmp_path):
    from msnoise.papers import MRP
    with pytest.raises(ValueError, match="only https"):
        MRP._download("file:///etc/passwd", tmp_path / "x")


def test_web_json_nonfinite_is_null():
    import json
    from msnoise.web.views import tojson_fig
    out = json.loads(tojson_fig({"data": [{"y": [1.0, float("inf"), float("nan")]}]}))
    assert out["data"][0]["y"] == [1.0, None, None]


def test_admin_token_non_ascii_is_403():
    from msnoise.msnoise_admin import get_app
    app = get_app()
    app.config.update(ACCESS_TOKEN="secret", TESTING=True)
    try:
        r = app.test_client().get("/?token=%C3%A9t%C3%A9")
        assert r.status_code == 403
    finally:
        app.config.pop("ACCESS_TOKEN")


def test_hourmap_across_leap_year():
    import numpy as np
    import pandas as pd
    from msnoise.plots.psd_rms import pivot_for_hourmap
    idx = pd.date_range("2020-12-30", "2021-01-03", freq="1h", inclusive="left")
    p = pivot_for_hourmap(pd.DataFrame({"b": np.arange(len(idx), dtype=float)}, index=idx))
    assert list(p.index) == [0.0, 1.0, 2.0, 3.0]


def test_bundle_import_refuses_unverified(tmp_path):
    from msnoise.core.project_io import import_project_archive
    for entry, msg in (({"url": "https://x/a.tar.zst"}, "no sha256"),
                       ({"url": "file:///etc/passwd", "sha256": "ab"}, "only https")):
        (tmp_path / "bp.yaml").write_text(
            __import__("yaml").safe_dump({"levels": {"stack": entry}}))
        with pytest.raises(ValueError, match=msg):
            import_project_archive(tmp_path / "bp.yaml", "stack", tmp_path / "p")


def test_wct_unit_peak():
    import numpy as np
    from msnoise.s08_compute_wct import _unit_peak
    assert np.allclose(_unit_peak(np.array([-4.0, -2.0])), [-1.0, -0.5])   # sign kept
    assert np.isnan(_unit_peak(np.zeros(3))).all()


def test_installer_refuses_existing_project(tmp_path, monkeypatch):
    from msnoise.s00_installer import main
    monkeypatch.chdir(tmp_path)
    (tmp_path / "db.ini").write_text("{}")
    assert main(tech=1) == 1 and (tmp_path / "db.ini").read_text() == "{}"


def test_scan_empty_stream():
    from obspy import Stream
    from msnoise.s01_scan_archive import update_availability
    assert update_availability(None, "/x", "f", Stream()) == 0


def test_admin_ipv6_host_and_redirect(chk_project):
    from msnoise.msnoise_admin import get_app
    app = get_app()
    app.config.update(TESTING=True, IPV6_LOOPBACK=True, CSRF_ENABLED=False)
    try:
        c = app.test_client()
        assert c.get("/", headers={"Host": "evil.example"}).status_code == 400
        assert c.get("/", headers={"Host": "[::1]:5000"}).status_code != 400
        step = chk_project.query(WorkflowStep).first().step_name
        r = c.post(f"/jobs/reset/{step}", headers={"Host": "[::1]:5000",
                                                    "Referer": "http://evil.example/x"})
        assert r.status_code == 302 and "evil" not in r.headers["Location"]
        r = c.post(f"/jobs/reset/{step}", headers={"Host": "[::1]:5000",
                                                    "Referer": "http://[::1]:5000/jobs?x=1"})
        assert r.headers["Location"].endswith("/jobs?x=1")
    finally:
        app.config.update(IPV6_LOOPBACK=False, CSRF_ENABLED=True)


def test_data_availability_wildcard_is_literal(chk_project):
    from msnoise.plots.data_availability import main
    main("HH(", show=False)        # regex metacharacters: no crash
    main("HH?", show=False)


def test_missing_param_uses_csv_default(chk_project, monkeypatch):
    """A parameter added after the project was created: default + warning."""
    from msnoise.core import config as cfgmod
    from msnoise.msnoise_table_def import Config
    chk_project.query(Config).filter_by(category="preprocess", set_number=1,
                                        name="rotate_to_zne").delete()
    chk_project.commit()
    cfgmod._WARNED_MISSING.clear()
    said = []

    class L:
        def warning(self, msg):
            said.append(msg)
    monkeypatch.setattr(cfgmod, "get_logger", lambda *a, **k: L())
    d = cfgmod.get_config_set_details(chk_project, "preprocess", 1, format="AttribDict")
    assert d.rotate_to_zne is False
    assert len(said) == 1 and "db upgrade" in said[0]
