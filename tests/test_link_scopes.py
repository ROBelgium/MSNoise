"""Lineage-scoped workflow links (workflow_link_scopes)."""
import pytest


def _lineages(db, step):
    from msnoise.core.workflow import get_lineages_to_step_id
    from msnoise.msnoise_table_def import WorkflowStep
    s = db.query(WorkflowStep).filter_by(step_name=step).one()
    return sorted("/".join(x.step_name for x in p if x.category != "global")
                  for p in get_lineages_to_step_id(db, s.step_id))


def _new(db, category, like=None, **values):
    from msnoise.core.config import create_config_set, set_config_value
    from msnoise.core.workflow import add_step_like
    n = create_config_set(db, category)
    for k, v in values.items():
        set_config_value(db, category, n, k, v)
    add_step_like(db, category, n, like=like)
    return f"{category}_{n}"


@pytest.fixture
def two_stacks(project):
    """filter_1 → stack_1 ('1D') + stack_2 ('5D'), refstack_1, mwcs_1,
    mwcs_dtt_1 + mwcs_dtt_2."""
    _new(project, "stack", mov_stack="(('5D','1D'),)")
    _new(project, "mwcs_dtt")
    return project


def test_default_links_make_every_combination(two_stacks):
    assert len(_lineages(two_stacks, "mwcs_dtt_1")) == 2
    assert len(_lineages(two_stacks, "mwcs_dtt_2")) == 2
    assert len(_lineages(two_stacks, "mwcs_dtt_dvv_1")) == 4


def test_scope_one_dtt_per_stack(two_stacks):
    from msnoise.core.workflow import set_link_scope
    set_link_scope(two_stacks, "mwcs_1", "mwcs_dtt_1", ["stack_1"])
    set_link_scope(two_stacks, "mwcs_1", "mwcs_dtt_2", ["stack_2"])
    assert _lineages(two_stacks, "mwcs_dtt_1") == [
        "preprocess_1/cc_1/filter_1/stack_1/refstack_1/mwcs_1/mwcs_dtt_1"]
    assert _lineages(two_stacks, "mwcs_dtt_2") == [
        "preprocess_1/cc_1/filter_1/stack_2/refstack_1/mwcs_1/mwcs_dtt_2"]
    # mwcs_1 itself (and stretching) still run on both stacks
    assert len(_lineages(two_stacks, "mwcs_1")) == 2
    assert len(_lineages(two_stacks, "stretching_1")) == 2
    assert len(_lineages(two_stacks, "mwcs_dtt_dvv_1")) == 2


def test_scope_with_several_steps_is_or(two_stacks):
    from msnoise.core.workflow import set_link_scope
    _new(two_stacks, "stack", mov_stack="(('10D','1D'),)")      # stack_3
    set_link_scope(two_stacks, "mwcs_1", "mwcs_dtt_2", ["stack_1", "stack_3"])
    assert [l.split("/")[3] for l in _lineages(two_stacks, "mwcs_dtt_2")] == [
        "stack_1", "stack_3"]


def test_clearing_a_scope(two_stacks):
    from msnoise.core.workflow import set_link_scope
    set_link_scope(two_stacks, "mwcs_1", "mwcs_dtt_1", ["stack_1"])
    set_link_scope(two_stacks, "mwcs_1", "mwcs_dtt_1", [])
    assert len(_lineages(two_stacks, "mwcs_dtt_1")) == 2


def test_scope_must_be_upstream(two_stacks):
    from msnoise.core.workflow import set_link_scope
    with pytest.raises(ValueError):
        set_link_scope(two_stacks, "mwcs_1", "mwcs_dtt_1", ["stretching_1"])
    with pytest.raises(ValueError):
        set_link_scope(two_stacks, "mwcs_1", "mwcs_dtt_1", ["nope_9"])
    with pytest.raises(ValueError):
        set_link_scope(two_stacks, "stack_1", "mwcs_dtt_1", ["stack_1"])  # no link


def test_shared_stack_and_reference_band_specific_dvv(project):
    """Two filters share stack_1/refstack_1 (no duplicated sets) but each band
    gets its own MWCS (band) and dt/t (lag window)."""
    from msnoise.core.workflow import set_link_scope
    _new(project, "filter", freqmin="1.0", freqmax="2.0")          # filter_2, like filter_1
    _new(project, "mwcs", freqmin="1.0", freqmax="2.0")            # mwcs_2, like mwcs_1
    set_link_scope(project, "refstack_1", "mwcs_1", ["filter_1"])
    set_link_scope(project, "refstack_1", "mwcs_2", ["filter_2"])
    m1, m2 = _lineages(project, "mwcs_1"), _lineages(project, "mwcs_2")
    assert m1 and all("/filter_1/" in l for l in m1)
    assert m2 and all("/filter_2/" in l for l in m2)
    # stack and reference are computed for both bands with one config set each
    assert {l.split("/")[2] for l in _lineages(project, "stack_1")} == {"filter_1", "filter_2"}
    # mwcs_dtt_1 follows both mwcs sets: one lineage per band
    assert len(_lineages(project, "mwcs_dtt_1")) == 2
    from msnoise.core.checks import check_project
    assert not [i for i in check_project(project) if i.code == "mwcs.band"]


def test_bulk_upsert_refuses_excluded_lineages(two_stacks):
    import datetime
    from msnoise.core.workflow import (set_link_scope, bulk_upsert_jobs,
                                       _get_or_create_lineage_id)
    from msnoise.msnoise_table_def import Job, WorkflowStep
    set_link_scope(two_stacks, "mwcs_1", "mwcs_dtt_1", ["stack_1"])
    st = two_stacks.query(WorkflowStep).filter_by(step_name="mwcs_dtt_1").one()
    ok = _get_or_create_lineage_id(
        two_stacks, "preprocess_1/cc_1/filter_1/stack_1/refstack_1/mwcs_1/mwcs_dtt_1")
    bad = _get_or_create_lineage_id(
        two_stacks, "preprocess_1/cc_1/filter_1/stack_2/refstack_1/mwcs_1/mwcs_dtt_1")
    two_stacks.commit()
    now = datetime.datetime.now(datetime.timezone.utc)
    rows = [dict(day="2020-01-01", pair="A:B", jobtype="mwcs_dtt_1", step_id=st.step_id,
                 priority=0, flag="T", lastmod=now, lineage_id=lid) for lid in (ok, bad)]
    bulk_upsert_jobs(two_stacks, rows, [], now)
    two_stacks.commit()
    assert {j.lineage_id for j in two_stacks.query(Job).filter_by(step_id=st.step_id)} == {ok}


def test_prune_and_check_on_existing_jobs(two_stacks):
    import datetime
    from msnoise.core.workflow import set_link_scope, _get_or_create_lineage_id
    from msnoise.core.checks import check_project
    from msnoise.msnoise_table_def import Job, WorkflowStep
    st = two_stacks.query(WorkflowStep).filter_by(step_name="mwcs_dtt_1").one()
    for stk in ("stack_1", "stack_2"):
        lid = _get_or_create_lineage_id(
            two_stacks, f"preprocess_1/cc_1/filter_1/{stk}/refstack_1/mwcs_1/mwcs_dtt_1")
        two_stacks.add(Job(day="2020-01-01", pair="A:B", jobtype="mwcs_dtt_1",
                           step_id=st.step_id, priority=0, flag="D", lineage_id=lid,
                           lastmod=datetime.datetime.now()))
    two_stacks.commit()
    n = set_link_scope(two_stacks, "mwcs_1", "mwcs_dtt_1", ["stack_1"])
    assert n == 1
    assert two_stacks.query(Job).filter_by(step_id=st.step_id).count() == 1
    codes = {i.code for i in check_project(two_stacks)}
    assert "workflow.scope_jobs" not in codes


def test_unreachable_step_is_reported(two_stacks):
    from msnoise.core.workflow import set_link_scope
    from msnoise.core.checks import check_project
    set_link_scope(two_stacks, "mwcs_1", "mwcs_dtt_2", ["stack_2"])
    set_link_scope(two_stacks, "stack_2", "refstack_1", ["filter_1"])  # fine
    # make mwcs_dtt_2 unreachable: limit stack_2 → refstack_1 to a step not in its path
    from msnoise.msnoise_table_def import WorkflowLink, WorkflowStep, WorkflowLinkScope
    ids = {s.step_name: s.step_id for s in two_stacks.query(WorkflowStep)}
    link = two_stacks.query(WorkflowLink).filter_by(from_step_id=ids["stack_2"],
                                                    to_step_id=ids["refstack_1"]).one()
    two_stacks.query(WorkflowLinkScope).filter_by(link_id=link.link_id).delete()
    two_stacks.add(WorkflowLinkScope(link_id=link.link_id, step_id=ids["stack_1"]))
    two_stacks.commit()
    codes = {i.code for i in check_project(two_stacks)}
    assert {"workflow.scope", "workflow.scope_unreachable"} <= codes


def test_scopes_follow_copies_and_deletes(two_stacks):
    from msnoise.core.workflow import set_link_scope, get_link_scopes
    from msnoise.core.actions import add_frequency_band
    from msnoise.core.config import delete_config_set
    from msnoise.msnoise_table_def import WorkflowLinkScope
    set_link_scope(two_stacks, "mwcs_1", "mwcs_dtt_1", ["stack_1"])
    set_link_scope(two_stacks, "mwcs_1", "mwcs_dtt_2", ["stack_2"])
    names = add_frequency_band(two_stacks, 1.0, 2.0)
    sc = get_link_scopes(two_stacks)
    m, s1, s2 = names["mwcs_1"], names["stack_1"], names["stack_2"]
    assert sc[(m, names["mwcs_dtt_1"])] == {s1}
    assert sc[(m, names["mwcs_dtt_2"])] == {s2}
    # a variant of mwcs_dtt_1 keeps the scope of its model
    v = _new(two_stacks, "mwcs_dtt", like="mwcs_dtt_1")
    assert get_link_scopes(two_stacks)[("mwcs_1", v)] == {"stack_1"}
    n_before = two_stacks.query(WorkflowLinkScope).count()
    delete_config_set(two_stacks, "stack", 2, cascade=True)
    assert two_stacks.query(WorkflowLinkScope).count() < n_before
    assert all("stack_2" not in v for v in get_link_scopes(two_stacks).values())


def test_yaml_roundtrip_keeps_scopes(two_stacks, tmp_path):
    import yaml
    from msnoise.core.workflow import set_link_scope
    from msnoise.core.config import export_project_to_yaml
    set_link_scope(two_stacks, "mwcs_1", "mwcs_dtt_1", ["stack_1"])
    set_link_scope(two_stacks, "mwcs_1", "mwcs_dtt_2", ["stack_1", "stack_2"])
    p = tmp_path / "p.yaml"
    export_project_to_yaml(two_stacks, str(p))
    doc = yaml.safe_load(p.read_text())
    assert doc["mwcs_dtt_1"]["via"] == {"mwcs_1": "stack_1"}
    assert doc["mwcs_dtt_2"]["via"] == {"mwcs_1": ["stack_1", "stack_2"]}


def test_yaml_import_creates_scopes(tmp_path, monkeypatch):
    from click.testing import CliRunner
    from msnoise.scripts.msnoise import cli
    monkeypatch.chdir(tmp_path)
    (tmp_path / "p.yaml").write_text("""msnoise_project_version: 1
global_1: {}
preprocess_1: {after: global_1}
cc_1: {after: preprocess_1}
filter_1: {after: cc_1}
stack_1: {after: filter_1}
stack_2: {after: filter_1, mov_stack: "(('5D','1D'),)"}
refstack_1: {after: [filter_1, stack_1, stack_2]}
mwcs_1: {after: refstack_1}
mwcs_dtt_1: {after: mwcs_1, via: {mwcs_1: stack_1}}
mwcs_dtt_2: {after: mwcs_1, via: {mwcs_1: stack_2}}
""")
    res = CliRunner().invoke(cli, ["db", "init", "--tech", "1", "-y", "--from-yaml",
                                   "p.yaml"], obj={})
    assert res.exit_code == 0, res.output
    from msnoise.core.db import connect
    db = connect()
    assert [l.split("/")[3] for l in _lineages(db, "mwcs_dtt_1")] == ["stack_1"]
    assert [l.split("/")[3] for l in _lineages(db, "mwcs_dtt_2")] == ["stack_2"]
    res = CliRunner().invoke(cli, ["config", "links"], obj={})
    assert "only after stack_1" in res.output
    db.close()


def test_cli_link(two_stacks):
    from click.testing import CliRunner
    from msnoise.scripts.msnoise import cli
    r = CliRunner().invoke(cli, ["config", "link", "mwcs_1", "mwcs_dtt_1",
                                 "--via", "stack_1"], obj={})
    assert r.exit_code == 0, r.output
    assert len(_lineages(two_stacks, "mwcs_dtt_1")) == 1
    r = CliRunner().invoke(cli, ["config", "link", "mwcs_1", "mwcs_dtt_1", "--all"], obj={})
    assert r.exit_code == 0 and len(_lineages(two_stacks, "mwcs_dtt_1")) == 2
    r = CliRunner().invoke(cli, ["config", "link", "mwcs_1", "mwcs_dtt_1",
                                 "--via", "wavelet_1"], obj={})
    assert r.exit_code != 0
    r = CliRunner().invoke(cli, ["config", "show-workflow-graph"], obj={})
    assert r.exit_code == 0


def test_db_upgrade_adds_scope_table(project):
    from click.testing import CliRunner
    from sqlalchemy import inspect, text
    from msnoise.scripts.msnoise import cli
    eng = project.get_bind()
    with eng.begin() as c:
        c.execute(text("DROP TABLE workflow_link_scopes"))
    assert "workflow_link_scopes" not in inspect(eng).get_table_names()
    r = CliRunner().invoke(cli, ["db", "upgrade"], obj={})
    assert r.exit_code == 0, r.output
    assert "workflow_link_scopes" in inspect(eng).get_table_names()


def test_two_cc_sets_reference_per_cc(project):
    """cc_1 (whitened) and cc_2 (not whitened) share filter_1 and stack_1;
    the reference for rotation-friendly processing comes from cc_2 only."""
    from msnoise.core.workflow import set_link_scope
    _new(project, "cc", whitening="N")                 # cc_2, like cc_1
    _new(project, "refstack")                          # refstack_2, like refstack_1
    set_link_scope(project, "filter_1", "refstack_1", ["cc_1"])
    set_link_scope(project, "filter_1", "refstack_2", ["cc_2"])
    r1, r2 = _lineages(project, "refstack_1"), _lineages(project, "refstack_2")
    assert r1 == ["preprocess_1/cc_1/filter_1/refstack_1"]
    assert r2 == ["preprocess_1/cc_2/filter_1/refstack_2"]
    # downstream follows: every mwcs_1 lineage through refstack_2 went through cc_2
    m = _lineages(project, "mwcs_1")
    assert all(("/cc_2/" in l) == ("refstack_2" in l) for l in m)
