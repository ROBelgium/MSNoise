"""CLI commands added or changed by the CLI/admin audit, run in a
throw-away SQLite project."""
import os

import pytest
from click.testing import CliRunner

from msnoise.scripts.msnoise import cli

TESTDATA = os.environ.get("MSNOISE_TESTDATA", "/tmp/msnoise-testdata")


def run(*args, ok=True, input=None):
    res = CliRunner().invoke(cli, list(args), obj={}, catch_exceptions=False,
                             input=input)
    if ok is True:
        assert res.exit_code == 0, (args, res.output)
    elif ok is False:
        assert res.exit_code != 0, (args, res.output)
    return res


@pytest.fixture
def proj(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    run("db", "init", "--tech", "1", "-y")
    return tmp_path


def test_db_init_prints_next_steps(proj):
    assert (proj / "db.ini").exists()
    res = run("config", "show-workflow-graph")
    assert "cc_1" in res.output and "mwcs_1" in res.output


def test_db_init_refuses_existing_project(proj):
    res = run("db", "init", "--tech", "1", "-y", ok=False)
    assert "already" in res.output
    assert (proj / "db.ini").exists()


def test_db_init_from_yaml(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    (tmp_path / "p.yaml").write_text(
        "msnoise_project_version: 1\n"
        "global_1: {startdate: '2014-01-01', enddate: '2014-01-03'}\n"
        "preprocess_1: {after: global_1}\n"
        "cc_1: {after: preprocess_1}\n"
        "filter_1: {after: cc_1, freqmin: 0.2, freqmax: 0.8}\n")
    run("db", "init", "--tech", "1", "-y", "--from-yaml", "p.yaml")
    res = run("config", "get", "filter.freqmin", ok=None)
    res = run("config", "list", "filter")
    assert "0.2" in res.output



def test_db_init_from_yaml_keeps_set_numbers_out_of_order(tmp_path, monkeypatch):
    """refstack_3 before refstack_2 in the file: each keeps the number of its key."""
    monkeypatch.chdir(tmp_path)
    (tmp_path / "p.yaml").write_text(
        "msnoise_project_version: 1\n"
        "global_1: {startdate: '2014-01-01', enddate: '2014-01-03'}\n"
        "preprocess_1: {after: global_1}\n"
        "cc_1: {after: preprocess_1}\n"
        "filter_1: {after: cc_1}\n"
        "stack_1: {after: filter_1}\n"
        "refstack_1: {after: [filter_1, stack_1], ref_begin: '2014-01-01', ref_end: '2014-01-02'}\n"
        "refstack_3: {after: [filter_1, stack_1], ref_begin: '2014-01-02', ref_end: '2014-01-03'}\n"
        "refstack_2: {after: [filter_1, stack_1], ref_begin: '-5D', ref_end: '-2D'}\n")
    run("db", "init", "--tech", "1", "-y", "--from-yaml", "p.yaml")
    from msnoise.core.db import connect
    from msnoise.msnoise_table_def import Config, WorkflowStep
    s = connect()
    names = sorted(x.step_name for x in s.query(WorkflowStep).filter(WorkflowStep.category == "refstack"))
    assert names == ["refstack_1", "refstack_2", "refstack_3"]
    val = {r.set_number: r.value for r in s.query(Config).filter(
        Config.category == "refstack", Config.name == "ref_begin")}
    assert val == {1: "2014-01-01", 2: "-5D", 3: "2014-01-02"}
    s.close()


def test_db_init_from_yaml_links_stack_to_refstack(tmp_path, monkeypatch):
    """refstack after its filter only: the stack → refstack link is added,
    so the lineage …/stack_1/refstack_1/mwcs_1 exists (and is checked)."""
    monkeypatch.chdir(tmp_path)
    (tmp_path / "p.yaml").write_text(
        "msnoise_project_version: 1\n"
        "global_1: {startdate: '2014-01-01', enddate: '2014-01-03'}\n"
        "preprocess_1: {after: global_1}\n"
        "cc_1: {after: preprocess_1}\n"
        "filter_1: {after: cc_1}\n"
        "stack_1: {after: filter_1}\n"
        "refstack_1: {after: filter_1}\n"
        "wavelet_1: {after: refstack_1}\n"
        "wavelet_dtt_1: {after: wavelet_1}\n"
        "wavelet_dtt_dvv_1: {after: wavelet_dtt_1, dvv_freqmin: 0.01, dvv_freqmax: 0.05}\n")
    run("db", "init", "--tech", "1", "-y", "--from-yaml", "p.yaml")
    from msnoise.core.db import connect
    from msnoise.core.workflow import get_lineages_to_step_id
    from msnoise.msnoise_table_def import WorkflowStep
    s = connect()
    st = s.query(WorkflowStep).filter(WorkflowStep.step_name == "wavelet_dtt_dvv_1").one()
    paths = get_lineages_to_step_id(s, st.step_id, include_self=True)
    assert [[x.step_name for x in p] for p in paths] == [[
        "global_1", "preprocess_1", "cc_1", "filter_1", "stack_1", "refstack_1",
        "wavelet_1", "wavelet_dtt_1", "wavelet_dtt_dvv_1"]]
    s.close()
    res = run("config", "check", ok=None)
    assert "WCT dv/v band" in res.output

def test_datasource_commands(proj):
    res = run("datasource", "list")
    assert "local" in res.output or "1" in res.output
    run("datasource", "set", "1", "--uri", str(proj), "--structure", "SDS",
        "--network", "*", "--channels", "HH?")
    res = run("datasource", "list")
    assert str(proj) in res.output
    run("datasource", "set", "1", "--name", "archive")
    run("datasource", "add", "remote", "--uri", "fdsn://https://example.org")
    res = run("datasource", "list")
    assert "remote" in res.output and "archive" in res.output
    run("datasource", "set", "nope", "--uri", "/x", ok=False)
    run("datasource", "add", "remote", "--uri", "/x", ok=False)       # duplicate name


def test_config_set_validation(proj):
    run("config", "set", "cc.maxlag", "60")
    run("config", "set", "cc.maxlag", "sixty", ok=False)
    run("config", "set", "global.startdate", "2014-13-01", ok=False)
    run("config", "set", "global.startdate", "2014-06-20")
    run("config", "set", "cc.whitening", "Q", ok=False)
    res = run("config", "set", "maxlag", "60", ok=False)
    assert "cc" in res.output                      # hint: category of 'maxlag'
    run("config", "set", "nonexistent_param_x", "1", ok=False)
    run("config", "set", "cc.keep_all", "N")
    run("config", "set", "filter.9.freqmin", "1", ok=False)


def test_config_sets_create_delete(proj):
    res = run("config", "create-set", "filter", ok=False)   # → add-band
    assert "add-band" in res.output
    run("config", "create-set", "global", ok=False)
    res = run("config", "create-set", "stack")
    assert "stack_2" in res.output
    res = run("config", "show-workflow-graph")
    assert "stack_2" in res.output
    run("config", "list-sets")
    run("config", "delete-set", "stack", "2", "--confirm", ok=False)  # used by a step
    run("config", "delete-set", "stack", "2", "--confirm", "--cascade")
    res = run("config", "copy-set", "stack", "1", "stack", "3")
    assert "stack_3" in res.output                                   # wired
    run("config", "copy-set", "stack", "1", "mwcs", "3", ok=False)
    run("config", "delete-set", "global", "1", "--confirm", "--cascade", ok=False)
    run("config", "create-set", "nope", ok=False)


def test_info_and_jobs_table(proj):
    res = run("info", "-j")
    assert "step" in res.output.lower() or "jobs" in res.output.lower()
    run("info")


def test_reset_and_new_jobs_errors(proj):
    run("reset", "nonsense_step", ok=False)
    run("reset", "cc", "-a")
    run("new-jobs")


def test_run_workflow_plan_and_errors(proj):
    res = run("utils", "run-workflow", "--dry-run", "--no-check")
    assert "cc" in res.output
    run("utils", "run-workflow", "--from", "nope", ok=False)
    run("utils", "run-workflow", "--until", "nope", ok=False)
    run("utils", "run-workflow", "--from", "stack", "--until", "mwcs", "--dry-run",
        "--no-check")
    script = proj / "run.sh"
    run("utils", "run-workflow", "--export-script", str(script), "--no-check")
    assert script.exists() and "msnoise" in script.read_text()
    # rotation_components set: cc rotate after the stacks, before the dv/v steps
    res = run("utils", "run-workflow", "--dry-run", "--no-check")
    assert "cc rotate" not in res.output
    run("config", "set", "cc.components_to_compute", "ZZ,ZE,ZN,EZ,EE,EN,NZ,NE,NN")
    run("config", "set", "cc.rotation_components", "RR,TT")
    out = run("utils", "run-workflow", "--dry-run", "--no-check").output
    i_rot, i_ref, i_mwcs = (out.index("cc rotate"), out.index("cc refstack"),
                            out.index("compute-mwcs"))
    assert i_ref < i_rot < i_mwcs


@pytest.mark.skipif(not os.path.isdir(os.path.join(TESTDATA, "3C", "resp")),
                    reason="test data not available")
def test_import_stationxml_folder_and_files(proj):
    resp = os.path.join(TESTDATA, "3C", "resp")
    res = run("utils", "import-stationxml", resp)
    assert "PF" in res.output or "station" in res.output.lower()
    files = sorted(os.path.join(resp, f) for f in os.listdir(resp))[:1]
    run("utils", "import-stationxml", *files)
    run("utils", "import-stationxml", str(proj / "missing.xml"), ok=False)
    res = run("info")
    assert "FJS" in res.output or "PF" in res.output


def test_removed_1x_commands(proj):
    """1.x names are gone (docs: guide/migration_1x); unknown -> exit 2."""
    for args in (["compute_cc"], ["upgrade_db"], ["cc", "compute_cc_rot"],
                 ["plot", "dvv"], ["config", "gui"]):
        res = CliRunner().invoke(cli, args, obj={})
        assert res.exit_code == 2 and "No such command" in res.output, args


def test_core_setters_and_workflow_validation(proj):
    from msnoise.core.db import connect
    from msnoise.core.config import (set_config_values, delete_config_set,
                                     get_config_set_details)
    from msnoise.core.workflow import (validate_workflow_step, validate_workflow_link,
                                       create_workflow_step, create_workflow_link,
                                       set_job_flags)
    from msnoise.msnoise_table_def import WorkflowStep
    db = connect()
    with pytest.raises(ValueError):
        set_config_values(db, "cc", 1, {"maxlag": "x", "nope": "1"})
    set_config_values(db, "cc", 1, {"maxlag": "30"})
    assert get_config_set_details(db, "cc", 1, format="AttribDict").maxlag == 30
    with pytest.raises(ValueError):
        delete_config_set(db, "global", 1)
    with pytest.raises(ValueError):
        delete_config_set(db, "cc", 0)
    with pytest.raises(ValueError):
        validate_workflow_step(db, "mwcs_9", "mwcs", 9)      # no config set
    with pytest.raises(ValueError):
        validate_workflow_step(db, "bad", "nope", 1)
    ids = {s.step_name: s.step_id for s in db.query(WorkflowStep)}
    with pytest.raises(ValueError):
        validate_workflow_link(db, ids["mwcs_1"], ids["cc_1"])   # backwards
    with pytest.raises(ValueError):
        validate_workflow_link(db, ids["cc_1"], ids["cc_1"])
    with pytest.raises(ValueError):
        create_workflow_step(db, "cc_1", "cc", 1)                  # exists
    create_workflow_link(db, ids["cc_1"], ids["filter_1"])          # idempotent
    assert set_job_flags(db, [], "T") == 0
    db.close()


def test_table_prefix_schema():
    from sqlalchemy import create_engine, inspect
    from msnoise.msnoise_table_def import declare_tables
    eng = create_engine("sqlite://")
    declare_tables("abc").Base.metadata.create_all(eng)
    names = set(inspect(eng).get_table_names())
    assert {"abc_jobs", "abc_lineages", "abc_workflow_steps",
            "abc_workflow_links", "abc_workflow_link_scopes"} <= names


def test_reset_counts_and_rule(proj):
    res = run("reset", "cc", "-a", "--rule", "day>='2100-01-01'")
    assert "0 job(s)" in res.output
    run("reset", "cc", "--rule", "not valid sql", ok=False)
    res = run("reset", "DA")
    assert "marked Modified" in res.output


def test_config_set_validates_components_and_sets(proj):
    run("config", "set", "cc.components_to_compute", "ZX,QQ", ok=False)
    run("config", "set", "cc.cc_sampling_rate", "-20", ok=False)
    run("config", "set", "cc.components_to_compute", "ZZ,ZE")
    res = run("config", "set", "filter.9.freqmin", "1", ok=False)
    assert "filter_9 does not exist" in res.output



def test_run_workflow_hpc_skips_empty_steps(proj):
    # no job at all: no worker is started, nothing to propagate
    out = run("-t", "4", "utils", "run-workflow", "--hpc", "--no-check").output
    assert "nothing to do" in out
    assert "compute-cc" not in out and "new-jobs --after" not in out


def _add_job(category, day, flag, lastmod):
    from msnoise.core.db import connect
    from msnoise.msnoise_table_def import Job, WorkflowStep
    db = connect()
    st = db.query(WorkflowStep).filter(WorkflowStep.category == category).first()
    db.add(Job(day=day, pair="XX.A.--:XX.B.--", jobtype=st.step_name,
               step_id=st.step_id, flag=flag, lastmod=lastmod, priority=0))
    db.commit()
    db.close()


def _propagations(monkeypatch, *args):
    import msnoise.s02_new_jobs as s02
    calls = []
    monkeypatch.setattr(s02, "main", lambda init, nocc, after: calls.append(after))
    run("utils", "run-workflow", "--no-check", *args, ok=None)
    return calls


def test_run_workflow_no_propagation_without_new_done(proj, monkeypatch):
    # old Done cc jobs whose stack jobs exist: nothing new to propagate
    import datetime
    old = datetime.datetime(2020, 1, 1)
    _add_job("cc", "2020-01-01", "D", old)
    _add_job("stack", "2020-01-01", "D", old)
    _add_job("refstack", "REF", "D", old)
    assert _propagations(monkeypatch, "--from", "cc", "--until", "stack") == []


def test_run_workflow_propagates_done_without_next_jobs(proj, monkeypatch):
    # Done before the run (e.g. shared preprocessed days) but no next jobs yet
    import datetime
    _add_job("cc", "2020-01-01", "D", datetime.datetime(2020, 1, 1))
    assert "cc" in _propagations(monkeypatch, "--from", "cc", "--until", "stack")

def test_run_workflow_hpc_by_default(proj, tmp_path):
    # steps run in sequence: next jobs once per step, workers told so
    res = run("utils", "run-workflow", "--dry-run", "--no-check")
    assert "HPC propagation" in res.output
    res = run("utils", "run-workflow", "--dry-run", "--no-check", "--no-hpc")
    assert "HPC propagation" not in res.output
    script = tmp_path / "wf.sh"
    run("utils", "run-workflow", "--no-check", "--export-script", str(script))
    assert "export MSNOISE_HPC=Y" in script.read_text()


def test_hpc_environment_overrides_config(monkeypatch):
    from msnoise.params import MSNoiseParams
    from obspy.core.util.attribdict import AttribDict
    monkeypatch.setenv("MSNOISE_HPC", "Y")
    p = MSNoiseParams()
    p._add_layer("global", AttribDict({"hpc": False}))
    assert p.global_.hpc is True
    monkeypatch.setenv("MSNOISE_HPC", "N")
    p._add_layer("global", AttribDict({"hpc": True}))
    assert p.global_.hpc is False


def test_run_workflow_from_until_is_graph_closure(proj):
    res = run("utils", "run-workflow", "--dry-run", "--no-check", "--until", "psd_rms")
    assert "compute-psd" in res.output and "compute-cc" not in res.output
    run("utils", "run-workflow", "--dry-run", "--no-check", "--from", "mwcs",
        "--until", "stack", ok=False)


def test_datasource_add_remove(proj):
    res = run("datasource", "add", "extra", "--uri", "fdsn://http://example.org",
              "--network", "XX", "--channels", "HH?")
    assert "extra" in res.output
    run("datasource", "set", "extra", "--auth-env", "OTHER")
    run("datasource", "remove", "1", ok=False)
    run("datasource", "remove", "extra")
    run("datasource", "remove", "extra", ok=False)


def test_unknown_command_suggestions():
    from click.testing import CliRunner
    from msnoise.scripts.msnoise import cli
    r = CliRunner().invoke(cli, ["upgrade"], obj={})
    assert r.exit_code == 2 and "msnoise db upgrade" in r.output
    r = CliRunner().invoke(cli, ["confg"], obj={})
    assert "config" in r.output and "upgrade_db" not in r.output


def test_add_then_remove_band(proj):
    from msnoise.core.db import connect
    from msnoise.msnoise_table_def import WorkflowStep
    db = connect()
    n0 = db.query(WorkflowStep).count()
    db.close()
    run("config", "add-band", "1", "2")
    run("config", "remove-band", "1", "--yes", ok=True)   # filter_1: its own branch
    db = connect()
    names = {s.step_name for s in db.query(WorkflowStep)}
    n1 = len(names)
    db.close()
    assert "filter_1" not in names and "filter_2" in names and n1 == n0
    run("config", "remove-band", "2", "--yes", ok=False)  # the only band left
    run("config", "remove-band", "9", "--yes", ok=False)


def test_cc_rotate_branch_selection(proj):
    res = run("cc", "rotate", "-f", "9", ok=False)
    assert "-f 1 -m 1" in res.output        # lists the valid branches


def test_export_dvv_needs_dvv_step(proj):
    # stops at mwcs_dtt: clear error instead of a traceback
    res = run("utils", "export-dvv", "-l",
              "preprocess_1/cc_1/filter_1/stack_1/refstack_1/mwcs_1/mwcs_dtt_1",
              ok=False)
    assert "does not end at a dv/v step" in res.output
    assert "Traceback" not in res.output


def test_plot_show_flag():
    from click.testing import CliRunner
    from msnoise.scripts.msnoise import cli
    out = CliRunner().invoke(cli, ["cc", "plot", "distance", "--help"], obj={}).output
    assert "--show / --no-show" in out


def test_station_commands(proj):
    run("datasource", "add", "fdsn_x", "--uri", "fdsn://https://example.org")
    out = run("station", "add", "pf.css", "PF.FJS", "--chan", "HHZ,HHE,HHN",
              "--loc", "00").output
    assert "Added PF.CSS, PF.FJS" in out and "No coordinates" in out
    assert "exists" in run("station", "add", "PF.CSS", ok=False).output
    assert "no wildcard" in run("station", "add", "PF.*", ok=False).output

    assert "2 station(s) updated: used=N" in run(
        "station", "set", "pf.*", "used=N").output
    run("station", "set", "PF.CSS", "used=Y", "x=55.7", "y=-21.2",
        "source=fdsn_x", "chan=")
    out = run("station", "list", "PF.CSS").output
    assert "55.7000" in out and "*" in out and "1 used" in out
    assert "valid longitude" in run("station", "set", "PF.CSS", "x=500",
                                    ok=False).output
    assert "Unknown key" in run("station", "set", "PF.CSS", "foo=1",
                                ok=False).output
    assert "No station matches" in run("station", "set", "XX.*", "used=N",
                                       ok=False).output

    # used=N survives a metadata update (populate, scan, YAML)
    from msnoise.core.db import connect
    from msnoise.core.stations import get_station, update_station
    db = connect()
    update_station(db, "PF", "FJS", 1.0, 2.0, 0.0, "DEG")
    assert get_station(db, "PF", "FJS").used in (False, 0)
    db.close()

    assert "Removed PF.CSS, PF.FJS" in run("station", "remove", "PF.*").output
    assert "No station yet" in run("station", "list").output


def _toy_inventory(path):
    from obspy.core.inventory import Channel, Inventory, Network, Station
    stas = []
    for code, x in (("CSS", 55.68), ("FJS", 55.72), ("FOR", 55.71)):
        chans = [Channel(c, "00", -21.2, x, 2000.0, 0.0)
                 for c in ("HHZ", "HHE", "HHN", "LHZ")]
        stas.append(Station(code, -21.2, x, 2000.0, channels=chans))
    Inventory([Network("PF", stations=stas)], source="test").write(
        str(path), format="STATIONXML")


def test_import_stationxml_filters(proj, tmp_path):
    xml = tmp_path / "pf.xml"
    _toy_inventory(xml)
    run("datasource", "add", "fd", "--uri", "fdsn://https://example.org")
    run("utils", "import-stationxml", str(xml), "-s", "PF.F*", "-c", "HH?",
        "-d", "2", "--no-save")
    out = run("station", "list").output
    assert "PF.CSS" not in out and "PF.FJS" in out and "PF.FOR" in out
    assert "HHE,HHN,HHZ" in out and "LHZ" not in out
    from msnoise.core.db import connect
    from msnoise.core.stations import get_station
    db = connect()
    assert get_station(db, "PF", "FJS").data_source_id == 2
    db.close()

    # --only-existing: CSS added by hand gets coordinates, keeps its channels
    run("station", "remove", "PF.FOR")
    run("station", "add", "PF.CSS", "--chan", "HHZ")
    run("utils", "import-stationxml", str(xml), "--only-existing", "--no-save")
    out = run("station", "list").output
    assert "PF.FOR" not in out and "55.6800" in out
    assert "no station matches" in run(
        "utils", "import-stationxml", str(xml), "-s", "XX.*", "--no-save").output


def test_config_unused_params(proj):
    out = run("config", "set", "stack.pws_power", "3").output
    assert "pws_power has no effect while stack_method is linear" in out
    out = run("config", "set", "stack.stack_method", "pws").output
    assert "Now used: pws_timegate, pws_power" in out
    out = run("config", "set", "stack.stack_method", "linear").output
    assert "Now without effect: pws_timegate, pws_power" in out
    out = run("config", "list", "stack.1").output
    assert "no effect: stack_method is linear" in out
    out = run("config", "explain", "stack.pws_power").output
    assert "Used when stack_method = pws or tfpws." in out
    assert "(no effect: stack_method is linear)" in out
    out = run("config", "check", "--all", ok=None).output
    assert "stack.pws_power = 3 has no effect: stack_method is linear" in out


def test_db_upgrade_removes_obsolete_params(proj):
    from msnoise.core.db import connect
    from msnoise.msnoise_table_def import Config
    db = connect()
    db.add(Config(name="wct_maxdt", category="wavelet_dtt", set_number=1,
                  value="0.5", default_value="1.0", param_type="float",
                  description="", possible_values=""))
    db.commit()
    db.close()
    out = run("db", "upgrade").output
    assert "removed wavelet_dtt_1.wct_maxdt" in out and "'0.5'" in out
    db = connect()
    assert db.query(Config).filter(Config.name == "wct_maxdt").count() == 0
    db.close()


def test_reset_clear(proj):
    out = proj / "OUTPUT"
    keep = [out / "preprocess_1" / "_output",
            out / "preprocess_1" / "cc_1" / "filter_1" / "stack_1" / "_output"]
    gone = [out / "preprocess_1" / "cc_1" / "filter_1" / "stack_1" / "refstack_1"
            / "mwcs_1" / "_output",
            out / "preprocess_1" / "cc_1" / "filter_1" / "refstack_1" / "_output"]
    for d in keep + gone:
        d.mkdir(parents=True)
        (d / "x.nc").write_text("x")
    run("reset", "refstack_1", "--clear", ok=False)            # needs -a
    run("reset", "refstack_1", "-a", "--rule", "1=1", "--clear", ok=False)
    res = run("reset", "refstack_1", "-a", "-d", "--clear", input="n\n")
    assert "Results kept" in res.output and all(d.exists() for d in gone)
    res = run("reset", "refstack_1", "-a", "-d", "--clear", "-y")
    assert "Deleted 2 folder(s)" in res.output
    assert not any(d.exists() for d in gone) and all(d.exists() for d in keep)


def test_step_output_dirs_cc_writes_under_filter(tmp_path):
    from msnoise.core.actions import step_output_dirs
    d = tmp_path / "preprocess_1" / "cc_1" / "filter_2" / "_output"
    d.mkdir(parents=True)
    assert step_output_dirs(str(tmp_path), ["cc_1"]) == [str(d)]
    assert step_output_dirs(str(tmp_path), ["filter_2"]) == []


def test_new_jobs_init_checks_disk(proj, monkeypatch):
    from msnoise.core import volume as vol
    run("config", "set", "global.startdate", "2020-01-01")
    run("config", "set", "global.enddate", "2020-12-31")
    monkeypatch.setattr(vol, "estimate", lambda db, **k: {
        "stations": 1000, "pairs": 499500, "days": 366, "bytes": 10**15,
        "rows": 10**8, "db_bytes": 10**10, "files": 10**6,
        "steps": [{"step": "cc_9", "category": "cc", "bytes": 10**15, "rows": 1}]})
    res = run("new-jobs", "--init", ok=False)
    assert "do not fit" in res.output
    res = run("new-jobs", "--init", "--force")
    assert "Estimate: 1000 stations" in res.output


def test_run_workflow_creates_downstream_after_a_crash(proj, monkeypatch):
    """A crashed worker may leave Done batches without downstream jobs:
    run-workflow runs new-jobs --after for that step before stopping."""
    import datetime
    import subprocess
    import types
    from msnoise.core.db import connect
    from msnoise.msnoise_table_def import Job, WorkflowStep
    db = connect()
    st = db.query(WorkflowStep).filter(WorkflowStep.category == "stack").first()
    db.add(Job(day="2020-01-01", pair="XX.A.--:XX.B.--", jobtype=st.step_name,
               step_id=st.step_id, flag="T", lastmod=datetime.datetime(2020, 1, 1),
               priority=0))
    db.commit()
    db.close()
    calls = []

    def fake_run(argv, cwd=None, env=None):
        calls.append([str(a) for a in argv])
        return types.SimpleNamespace(returncode=1 if "stack" in argv else 0)
    monkeypatch.setattr(subprocess, "run", fake_run)
    import msnoise.s02_new_jobs as s02
    monkeypatch.setattr(s02, "main", lambda init, nocc, after: calls.append(
        ["new-jobs", "--after", after]))   # run in-process
    run("utils", "run-workflow", "--no-check", "--no-hpc", "--from", "stack",
        "--until", "stack", ok=None)
    assert any(c[-3:] == ["new-jobs", "--after", "stack"] for c in calls), calls


def test_export_yaml_keeps_location_codes(proj, tmp_path):
    # several sensors on one NET.STA differ by location code: the project
    # YAML keeps which location codes and channels are used
    run("station", "add", "XX.AAA")
    run("station", "set", "XX.AAA", "loc=00,10", "chan=HHZ", "x=1", "y=2")
    out = tmp_path / "p.yaml"
    run("db", "export-yaml", str(out))
    import yaml
    doc = yaml.safe_load(out.read_text())
    st = [s for s in doc["stations"] if s["sta"] == "AAA"][0]
    assert st["loc"] == "00,10" and st["chan"] == "HHZ"


def test_lineage_id_cache(proj):
    # propagation asks for the same lineage once per job: one query, cached;
    # a rollback (which may undo a new lineage) clears the cache
    from msnoise.core.db import connect
    from msnoise.core.workflow import _get_or_create_lineage_id
    from sqlalchemy import event
    db = connect()
    lid = _get_or_create_lineage_id(db, "preprocess_1/cc_1/filter_1/stack_1")
    n = []
    event.listen(db.get_bind(), "before_cursor_execute", lambda *a: n.append(1))
    for _ in range(100):
        assert _get_or_create_lineage_id(db, "preprocess_1/cc_1/filter_1/stack_1") == lid
    assert not n
    db.rollback()
    assert db.info["_lineage_ids"] == {}
    db.close()


def test_stale_stack_times_is_a_sliding_max():
    # moving stacks: the time of stack day X is the latest CC time of the
    # days X-span+1..X (same result as the former day-by-day loop)
    import datetime
    import random
    from msnoise.s02_new_jobs import _stale_stack_times

    def day_by_day(cc_time, desired, span):
        for (sid, day, pair, lid), t in list(cc_time.items()):
            d0 = datetime.date.fromisoformat(day)
            for k in range(1, span.get(sid, 1)):
                k2 = (sid, (d0 + datetime.timedelta(days=k)).isoformat(), pair, lid)
                if k2 in desired and t > cc_time.get(k2, t):
                    cc_time[k2] = t

    rng = random.Random(1)
    t0 = datetime.datetime(2026, 1, 1)
    for _ in range(200):
        span = {1: rng.choice([1, 2, 5, 30]), 2: rng.choice([1, 3, 10])}
        cc = {(rng.choice([1, 2]),
               (datetime.date(2020, 1, 1) + datetime.timedelta(days=rng.randint(0, 60))).isoformat(),
               rng.choice(["A:B", "A:C"]), rng.choice([7, 8])):
              t0 + datetime.timedelta(minutes=rng.randint(0, 50))
              for _ in range(rng.randint(0, 150))}
        desired = {k for k in cc if rng.random() < 0.9}
        a, b = dict(cc), dict(cc)
        day_by_day(a, desired, span)
        _stale_stack_times(b, desired, span)
        assert a == b


def test_reset_in_progress_only(proj):
    """--in-progress: jobs of killed workers back to To do, Failed kept."""
    import datetime
    now = datetime.datetime(2020, 1, 1)
    _add_job("cc", "2020-01-01", "I", now)
    _add_job("cc", "2020-01-02", "F", now)
    res = run("reset", "cc", "--in-progress")
    assert "Reset 1 job(s)" in res.output
    res = run("reset", "cc")
    assert "Reset 1 job(s)" in res.output       # the Failed one
    run("reset", "cc", "--in-progress", "-a", ok=False)


def test_db_init_server_non_interactive(tmp_path, monkeypatch):
    """--tech 3 --host: no questions; no password: clean error."""
    import msnoise.s00_installer as inst
    monkeypatch.chdir(tmp_path)
    monkeypatch.delenv("MSNOISE_DB_PASSWORD", raising=False)
    assert inst.main(3, hostname="h:5433") == 1
    run("db", "init", "--tech", "1", "--host", "h", ok=False)
    seen = {}

    def fake_engine(tech, hostname, database, username, password, **kw):
        seen.update(tech=tech, host=hostname, db=database, user=username)
        raise RuntimeError("stop here")
    monkeypatch.setattr(inst, "engine_from", fake_engine)
    monkeypatch.setenv("MSNOISE_DB_PASSWORD", "x")
    with pytest.raises(RuntimeError):
        inst.main(3, hostname="h:5433", database="d")
    assert seen == {"tech": 3, "host": "h:5433", "db": "d", "user": "msnoise"}
