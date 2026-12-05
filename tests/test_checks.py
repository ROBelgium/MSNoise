"""Project checker (msnoise.core.checks)."""
import pytest


@pytest.fixture
def project(tmp_path, monkeypatch):
    from msnoise.core.db import create_database_inifile, connect
    from msnoise.core.config import create_config_set
    from msnoise.core.workflow import (create_workflow_steps_from_config_sets,
                                       create_workflow_links_from_steps)
    from msnoise.core.stations import update_station
    from msnoise.msnoise_table_def import declare_tables, DataSource

    monkeypatch.chdir(tmp_path)
    (tmp_path / "SDS").mkdir()
    create_database_inifile(tech=1, hostname="chk.sqlite", database="",
                            username="", password="", prefix="")
    db = connect()
    declare_tables().Base.metadata.create_all(db.get_bind())
    db.add(DataSource(name="local", uri=str(tmp_path / "SDS"),
                      data_structure="SDS", auth_env="MSNOISE",
                      network_code="*", channels="*"))
    db.commit()
    for cat in ["global", "preprocess", "cc", "filter", "stack", "refstack",
                "mwcs", "mwcs_dtt", "mwcs_dtt_dvv", "stretching",
                "stretching_dvv", "wavelet", "wavelet_dtt", "wavelet_dtt_dvv"]:
        create_config_set(db, cat)
    create_workflow_steps_from_config_sets(db)
    create_workflow_links_from_steps(db)
    update_station(db, "XX", "AAA", 5.0, 50.0, 0.0, coordinates="DEG", used=1)
    update_station(db, "XX", "BBB", 5.5, 50.5, 0.0, coordinates="DEG", used=1)
    yield db
    db.close()


def _codes(db, level=None):
    from msnoise.core.checks import check_project
    return {i.code for i in check_project(db) if level in (None, i.level)}


def _set(db, key, value):
    from msnoise.core.config import parse_config_key, set_config_value
    cat, n, name = parse_config_key(key)
    set_config_value(db, cat, n, name, value)


def test_default_project_has_no_error(project):
    assert _codes(project, "error") == set()


def test_filter_above_nyquist(project):
    _set(project, "filter.freqmax", "12")
    assert "filter.nyquist" in _codes(project, "error")


def test_filter_inverted(project):
    _set(project, "filter.freqmin", "2")
    assert "filter.band" in _codes(project, "error")


def test_mwcs_band_outside_filter(project):
    _set(project, "mwcs.freqmin", "2")
    _set(project, "mwcs.freqmax", "4")
    assert "mwcs.band" in _codes(project, "error")


def test_lag_window_beyond_maxlag(project):
    _set(project, "mwcs_dtt.dtt_minlag", "200")
    assert "mwcs_dtt.lag" in _codes(project, "error")


def test_dynamic_lag_far_pairs(project):
    _set(project, "cc.maxlag", "20")
    _set(project, "mwcs_dtt.dtt_lag", "dynamic")
    _set(project, "mwcs_dtt.dtt_v", "1.0")   # ~66 km / 1 km/s = 66 s > 20 s
    assert "mwcs_dtt.lag" in _codes(project, "warning")


def test_components_not_preprocessed(project):
    _set(project, "preprocess.preprocess_components", "Z")
    _set(project, "cc.components_to_compute", "ZZ,ZE")
    assert "cc.components" in _codes(project, "error")


def test_ac_without_single_station_components(project):
    _set(project, "filter.AC", "Y")
    assert "filter.AC" in _codes(project, "error")


def test_reference_outside_processing_period(project):
    _set(project, "global.startdate", "2020-01-01")
    _set(project, "global.enddate", "2020-12-31")
    _set(project, "refstack.ref_begin", "2019-01-01")
    _set(project, "refstack.ref_end", "2019-02-01")
    assert "refstack.period" in _codes(project, "error")


def test_rolling_reference_overlap(project):
    _set(project, "stack.mov_stack", "(('5D','1D'),)")
    _set(project, "refstack.ref_begin", "-5")
    _set(project, "refstack.ref_end", "-1")
    assert "refstack.rolling_overlap" in _codes(project, "warning")


def test_sampling_rate_mismatch(project):
    _set(project, "cc.cc_sampling_rate", "25")
    assert "cc.sampling_rate" in _codes(project, "error")


def test_no_station(project):
    from msnoise.msnoise_table_def import Station
    project.query(Station).update({"used": False})
    project.commit()
    assert "data.stations" in _codes(project, "error")


def test_cli_check_exit_code(project):
    from click.testing import CliRunner
    from msnoise.scripts.msnoise import cli
    res = CliRunner().invoke(cli, ["config", "check"], obj={})
    assert res.exit_code == 0, res.output
    _set(project, "filter.freqmax", "12")
    res = CliRunner().invoke(cli, ["config", "check", "--json"], obj={})
    assert res.exit_code == 1 and "filter.nyquist" in res.output


def test_add_frequency_band_is_independent_and_clean(project):
    from msnoise.core.actions import add_frequency_band
    from msnoise.core.checks import check_project
    from msnoise.msnoise_table_def import WorkflowLink, WorkflowStep
    names = add_frequency_band(project, 1.0, 2.0)
    assert names["filter_1"] == "filter_2" and names["mwcs_1"] == "mwcs_2"
    assert [i for i in check_project(project) if i.level == "error"] == []
    ids = {s.step_name: s.step_id for s in project.query(WorkflowStep).all()}
    links = {(l.from_step_id, l.to_step_id) for l in project.query(WorkflowLink).all()}
    assert (ids["cc_1"], ids["filter_2"]) in links
    assert (ids["filter_2"], ids["stack_2"]) in links
    assert (ids["refstack_2"], ids["mwcs_2"]) in links
    assert (ids["refstack_1"], ids["mwcs_2"]) not in links   # independent
    from msnoise.core.config import get_config
    assert float(get_config(project, "freqmin", category="mwcs", set_number=2)) == 1.0
    assert float(get_config(project, "wct_dtt_freqmax", category="wavelet_dtt",
                            set_number=2)) == 2.0
