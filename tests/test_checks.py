"""Project checker (msnoise.core.checks)."""
import pytest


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


def test_cli_explain(project):
    from click.testing import CliRunner
    from msnoise.scripts.msnoise import cli
    res = CliRunner().invoke(cli, ["config", "explain", "mwcs.freqmin"], obj={})
    assert res.exit_code == 0 and "mwcs_1" in res.output, res.output
    res = CliRunner().invoke(cli, ["config", "explain", "nope"], obj={})
    assert res.exit_code != 0


def test_inverted_dvv_bands_and_positive_values(project):
    _set(project, "mwcs.freqmin", "0.5")
    _set(project, "mwcs.freqmax", "0.4")
    _set(project, "cc.maxlag", "-10")
    _set(project, "stack.mov_stack", "(('1D','5D'),)")
    _set(project, "psd.psd_ppsd_period_limits", "(100, 0.01)")
    errs = _codes(project, "error")
    assert {"mwcs.band", "cc.positive", "psd.periods"} <= errs
    assert "stack.mov_stack" in _codes(project, "warning")


def test_overrides_do_not_touch_db(project):
    from msnoise.core.checks import check_project
    from msnoise.core.config import get_config
    iss = check_project(project, overrides={("filter", 1): {"freqmax": ("12", "float")}})
    assert "filter.nyquist" in {i.code for i in iss}
    assert float(get_config(project, "freqmax", category="filter", set_number=1)) == 1.0
    assert "filter.nyquist" not in _codes(project)


def test_ref_end_zero_accepted(project):
    _set(project, "refstack.ref_begin", "-5")
    _set(project, "refstack.ref_end", "0")
    assert "refstack.rolling" in _codes(project, "warning")
