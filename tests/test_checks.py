"""Project checker (msnoise.core.checks)."""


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


def test_single_station_lag_window_cut(project):
    _set(project, "stretching.stretching_ac_minlag", "110")   # + 30 s > maxlag 120
    assert "stretching.lag" in _codes(project, "warning")


def test_single_station_minlag_not_ac_minlag(project):
    """minlag set, single-station pairs on, ac_minlag left at default: the
    single-station window starts elsewhere (BW.ZUGS: 5-14 s instead of 1-10 s)."""
    _set(project, "filter.SC", "Y")
    _set(project, "cc.components_to_compute_single_station", "EN")
    _set(project, "stretching.stretching_minlag", "1.0")
    assert "stretching.ac_minlag" in _codes(project, "warning")
    _set(project, "stretching.stretching_ac_minlag", "1.0")
    assert "stretching.ac_minlag" not in _codes(project, "warning")


def test_dynamic_lag_far_pairs(project):
    _set(project, "cc.maxlag", "20")
    _set(project, "mwcs_dtt.dtt_lag", "dynamic")
    _set(project, "mwcs_dtt.dtt_v", "1.0")   # ~66 km / 1 km/s = 66 s > 20 s
    assert "mwcs_dtt.lag" in _codes(project, "warning")


def test_components_not_preprocessed(project):
    _set(project, "preprocess.preprocess_components", "Z")
    _set(project, "cc.components_to_compute", "ZZ,ZE")
    assert "cc.components" in _codes(project, "error")


def test_components_1_2_rotated(project):
    """Channels 1, 2 with rotate_to_zne become N, E: EE/NN are fine."""
    _set(project, "preprocess.preprocess_components", "Z,1,2")
    _set(project, "cc.components_to_compute", "ZZ,EE,NN")
    assert "cc.components" in _codes(project, "error")
    _set(project, "preprocess.rotate_to_zne", "Y")
    assert "cc.components" not in _codes(project, "error")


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
    # time spans: -5D keeps the current days out
    _set(project, "refstack.ref_begin", "-10D")
    _set(project, "refstack.ref_end", "-1D")
    assert "refstack.rolling_overlap" in _codes(project, "warning")
    _set(project, "refstack.ref_end", "-5D")
    assert "refstack.rolling_overlap" not in _codes(project, "warning")
    assert not [c for c in _codes(project, "error") if c.startswith("refstack")]


def test_rolling_reference_span_errors(project):
    _set(project, "refstack.ref_begin", "-6h")
    _set(project, "refstack.ref_end", "-1h")
    assert "refstack.rolling_empty" in _codes(project, "error")   # 1D steps
    _set(project, "refstack.ref_end", "-1")
    assert "refstack.rolling" in _codes(project, "error")         # mixed kinds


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
    from msnoise.core.config import (get_config, get_params,
                                     get_merged_params_for_lineage)
    from msnoise.core.workflow import get_lineages_to_step_id
    # the band follows the new filter: empty (auto) in the copies, or set
    # to the new band where the original had an explicit band
    for cat, name, n in (("mwcs", "freqmin", 2), ("wavelet_dtt", "wct_dtt_freqmax", 2)):
        v = get_config(project, name, category=cat, set_number=n)
        assert v in ("", None) or float(v) in (1.0, 2.0)
    for step, cat, attr, want in (("mwcs_2", "mwcs", "freqmin", 1.0),
                                  ("wavelet_dtt_2", "wavelet_dtt", "wct_dtt_freqmax", 2.0)):
        st = project.query(WorkflowStep).filter_by(step_name=step).one()
        path = get_lineages_to_step_id(project, st.step_id, include_self=True)[0]
        _, _, p = get_merged_params_for_lineage(project, get_params(project), {}, path)
        assert getattr(getattr(p, cat), attr) == want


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


def _p(**layers):
    from types import SimpleNamespace
    return SimpleNamespace(_layers={k: SimpleNamespace(**v) for k, v in layers.items()})


def test_mwcs_wlen_one_period_rule():
    from msnoise.core.checks import _rule_mwcs
    flt = {"freqmin": 0.1, "freqmax": 1.0}
    def codes(wlen):
        p = _p(filter=flt, mwcs={"freqmin": 0.1, "freqmax": 1.0,
                                 "mwcs_wlen": wlen, "mwcs_step": 2.0})
        return [(i.level, i.code) for i in _rule_mwcs(p, ["filter_1", "mwcs_1"], {})
                if i.code == "mwcs.wlen"]
    assert codes(30.0) == []                    # 3 periods of 0.1 Hz
    assert codes(12.0) == [("info", "mwcs.wlen")]   # default: 1.2 periods
    assert codes(10.0) == [("info", "mwcs.wlen")]   # exactly one period
    assert codes(8.0) == [("warning", "mwcs.wlen")]


def test_psd_rms_bands_above_nyquist():
    from msnoise.core.checks import _rule_psd
    p = _p(psd_rms={"psd_rms_frequency_ranges":
                    "[(1.0, 20.0), (4.0, 14.0), (2.0, 4.0), (12.0, 40.0)]"})
    iss = [i for i in _rule_psd(p, ["psd_1", "psd_rms_1"], {"raw_sr": 20.0})
           if i.code == "psd_rms.band"]
    assert {i.level for i in iss} == {"warning"}
    text = " | ".join(i.message for i in iss)
    assert "1–20, 4–14 Hz are integrated up to 8 Hz only" in text
    assert "12–40 Hz is above 8 Hz" in text
    assert " 2–4" not in text


def test_band_scale_checks(project):
    codes = _codes(project)
    assert not {"stack.wiener_nlen", "preprocess.response_prefilt",
                "cc.ramn_window", "stack.pws_timegate"} & codes
    _set(project, "filter.freqmin", "2")
    _set(project, "filter.freqmax", "8")
    _set(project, "stack.wienerfilt", "Y")
    _set(project, "stack.wiener_nlen", "1s")
    _set(project, "preprocess.remove_response", "Y")
    _set(project, "preprocess.response_prefilt", "(0.005, 0.006, 5.0, 6.0)")
    codes = _codes(project, "warning")
    assert "stack.wiener_nlen" in codes
    assert "preprocess.response_prefilt" in codes


def test_band_scale_info(project):
    _set(project, "filter.freqmin", "0.01")
    _set(project, "cc.time_norm_after_whiten", "-2")
    _set(project, "cc.ramn_window", "2.5")       # fixed, short for 0.01 Hz
    _set(project, "stack.stack_method", "pws")
    codes = _codes(project, "info")
    assert "cc.ramn_window" in codes
    assert "stack.pws_timegate" in codes


def test_lag_window_periods(project):
    assert "mwcs_dtt.periods" not in _codes(project)
    _set(project, "mwcs_dtt.dtt_width", "30")        # fixed: empty scales with the band
    _set(project, "stretching.stretching_width", "30")
    _set(project, "filter.freqmin", "0.02")
    _set(project, "mwcs.freqmin", "0.02")
    codes = _codes(project, "info")
    assert "mwcs_dtt.periods" in codes and "stretching.periods" in codes


def test_wct_phase_wrap(project):
    assert "wavelet_dtt.wrap" not in _codes(project, "warning")
    _set(project, "filter.freqmax", "8")
    _set(project, "wavelet.wct_freqmax", "8")
    _set(project, "wavelet_dtt.wct_dtt_freqmax", "8")
    _set(project, "wavelet_dtt.wct_lag", "static")
    _set(project, "wavelet_dtt.wct_minlag", "40")
    # a window shorter than its middle lag: the phasor fit wraps too
    _set(project, "wavelet_dtt.wct_width", "10")
    assert "wavelet_dtt.wrap" in _codes(project, "warning")
    # as long as its middle lag: the phasor fit finds the right branch
    _set(project, "wavelet_dtt.wct_minlag", "5")
    _set(project, "wavelet_dtt.wct_width", "30")
    assert "wavelet_dtt.wrap" not in _codes(project)
    _set(project, "wavelet_dtt.wct_fit", "huber")
    assert "wavelet_dtt.wrap" in _codes(project, "warning")


def test_real_wavelet_is_an_error(project):
    # a real wavelet has no phase: dv/v = 0 whatever the change
    for name in ("('DOG', 2)", "('MexicanHat',)"):
        _set(project, "wavelet.wavelet_type", name)
        assert "wavelet.wavelet_type" in _codes(project, "error")
    _set(project, "wavelet.wavelet_type", "('Paul', 4)")
    assert "wavelet.wavelet_type" not in _codes(project)


def test_stretching_resolution(project):
    assert "stretching.resolution" not in _codes(project, "warning")
    _set(project, "stretching.stretching_max", "0.005")
    assert "stretching.resolution" in _codes(project, "warning")


def test_stretching_range(project):
    assert "stretching.range" not in _codes(project)
    _set(project, "stretching.stretching_max", "0.5")
    assert "stretching.range" in _codes(project, "info")
    assert "stretching.resolution" not in _codes(project)


def test_mwcs_bandwidth(project):
    assert "mwcs.bandwidth" not in _codes(project)       # 0.9 Hz × 12 s
    _set(project, "mwcs.mwcs_wlen", "12")                 # fixed: empty has the floor
    _set(project, "mwcs.freqmin", "0.2")
    _set(project, "mwcs.freqmax", "0.5")                  # K = 3.6
    assert "mwcs.bandwidth" in _codes(project, "warning")
    assert "mwcs.bandwidth" not in _codes(project, "error")
    _set(project, "mwcs.freqmax", "0.3")                  # K = 1.2
    assert "mwcs.bandwidth" in _codes(project, "error")


def test_onebit_broadband(project):
    _set(project, "filter.freqmin", "1")
    _set(project, "filter.freqmax", "5")
    _set(project, "cc.time_norm_before_whiten", "-1")
    # microseism (0.1-0.3 Hz) in the pre-processed band, below the filter band
    assert "cc.normalisation_band" in _codes(project, "warning")
    _set(project, "cc.time_norm_after_whiten", "-1")
    assert "cc.time_norm_twice" in _codes(project, "warning")
    _set(project, "cc.time_norm_before_whiten", "3")
    assert not {"cc.normalisation_band", "cc.time_norm_twice"} & _codes(project)


def test_onebit_broadband_band_with_microseism_is_info(project):
    _set(project, "filter.freqmin", "0.1")
    _set(project, "filter.freqmax", "1")
    _set(project, "preprocess.preprocess_highpass", "0.01")
    _set(project, "cc.time_norm_before_whiten", "-1")
    assert "cc.normalisation_band" in _codes(project, "info")
    assert "cc.normalisation_band" not in _codes(project, "warning")


def test_onebit_single_station(project):
    _set(project, "filter.freqmin", "0.5")
    _set(project, "filter.freqmax", "2")
    _set(project, "filter.AC", "Y")
    _set(project, "cc.components_to_compute_single_station", "ZZ")
    _set(project, "cc.time_norm_before_whiten", "-2")
    assert "cc.normalisation_single" in _codes(project, "warning")
    _set(project, "cc.ramn_eqfilt", "0.5,2")      # RAMN weights from the band
    assert "cc.normalisation_single" not in _codes(project)
    _set(project, "cc.ramn_eqfilt", "")
    _set(project, "cc.time_norm_before_whiten", "3")
    _set(project, "cc.time_norm_after_whiten", "-2")
    assert "cc.normalisation_single" not in _codes(project)


def test_low_clip(project):
    _set(project, "filter.freqmin", "0.5")
    _set(project, "filter.freqmax", "2")
    _set(project, "cc.time_norm_before_whiten", "1")
    assert "cc.time_norm_low" in _codes(project, "info")
    _set(project, "cc.time_norm_before_whiten", "3")
    assert "cc.time_norm_low" not in _codes(project)


def test_pcc_wide_band(project):
    _set(project, "filter.freqmin", "0.1")
    _set(project, "filter.freqmax", "2")
    _set(project, "filter.AC", "Y")
    _set(project, "cc.components_to_compute_single_station", "ZZ")
    assert "cc.pcc_band" in _codes(project, "info")      # AC default: PCC, never whitened
    _set(project, "filter.freqmax", "1")
    assert "cc.pcc_band" not in _codes(project)


def test_pcc_after_brutal_whitening(project):
    # an earthquake is spread over the window before the phase is taken
    assert "cc.pcc_whitening" not in _codes(project)
    _set(project, "cc.cc_type", "PCC")
    assert "cc.pcc_whitening" in _codes(project, "warning")
    _set(project, "cc.whitening_type", "PSD")
    assert "cc.pcc_whitening" not in _codes(project)
    _set(project, "cc.whitening_type", "B")
    _set(project, "cc.whitening", "N")
    assert "cc.pcc_whitening" not in _codes(project)


def test_dtt_window_count(project):
    assert "mwcs_dtt.width" not in _codes(project)          # 30 s, 12 s every 2 s
    _set(project, "mwcs_dtt.dtt_width", "18")
    _set(project, "mwcs.mwcs_step", "4")                     # 2 per side, 4 in all
    assert "mwcs_dtt.width" in _codes(project, "warning")


def test_failed_check_is_reported(project, monkeypatch):
    import msnoise.core.workflow as wf

    def boom(*a, **k):
        raise RuntimeError("broken lineage table")
    monkeypatch.setattr(wf, "get_lineages_to_step_id", boom)
    from msnoise.core.checks import check_project
    msgs = [i.message for i in check_project(project) if i.code == "check.skipped"]
    assert msgs and all("broken lineage table" in m for m in msgs)


def test_unreadable_mov_stack(project):
    from msnoise.msnoise_table_def import Config
    row = project.query(Config).filter_by(category="stack", name="mov_stack").first()
    row.value = "(('1D',),)"          # edited in the database, bypassing set
    project.commit()
    assert "stack.mov_stack" in _codes(project, "error")


def test_check_flags_unresolved_long_periods():
    from types import SimpleNamespace as NS
    from msnoise.core.checks import _rule_psd
    p = NS(_layers={"psd": NS(psd_ppsd_period_limits="(0.01,100)", psd_ppsd_length=3600.0,
                              psd_ppsd_period_smoothing_width_octaves=0.125)})
    codes = [i.code for i in _rule_psd(p, ["psd_1"], {"raw_sr": 20.0})]
    assert "psd.periods_long" in codes
    p._layers["psd"].psd_ppsd_period_limits = "(0.01,50)"
    assert "psd.periods_long" not in [i.code for i in _rule_psd(p, ["psd_1"], {"raw_sr": 20.0})]


def test_single_station_filter_off(project):
    _set(project, "cc.components_to_compute_single_station", "ZZ,ZE")
    _set(project, "filter.AC", "N")
    _set(project, "filter.SC", "N")
    w = _codes(project, "warning")
    assert {"filter.AC_off", "filter.SC_off"} <= w
    _set(project, "filter.AC", "Y")
    _set(project, "filter.SC", "Y")
    assert not {"filter.AC_off", "filter.SC_off"} & _codes(project)


def test_tile_layout_with_in_memory_preprocessing(project):
    _set(project, "cc.output_layout", "tile")
    assert "cc.output_layout_preprocess" not in _codes(project)
    _set(project, "preprocess.preprocess_store", "N")
    assert "cc.output_layout_preprocess" in _codes(project, "warning")


def test_bad_wavelet_type_is_an_error(project):
    _set(project, "wavelet.wavelet_type", "Morlet 6")
    assert "wavelet.wavelet_type" in _codes(project, "error")


def test_subday_mov_stack_needs_keep_all(project):
    _set(project, "cc.keep_all", "N")
    _set(project, "stack.mov_stack", "(('6h','6h'),)")
    assert "stack.mov_stack" in _codes(project, "error")
    _set(project, "cc.keep_all", "Y")
    assert "stack.mov_stack" not in _codes(project, "error")


def test_dvv_step_without_reference(project):
    from msnoise.msnoise_table_def import WorkflowLink, WorkflowStep
    ids = {s.step_name: s.step_id for s in project.query(WorkflowStep)}
    project.query(WorkflowLink).filter(
        WorkflowLink.from_step_id == ids["refstack_1"],
        WorkflowLink.to_step_id == ids["mwcs_1"]).delete()
    project.add(WorkflowLink(from_step_id=ids["stack_1"], to_step_id=ids["mwcs_1"]))
    project.commit()
    assert "workflow.no_reference" in _codes(project, "error")
def test_decimate_non_integer_rate(project):
    import datetime
    from msnoise.msnoise_table_def import DataAvailability, Station
    t = datetime.datetime(2020, 1, 1)
    sta = project.query(Station).filter(Station.used == True).first()  # noqa: E712
    project.add(DataAvailability(net=sta.net, sta=sta.sta, loc="--", chan="HHZ", path="x",
                                 file="f", starttime=t, endtime=t, data_duration=1,
                                 gaps_duration=0, samplerate=125.0, flag="A"))
    project.commit()
    assert "preprocess.decimate" in _codes(project, "error")


def test_file_count_warning(project):
    from msnoise.core import volume as vol
    from msnoise.core.checks import _disk_issues
    from msnoise.core.config import get_params
    est = vol.estimate(project, n_stations=200, days=365)
    assert est["files"] > 1_000_000
    st = vol.project_status(project, get_params(project).global_.output_folder)
    st["estimate"] = est
    assert "global.files" in {i.code for i in _disk_issues(project, None, st=st)}
def test_mixed_coordinates(project):
    from msnoise.msnoise_table_def import Station
    st = project.query(Station).filter(Station.used == True).first()  # noqa: E712
    st.coordinates = "UTM"
    project.commit()
    assert "data.coordinates" in _codes(project, "warning")


def test_dvv_memory_warning(project):
    from msnoise.core import volume as vol
    from msnoise.core.checks import _disk_issues
    from msnoise.core.config import get_params
    small = vol.estimate(project, n_stations=10, days=365)["memory"]
    est = vol.estimate(project, n_stations=1000, days=3650)
    assert est["memory"] > 1000 * small          # pairs x times
    st = vol.project_status(project, get_params(project).global_.output_folder)
    st["estimate"] = est
    assert "global.memory" in {i.code for i in _disk_issues(project, None, st=st)}


def test_corr_duration_not_longer_than_twice_maxlag(project):
    assert "cc.maxlag" not in _codes(project, "error")
    _set(project, "cc.corr_duration", "120")
    _set(project, "cc.maxlag", "60")              # every window skipped by s03
    assert "cc.maxlag" in _codes(project, "error")
    _set(project, "cc.maxlag", "50")
    assert "cc.maxlag" not in _codes(project, "error")


def test_remote_source_read_by_several_steps(project):
    from msnoise.core.stations import update_data_source
    from msnoise.msnoise_table_def import WorkflowStep
    cats = {s.category for s in project.query(WorkflowStep).all() if s.is_active}
    assert {"preprocess", "psd"} <= cats
    assert "data.fetch" not in _codes(project)
    update_data_source(project, 1, uri="fdsn://https://eida.orfeus-eu.org")
    assert "data.fetch" in _codes(project, "warning")
    _set(project, "global.fdsn_keep_raw", "Y")
    assert "data.fetch" not in _codes(project)


def _issues(db, code):
    from msnoise.core.checks import check_project
    return [i for i in check_project(db) if i.code == code]


def test_obs_clean_band_overlaps_z_horizontal(project):
    code = "preprocess.obs_clean_band"
    _set(project, "preprocess.obs_clean", "Y")
    _set(project, "filter.freqmin", "0.05")
    _set(project, "filter.freqmax", "0.3")
    _set(project, "cc.components_to_compute", "ZZ")
    assert not _issues(project, code)                         # ZZ only: fine
    _set(project, "cc.components_to_compute", "ZZ,ZE,ZN")     # between stations: info
    assert {i.level for i in _issues(project, code)} == {"info"}
    _set(project, "cc.components_to_compute_single_station", "ZE")
    assert "warning" in {i.level for i in _issues(project, code)}
    _set(project, "preprocess.obs_clean_fmax_tilt", "0.045")  # 1.2 x 0.045 > 0.05
    assert _issues(project, code)
    _set(project, "preprocess.obs_clean_fmax_tilt", "0.04")   # 0.048 < 0.05
    assert not _issues(project, code)
    _set(project, "preprocess.obs_clean", "N")
    assert not _issues(project, code)


def test_obs_clean_band_pressure_uses_station_depth(project):
    from msnoise.msnoise_table_def import declare_tables
    code = "preprocess.obs_clean_band"
    Station = declare_tables().Station
    _set(project, "preprocess.obs_clean", "Y")
    _set(project, "preprocess.obs_clean_fmax_tilt", "0.01")
    _set(project, "cc.components_to_compute", "ZZ,ZH")
    _set(project, "filter.freqmin", "0.05")
    _set(project, "filter.freqmax", "0.3")
    stas = project.query(Station).filter(Station.used == True).all()  # noqa: E712
    for s in stas:
        s.altitude = -4000.0                                  # cut-off ~0.03 Hz
    project.commit()
    assert not _issues(project, code)
    stas[0].altitude = -100.0                                 # shelf: ~0.19 Hz
    project.commit()
    assert _issues(project, code)
    _set(project, "preprocess.obs_clean_fmax_compliance", "0.04")
    assert not _issues(project, code)
