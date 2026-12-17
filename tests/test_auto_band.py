"""Empty dv/v band parameters follow the filter band (msnoise.params.AUTO_BANDS)."""
import pytest


def _params(project, step_name):
    from msnoise.core.config import get_params, get_merged_params_for_lineage
    from msnoise.core.workflow import get_lineages_to_step_id
    from msnoise.msnoise_table_def import WorkflowStep
    st = project.query(WorkflowStep).filter_by(step_name=step_name).one()
    path = get_lineages_to_step_id(project, st.step_id, include_self=True)[0]
    return get_merged_params_for_lineage(project, get_params(project), {}, path)[2]


def _set(project, cat, n, name, value):
    from msnoise.core.config import set_config_value
    set_config_value(project, cat, n, name, value)


def test_resolve_chain():
    from obspy.core import AttribDict
    from msnoise.params import resolve_auto_bands
    layers = {"filter": AttribDict(freqmin=1.0, freqmax=2.0),
              "mwcs": AttribDict(freqmin=None, freqmax=1.5),
              "wavelet": AttribDict(wct_freqmin=0.0, wct_freqmax=None),
              "wavelet_dtt": AttribDict(wct_dtt_freqmin=None, wct_dtt_freqmax=None),
              "wavelet_dtt_dvv": AttribDict(dvv_freqmin=None, dvv_freqmax=1.8)}
    done = resolve_auto_bands(layers)
    assert (layers["mwcs"].freqmin, layers["mwcs"].freqmax) == (1.0, 1.5)
    assert (layers["wavelet"].wct_freqmin, layers["wavelet"].wct_freqmax) == (1.0, 2.0)
    assert layers["wavelet_dtt"].wct_dtt_freqmax == 2.0
    assert (layers["wavelet_dtt_dvv"].dvv_freqmin, layers["wavelet_dtt_dvv"].dvv_freqmax) == (1.0, 1.8)
    assert "mwcs.freqmax" not in done and done["mwcs.freqmin"] == "filter.freqmin"


def test_filter_change_reaches_the_dvv_steps(project):
    from msnoise.core.checks import check_project
    for cat, lo, hi in (("mwcs", "freqmin", "freqmax"), ("wavelet", "wct_freqmin", "wct_freqmax"),
                        ("wavelet_dtt", "wct_dtt_freqmin", "wct_dtt_freqmax")):
        _set(project, cat, 1, lo, "")
        _set(project, cat, 1, hi, "")
    _set(project, "filter", 1, "freqmin", "0.5")
    _set(project, "filter", 1, "freqmax", "2.0")
    p = _params(project, "mwcs_1")
    assert (p.mwcs.freqmin, p.mwcs.freqmax) == (0.5, 2.0)
    p = _params(project, "wavelet_dtt_1")
    assert (p.wavelet.wct_freqmin, p.wavelet_dtt.wct_dtt_freqmax) == (0.5, 2.0)
    codes = {i.code for i in check_project(project)}
    assert "mwcs.band_fixed" not in codes and "mwcs.band" not in codes


def test_fixed_band_info_and_follow(project):
    from msnoise.core.actions import follow_filter_band
    from msnoise.core.checks import check_project
    from msnoise.core.config import get_config
    _set(project, "mwcs", 1, "freqmin", "0.2")
    _set(project, "mwcs", 1, "freqmax", "0.8")
    assert "mwcs.band_fixed" in {i.code for i in check_project(project)}
    changed = follow_filter_band(project, ["filter_1"])
    assert "mwcs_1" in changed
    assert get_config(project, "freqmin", category="mwcs", set_number=1) in ("", None)
    assert "mwcs.band_fixed" not in {i.code for i in check_project(project)}
    assert follow_filter_band(project, ["mwcs_1"]) == []
    with pytest.raises(ValueError):
        follow_filter_band(project, ["nope_9"])


def test_add_band_keeps_auto(project):
    from msnoise.core.actions import add_frequency_band, follow_filter_band
    from msnoise.core.config import get_config
    follow_filter_band(project, ["filter_1"])
    names = add_frequency_band(project, 2.0, 4.0)
    n = int(names["mwcs_1"].rsplit("_", 1)[1])
    assert get_config(project, "freqmin", category="mwcs", set_number=n) in ("", None)
    p = _params(project, names["mwcs_1"])
    assert (p.mwcs.freqmin, p.mwcs.freqmax) == (2.0, 4.0)


def test_follow_band_web_and_cli(project):
    import msnoise.msnoise_admin as adm
    from click.testing import CliRunner
    from msnoise.core.config import get_config
    from msnoise.scripts.msnoise import cli
    app = adm.get_app()
    app.config.update(TESTING=True, CSRF_ENABLED=False)
    c = app.test_client()
    _set(project, "mwcs", 1, "freqmin", "0.2")
    r = c.get("/step/mwcs_1")
    assert b"Follow the filter band" in r.data
    assert c.post("/step/mwcs_1/follow-band").status_code == 302
    project.expire_all()
    assert get_config(project, "freqmin", category="mwcs", set_number=1) in ("", None)
    r = c.get("/step/mwcs_1")
    assert b"follows the band before it" in r.data and b"from filter_1" in r.data
    assert b"Make them all follow this band" in c.get("/step/filter_1").data
    _set(project, "wavelet", 1, "wct_freqmin", "0.3")
    res = CliRunner().invoke(cli, ["config", "follow-band", "filter_1"], obj={})
    assert res.exit_code == 0 and "wavelet_1" in res.output
