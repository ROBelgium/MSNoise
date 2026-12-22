"""Empty parameters in seconds follow the band (msnoise.params.AUTO_SECONDS)."""
import pytest

from test_auto_band import _params, _set


def test_resolve_seconds():
    from obspy.core import AttribDict
    from msnoise.params import resolve_auto_seconds
    layers = {"filter": AttribDict(freqmin=1.0, freqmax=2.0),
              "mwcs": AttribDict(freqmin=1.0, freqmax=2.0, mwcs_wlen=None,
                                 mwcs_step=None, mwcs_whiten_mute=0.0),
              "mwcs_dtt": AttribDict(dtt_width=None, dtt_ac_minlag=None),
              "stretching": AttribDict(stretching_width=None, stretching_ac_minlag=None)}
    done = resolve_auto_seconds(layers)
    m = layers["mwcs"]
    assert m.mwcs_wlen == 5.0                     # floor 5 / (2 - 1), not 4
    assert m.mwcs_step == 0.833 and m.mwcs_whiten_mute == 0.0   # 0 is kept
    assert layers["mwcs_dtt"].dtt_width == 20.0
    assert layers["mwcs_dtt"].dtt_ac_minlag == 2.0
    assert layers["stretching"].stretching_width == 20.0
    assert layers["stretching"].stretching_ac_minlag == 2.0
    assert done["mwcs.mwcs_wlen"] == "mwcs.freqmin" and "mwcs.mwcs_whiten_mute" not in done


def test_defaults_unchanged_at_default_band(project):
    p = _params(project, "mwcs_dtt_1")
    assert (p.mwcs.mwcs_wlen, p.mwcs.mwcs_step, p.mwcs_dtt.dtt_width,
            p.mwcs_dtt.dtt_ac_minlag, p.mwcs.mwcs_whiten_mute) == (12.0, 2.0, 30.0, 5.0, 5.0)


def test_filter_change_scales_seconds(project):
    from msnoise.core.checks import check_project
    _set(project, "filter", 1, "freqmin", "0.5")
    _set(project, "filter", 1, "freqmax", "4")
    p = _params(project, "mwcs_dtt_1")
    assert p.mwcs.mwcs_wlen == 6.0 and p.mwcs_dtt.dtt_width == 30.0
    assert _params(project, "stretching_1").stretching.stretching_width == 30.0
    _set(project, "mwcs", 1, "mwcs_wlen", "15")   # explicit wins
    assert _params(project, "mwcs_dtt_1").mwcs.mwcs_wlen == 15.0
    assert _params(project, "mwcs_dtt_1").mwcs_dtt.dtt_width == 37.5
    assert [i for i in check_project(project) if i.level == "error"] == []


@pytest.mark.parametrize("fmin, wlen, width, start", [
    (0.02, 60, 150, 25), (0.1, 12, 30, 5), (0.5, 6, 30, 4), (1, 4, 20, 2), (2, 3, 15, 1),
    (4, 1.5, 7.5, 0.5)])
def test_table_of_the_guide(fmin, wlen, width, start):
    """The same values as the table 'Parameters in seconds, per band'."""
    from msnoise.params import _AC_START, _WIDTH, _WLEN, _at_band
    got = [_at_band(t, fmin) for t in (_WLEN, _WIDTH, _AC_START)]
    assert got == pytest.approx([wlen, width, start])
    assert _at_band(_WLEN, 0.2) == pytest.approx(12 * 0.5 ** (0.4307 * 1), rel=0.01)


def test_single_station_start_is_the_same_for_the_three_methods(project):
    _set(project, "filter", 1, "freqmin", "2")
    _set(project, "filter", 1, "freqmax", "8")
    assert _params(project, "mwcs_dtt_1").mwcs_dtt.dtt_ac_minlag == 1.0
    assert _params(project, "stretching_1").stretching.stretching_ac_minlag == 1.0
    assert _params(project, "wavelet_dtt_1").wavelet_dtt.wct_ac_minlag == 1.0


def test_web_placeholder(project):
    import msnoise.msnoise_admin as adm
    app = adm.get_app()
    app.config.update(TESTING=True, CSRF_ENABLED=False)
    r = app.test_client().get("/step/mwcs_1")
    assert b"empty: 12 s, scaled to mwcs_1 freqmin" in r.data
