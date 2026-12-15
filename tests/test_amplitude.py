"""Amplitude step: envelopes, distributions, noise classes, jobs, API."""
import datetime

import numpy as np
import pytest

from msnoise.core import amplitude as amp


FS = 100.0
DAY0 = 1_560_988_800.0          # 2019-06-20T00:00:00Z


def _gauss(n, seed=0):
    return np.random.default_rng(seed).standard_normal(n)


# pure functions

def test_window_stats_match_numpy_percentiles():
    w = _gauss(3 * 60000).reshape(3, -1)
    r = amp.window_stats(w)
    p = np.percentile(w, amp.PERCENTILES, axis=1)
    np.testing.assert_allclose(r["I68"], p[3] - p[2])
    np.testing.assert_allclose(r["I95"], p[4] - p[1])
    np.testing.assert_allclose(r["I99"], p[5] - p[0])
    np.testing.assert_allclose(r["pf"], (p[5] - p[0]) / (p[4] - p[1]))
    np.testing.assert_allclose(r["P84STD"], p[3] / w.std(axis=1, ddof=1))


def test_classes_gaussian_transients_asymmetric():
    n = 1_440_000                                   # 4 h at 100 Hz, as the paper
    g = _gauss(n)
    spikes = g.copy()
    spikes[::300] += 20.0                           # positive and negative spikes:
    spikes[150::300] -= 20.0                        # symmetric, heavy tails
    skew = np.random.default_rng(1).gamma(2.0, size=n) - 2.0
    s = amp.window_stats(np.stack([g, spikes, skew]))
    cls = amp.classify(s)
    assert cls[0] == 1                              # NC1 Gaussian
    assert cls[1] == 4                              # NC4 transients
    assert cls[2] == 6                              # NC6 asymmetric


def test_classes_negative_kurtosis_and_nodata():
    t = np.arange(600_000) / FS
    sine = np.sin(2 * np.pi * 1.37 * t)             # bimodal: pf < 1.4
    s = amp.window_stats(sine[None])
    assert amp.classify(s)[0] == 5
    nan = {k: np.array([np.nan]) for k in amp.STAT_VARS}
    assert amp.classify(nan)[0] == -1


def test_corrupt_classes_only_in_velocity():
    z = np.zeros((1, 60000))
    z[0, ::7] = 1e-12
    s = amp.window_stats(z)
    assert amp.classify(s, units="m/s")[0] in (10, 11)
    assert amp.classify(s, units="counts")[0] == 10     # I68 = 0: a zero trace in any unit
    tiny = amp.window_stats(1e-3 * _gauss(60000)[None])
    assert amp.classify(tiny, units="counts")[0] not in (10, 11)   # amplitude tests: m/s only
    quiet = amp.window_stats(0.6e-9 * _gauss(60000)[None])         # NLNM level, I68 ≈ 1.2 nm/s
    assert amp.classify(quiet, units="m/s")[0] == 11
    assert amp.classify(quiet, units="m/s", amplitudes=(1e-5, 0.1, 1e6))[0] in (1, 2)
    big = _gauss(60000)[None] * 1.0                 # ~1 m/s: clipping-level amplitudes
    assert amp.classify(amp.window_stats(big), units="m/s")[0] == 12


def test_envelope_of_sine_is_its_amplitude():
    t = np.arange(int(86400 * FS)) / FS
    x = 3.0 * np.sin(2 * np.pi * np.sqrt(5.0) * t)   # band centre: gain 1
    env = amp.envelope_day([(DAY0, FS, x)], DAY0, [(1.0, 5.0)], rate=1.0)
    e = amp.edge_seconds([(1.0, 5.0)])
    valid = env[0][np.isfinite(env[0])]
    assert env.shape == (1, 86400)
    np.testing.assert_allclose(valid, 3.0, rtol=2e-3)
    assert np.isnan(env[0, : int(e)]).all() and np.isnan(env[0, -int(e):]).all()
    assert np.isfinite(env[0, int(e) + 1: -int(e) - 1]).all()


@pytest.mark.parametrize("agg", ["mean", "median", "max"])
def test_envelope_agg_modes(agg):
    t = np.arange(int(3600 * FS)) / FS
    x = np.sin(2 * np.pi * np.sqrt(5.0) * t)
    env = amp.envelope_day([(DAY0, FS, x)], DAY0, [(1.0, 5.0)], rate=0.1, agg=agg)
    v = env[0][np.isfinite(env[0])]
    assert v.size and np.allclose(v, 1.0, rtol=1e-2)


def test_grid_from_midnight_and_gaps():
    """A segment starting 0.37 s after midnight and a gap: blocks on the 00:00 grid."""
    n = int(43200 * FS)
    a = _gauss(n)
    b = _gauss(n, 1)
    segs = [(DAY0 + 0.37, FS, a), (DAY0 + 50000.0, FS, b)]
    env = amp.envelope_day(segs, DAY0, [(1.0, 5.0)], rate=1.0)[0]
    e = amp.edge_seconds([(1.0, 5.0)])
    # first valid block: first full second after start + edge
    first = int(np.ceil(0.37 + e))
    assert np.isnan(env[first - 1]) and np.isfinite(env[first])
    # gap between 43200.37 and 50000: NaN, plus the edges
    assert np.isnan(env[int(43200.37 - e) + 1: int(50000 + e)]).all()
    assert np.isfinite(env[int(50000 + e) + 1])


def test_taper_edges_do_not_bias_distribution():
    """Windows touching the tapered ends are NaN; the others are not biased."""
    x = _gauss(int(86400 * FS))
    st, cls = amp.distribution_day([(DAY0, FS, x)], DAY0, [(1.0, 20.0)], window=600.0)
    assert cls.shape == (1, 144)
    assert cls[0, 0] == -1 and cls[0, -1] == -1        # edge windows
    mid = st["I68"][0, 1:-1]
    assert np.isfinite(mid).all()
    assert mid.std() / mid.mean() < 0.02               # no amplitude decrease near the edges


def test_parse_bands():
    assert amp.parse_bands("[(1, 5), (8, 16)]") == [(1.0, 5.0), (8.0, 16.0)]
    assert amp.parse_bands("(1, 50)") == [(1.0, 50.0)]
    with pytest.raises(ValueError):
        amp.parse_bands("[(5, 1)]")


# workflow

def test_amplitude_is_opt_in(project):
    from msnoise.core.workflow import (get_workflow_steps, OPT_IN_CATEGORIES,
                                       add_step_like, get_workflow_chains)
    from msnoise.core.config import create_config_set
    db = project
    assert "amplitude" in OPT_IN_CATEGORIES
    assert "amplitude" in get_workflow_chains()["global"]["next_steps"]
    assert not [s for s in get_workflow_steps(db) if s.category == "amplitude"]
    n = create_config_set(db, "amplitude")
    add_step_like(db, "amplitude", n)
    step = next(s for s in get_workflow_steps(db) if s.category == "amplitude")
    from msnoise.msnoise_table_def import declare_tables
    T = declare_tables()
    links = db.query(T.WorkflowLink).filter(T.WorkflowLink.to_step_id == step.step_id).all()
    parents = {db.get(T.WorkflowStep, l.from_step_id).category for l in links}
    assert parents == {"global"}


def _sds_day(root, net, sta, cha, day, data, fs=FS):
    from obspy import Trace, UTCDateTime
    t = Trace(data.astype(np.float32))
    t.stats.update(dict(network=net, station=sta, location="", channel=cha,
                        sampling_rate=fs, starttime=UTCDateTime(day)))
    d = UTCDateTime(day)
    fn = root / f"{d.year}" / net / sta / f"{cha}.D" / f"{net}.{sta}..{cha}.D.{d.year}.{d.julday:03d}"
    fn.parent.mkdir(parents=True, exist_ok=True)
    t.write(str(fn), format="MSEED")


def test_end_to_end_and_api(project, tmp_path):
    """Two stations, two days: files on the grid, API read-back, SARA."""
    from click.testing import CliRunner
    from msnoise.scripts.msnoise import cli
    from msnoise.core.config import update_config
    from msnoise.results import MSNoiseResult
    db = project
    sds = tmp_path / "SDS"
    rng = np.random.default_rng(3)
    for day in ("2019-06-20", "2019-06-21"):
        base = rng.standard_normal(int(86400 * FS))
        _sds_day(sds, "XX", "AAA", "HHZ", day, base)
        _sds_day(sds, "XX", "BBB", "HHZ", day, 3.0 * base)
    update_config(db, "startdate", "2019-06-20", category="global", set_number=1)
    update_config(db, "enddate", "2019-06-21", category="global", set_number=1)
    db.commit()
    r = CliRunner()
    out = r.invoke(cli, ["config", "create-set", "amplitude"], obj={})
    assert out.exit_code == 0, out.output
    for k, v in (("amp_envelope_bands", "[(1.0, 5.0), (5.0, 15.0)]"), ("amp_stats_bands", "[(1.0, 20.0)]"),
                 ("amp_envelope_rate", "0.1")):
        out = r.invoke(cli, ["config", "set", f"amplitude.1.{k}", v], obj={})
        assert out.exit_code == 0, out.output
    out = r.invoke(cli, ["scan-archive", "--init"], obj={})
    assert out.exit_code == 0, out.output
    out = r.invoke(cli, ["db", "update-loc-chan"], obj={})
    assert out.exit_code == 0, out.output
    out = r.invoke(cli, ["new-jobs", "--init"], obj={})
    assert out.exit_code == 0, out.output
    out = r.invoke(cli, ["stats", "compute-amplitude"], obj={})
    assert out.exit_code == 0, out.output

    from msnoise.core.workflow import get_workflow_steps
    from msnoise.msnoise_table_def import declare_tables
    Job = declare_tables().Job
    db.expire_all()
    step = next(s for s in get_workflow_steps(db) if s.category == "amplitude")
    flags = sorted(f for (f,) in db.query(Job.flag).filter(Job.step_id == step.step_id))
    assert flags == ["D"] * 4

    res = MSNoiseResult.from_ids(db, amplitude=1)
    env = res.get_envelope("XX.AAA..HHZ")
    assert env is not None and env["ENV"].shape == (2, 2 * 8640)
    assert str(env.times.values[0])[:19] == "2019-06-20T00:00:00"
    # day boundary: the neighbour day is read, midnight is not a segment edge
    i = 8640
    assert np.isfinite(env["ENV"].values[0, i - 1: i + 1]).all()
    st = res.get_amplitude_stats("XX.AAA..HHZ", start="2019-06-21")
    assert st["noise_class"].dtype == np.int8 and st.sizes["times"] == 144
    assert (st["noise_class"].values[0, 1:-1] == 1).mean() > 0.5
    sara = res.get_sara_ratio("XX.BBB..HHZ", "XX.AAA..HHZ", "1-5", normalise=None)
    np.testing.assert_allclose(np.nanmedian(sara.values), 3.0, rtol=1e-3)
    sara_n = res.get_sara_ratio("XX.BBB..HHZ", "XX.AAA..HHZ", "1-5")
    np.testing.assert_allclose(np.nanmedian(sara_n.values), 1.0, rtol=1e-3)

    # readers computed from the envelopes
    rsam = res.get_rsam("XX.AAA..HHZ", "1-5", window="10min")
    assert rsam.sizes["times"] == 2 * 144 and rsam.name == "RSAM"
    assert str(rsam.times.values[1])[:19] == "2019-06-20T00:10:00"   # window start
    env1 = env["ENV"].sel(band="1-5").values[60:120]                 # 10 s blocks
    np.testing.assert_allclose(rsam.values[1], np.nanmean(env1), rtol=1e-5)
    ssam = res.get_ssam("XX.AAA..HHZ", window="1h")
    assert ssam.dims == ("band", "times") and ssam.shape == (2, 48)
    assert res.params.amplitude.amp_envelope_integrate is False
    with pytest.warns(UserWarning, match="not displacement"):   # velocity envelopes
        dsar = res.get_dsar("XX.AAA..HHZ", "1-5", "5-15")
    assert dsar.name == "DSAR" and 0.5 < float(dsar.median()) < 0.8   # ~sqrt(4/10), white noise
    daily = dsar.resample(times="1D").median()
    assert daily.sizes["times"] == 2
    sara_w = res.get_sara_ratio("XX.BBB..HHZ", "XX.AAA..HHZ", "1-5", normalise=None,
                                window="10min")
    assert sara_w.sizes["times"] == 2 * 144
    np.testing.assert_allclose(np.nanmedian(sara_w.values), 3.0, rtol=1e-3)
    frac = res.get_noise_class_counts("XX.AAA..HHZ")
    assert len(frac) == 2 and np.allclose(frac.sum(axis=1), 1.0)
    assert "NC1 Gaussian" in frac.columns

    # plots
    import matplotlib
    matplotlib.use("Agg")
    from msnoise.plots import amplitude as pa
    fig = pa.main("XX.AAA..HHZ", outfile=str(tmp_path / "amp.png"))
    assert fig is not None and (tmp_path / "amp.png").stat().st_size > 10000
    assert len(fig.axes) == 3
    fig = pa.main_sara("XX.BBB..HHZ", "XX.AAA..HHZ", "1-5", outfile=str(tmp_path / "sara.png"))
    assert fig is not None and (tmp_path / "sara.png").is_file()
    assert pa.main("XX.ZZZ..HHZ") is None
    out = r.invoke(cli, ["stats", "plot-amplitude", "XX.AAA..HHZ", "-t", "classes",
                         "--no-show", "-o", str(tmp_path / "c.png")], obj={})
    assert out.exit_code == 0 and (tmp_path / "c.png").is_file(), out.output
    out = r.invoke(cli, ["stats", "plot-sara", "XX.BBB..HHZ", "XX.AAA..HHZ", "--band", "1-5",
                         "--normalise", "none", "--no-show", "-o", str(tmp_path / "s.png")],
                   obj={})
    assert out.exit_code == 0 and (tmp_path / "s.png").is_file(), out.output


def test_integrated_envelope_is_displacement():
    """Integrated envelope of a sine: amplitude / (2 pi f)."""
    f = np.sqrt(5.0)
    t = np.arange(int(3600 * FS)) / FS
    x = 2.0 * np.sin(2 * np.pi * f * t)
    env = amp.envelope_day([(DAY0, FS, x)], DAY0, [(1.0, 5.0)], rate=0.1, integrate=True)
    v = env[0][np.isfinite(env[0])]
    np.testing.assert_allclose(v, 2.0 / (2 * np.pi * f), rtol=2e-2)


def test_config_check_rule():
    from msnoise.core.checks import _rule_amplitude
    from obspy.core.util import AttribDict

    class P:
        _layers = {"amplitude": AttribDict(amp_envelope_bands="[(1, 5), (8, 60)]",
                                           amp_stats_bands="[(5, 1)]",
                                           amp_stats_window=700.0)}
    out = _rule_amplitude(P(), ["global", "amplitude_1"], {"raw_sr": 100.0})
    codes = sorted(i.code for i in out)
    assert codes == ["amplitude.bands", "amplitude.nyquist", "amplitude.window"]

    class Q:
        _layers = {"amplitude": AttribDict(amp_envelope_bands="[(1, 5)]",
                                           amp_stats_bands="[(1, 15)]", amp_stats_window=600.0,
                                           amp_remove_response="N",
                                           amp_envelope_integrate="Y")}
    out = _rule_amplitude(Q(), ["global", "amplitude_1"], {"raw_sr": 40.0})
    assert [i.code for i in out] == ["amplitude.integrate"]
    Q._layers["amplitude"].update(dict(amp_remove_response="Y",
                                       amp_response_prefilt="(0.005, 0.006, 45, 50)"))
    out = _rule_amplitude(Q(), ["global", "amplitude_1"], {"raw_sr": 40.0})
    assert [i.code for i in out] == ["amplitude.prefilt"]


def test_web_preview():
    from msnoise.web.previews import preview_amplitude
    from obspy.core.util import AttribDict

    class P:
        _layers = {"amplitude": AttribDict(amp_envelope_bands="[(1, 5), (8, 16)]",
                                           amp_stats_bands="[(1, 50)]",
                                           amp_stats_window=600.0, amp_filter_order=2)}
    figs = preview_amplitude(P(), {"raw_sampling_rate": 100.0})
    assert len(figs) == 1 and len(figs[0]["data"]) == 3 and "144 stats windows" in str(figs[0])


def test_config_rule_stats_neff():
    from types import SimpleNamespace
    from msnoise.core.checks import _rule_amplitude
    lay = SimpleNamespace(amp_stats_bands="[(0.1, 1.0)]", amp_stats_window=600.0,
                          amp_envelope_bands="[(1.0, 5.0)]", amp_compute_stats="Y")
    p = SimpleNamespace(_layers=dict(amplitude=lay))
    codes = [i.code for i in _rule_amplitude(p, ["amplitude_1"], {"raw_sr": 100.0})]
    assert "amplitude.stats_neff" in codes
    lay.amp_stats_bands = "[(1.0, 50.0)]"
    codes = [i.code for i in _rule_amplitude(p, ["amplitude_1"], {"raw_sr": 100.0})]
    assert "amplitude.stats_neff" not in codes
@pytest.mark.parametrize("f, fs", [(12.0, 100.0), (15.0, 40.0), (6.0, 50.0)])
def test_integration_is_exact(f, fs):
    """Velocity sine → displacement amplitude A/(2πf): exact, where the former
    cumulative sum was θ/sin θ too high (+27 % at 15 Hz, 40 Hz data)."""
    t = np.arange(int(3600 * fs)) / fs
    x = 1e-6 * np.sin(2 * np.pi * f * t)
    y = amp.integrate_spectral(x, fs)
    k = slice(int(60 * fs), -int(60 * fs))
    a = np.sqrt(2) * np.std(y[k])
    assert a == pytest.approx(1e-6 / (2 * np.pi * f), rel=2e-3)


def test_envelope_day_integrated_dsar_ratio():
    """Integrated envelopes of white velocity noise: the high/low band ratio
    follows the exact 1/f displacement spectrum."""
    rng = np.random.default_rng(5)
    fs = 40.0
    x = rng.standard_normal(int(86400 * fs))
    env = amp.envelope_day([(DAY0, fs, x)], DAY0, [(4.5, 8.0), (8.0, 16.0)], rate=1 / 600,
                           integrate=True)
    ratio = np.nanmedian(env[0] / env[1])
    # band rms of 1/f displacement: √(1/f1 − 1/f2)
    expect = np.sqrt((1 / 4.5 - 1 / 8.0) / (1 / 8.0 - 1 / 16.0))
    assert ratio == pytest.approx(expect, rel=0.03)
