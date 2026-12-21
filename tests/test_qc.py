"""Window quality control: msnoise.core.qc and MSNoiseResult.get_window_power."""
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from msnoise.core.io import xr_save_ccf_all, xr_save_psd
from msnoise.core.qc import daily_summary, flag_windows
from msnoise.results import MSNoiseResult

STA = "XX.AAA.--"
DAYS = ["2016-01-04", "2016-01-05", "2016-01-06"]
FS, MAXLAG = 20.0, 5.0


def _power_table():
    t = pd.date_range("2017-01-01", periods=20 * 144, freq="10min")
    rng = np.random.default_rng(0)
    p = pd.DataFrame(np.exp(rng.normal(0, 0.2, (len(t), 3))), index=t,
                     columns=["ZZ", "EE", "NN"])
    p.iloc[100, 1] *= 50                                 # transient on EE
    p.loc["2017-01-10", "ZZ"] *= 1e10                    # a whole day wrong (Poás 2017)
    p.loc["2017-01-15", "NN"] *= 1e-4                    # a dead channel
    return p


def test_flag_windows_three_kinds():
    flags = flag_windows(_power_table())
    kinds = flags.groupby(["component", "reason"]).size()
    assert kinds[("EE", "transient")] == 1
    assert kinds[("ZZ", "loud period")] == 144           # the day median would miss it
    assert kinds[("NN", "quiet period")] == 144
    assert ("ZZ", "transient") not in kinds.index


def test_daily_summary_order():
    p = _power_table()
    days = daily_summary(p, flag_windows(p))
    assert list(days.index[:2]) == [pd.Timestamp("2017-01-10"), pd.Timestamp("2017-01-15")]
    assert days.loc["2017-01-10", "flagged"] == 144
    assert days.loc["2017-01-10", "windows"] == 144
    empty = daily_summary(p, flag_windows(p, k_day=1e9, k_all=1e20))
    assert empty.empty


def _ac(x, m):
    full = np.correlate(x, x, "full") / len(x)
    c = len(x) - 1
    return full[c - m:c + m + 1]


@pytest.fixture(scope="module")
def project(tmp_path_factory):
    root = str(tmp_path_factory.mktemp("qc"))
    rng = np.random.default_rng(2)
    m = int(MAXLAG * FS)
    taxis = np.arange(-m, m + 1) / FS
    for day in DAYS:
        times = pd.date_range(day, periods=24, freq="1h")
        ends = times + pd.Timedelta("1h")          # CCF files: window ends
        for comp in ("ZZ", "EE", "NN"):
            acs = np.array([_ac(rng.standard_normal(600), m) for _ in times])
            if comp == "NN" and day == DAYS[1]:
                acs[5] *= 1e3                            # a burst on N
            xr_save_ccf_all(root, ["preprocess_1", "cc_1"], "filter_1", STA, STA, comp,
                            day, ends, taxis, acs)
        periods = 1 / np.geomspace(0.2, 9, 40)
        for c in "ZEN":
            db = np.full((len(times), periods.size), -100.0)
            if c == "Z" and day == DAYS[2]:
                db[:] += 40.0                            # Z 10⁴ louder all day
            ds = xr.Dataset({"PSD": (("times", "periods"), db)},
                            coords={"times": times, "periods": periods})
            xr_save_psd(root, [], "psd_1", f"XX.AAA..HH{c}", day, ds)
    return root


def _res(root, names):
    params = SimpleNamespace(cc=SimpleNamespace(
        cc_sampling_rate=FS, maxlag=MAXLAG, corr_duration=3600.0,
        cc_type_single_station_AC="CC", time_norm_before_whiten=0.0,
        time_norm_after_whiten=0.0, cc_normalisation="NO"))
    return MSNoiseResult._from_folder(names, root, lambda n: params)


def test_window_power_ac(project):
    r = _res(project, ["preprocess_1", "cc_1", "filter_1"])
    p = r.get_window_power(STA, method="ac")
    assert list(p.columns) == ["ZZ", "EE", "NN"] and len(p) == 72
    flags = flag_windows(p)
    hit = flags[flags["reason"] == "transient"]
    assert len(hit) == 1 and hit["component"].iloc[0] == "NN"
    assert hit["time"].iloc[0] == pd.Timestamp(DAYS[1]) + pd.Timedelta("5h")


def test_window_power_psd(project):
    r = _res(project, ["psd_1"])
    p = r.get_window_power("XX.AAA.--", method="psd", fmin=1, fmax=5)
    assert p.shape == (72, 3)
    flags = flag_windows(p)
    loud = flags[flags["reason"] == "loud period"]
    assert set(loud["component"]) == {"XX.AAA..HHZ"}
    assert len(loud) == 24
    with pytest.raises(ValueError):
        r.get_window_power(STA, method="fft")


def test_flag_windows_daily_cycle_is_not_transient():
    """A ×10 day/night cycle: no transient flags by day (former k × day-median
    rule flagged about a third of the daytime windows); a ×20 spike is."""
    import numpy as np
    import pandas as pd
    from msnoise.core.qc import flag_windows
    rng = np.random.default_rng(3)
    t = pd.date_range("2020-01-01", periods=48 * 20, freq="30min")
    h = t.hour + t.minute / 60
    lp = np.log(10) / 2 * np.cos(2 * np.pi * (h - 14) / 24) + 0.3 * rng.standard_normal(len(t))
    p = pd.DataFrame({"Z": np.exp(lp)}, index=t)
    p.iloc[100, 0] *= 20
    f = flag_windows(p)
    tr = f[f.reason == "transient"]
    assert t[100] in set(tr.time) and len(tr) <= 0.05 * len(t)


def test_window_power_ac_refuses_normalised_autocorrelations(project):
    """PCC (the default) gives every window the power 1: nothing to flag."""
    r = _res(project, ["preprocess_1", "cc_1", "filter_1"])
    r.params.cc.cc_type_single_station_AC = "PCC"
    with pytest.raises(ValueError, match="method='psd'"):
        r.get_window_power(STA, method="ac")


def test_rms_plot_unit_follows_the_files():
    from msnoise.plots.psd_rms import display_unit
    df = pd.DataFrame({"1.0-5.0": [1.0]})
    for unit, expected in (("m", (1e9, "nm")), ("m/s", (1e9, "nm/s")), ("counts", (1.0, "counts"))):
        df.attrs["rms_unit"] = unit
        assert display_unit({"a": df}) == expected
    assert display_unit({"a": df}, 2.0, "x") == (2.0, "x")
