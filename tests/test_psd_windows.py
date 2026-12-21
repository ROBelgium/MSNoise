"""PSD step: windows of a day, gaps, and the top of the RMS bands."""
import glob

import numpy as np
import pytest
import xarray as xr
from obspy import Stream, Trace, UTCDateTime

from msnoise.core.signal import PSD_NYQUIST_SHARE, psd_df_rms, psd_top_frequency

T0 = UTCDateTime("2025-01-01")


def _sds(root, x, fs, keep=None):
    tr = Trace(x.astype(np.int32), header=dict(network="SY", station="AAA", location="00",
                                               channel="HHZ", sampling_rate=fs, starttime=T0))
    d = root / "2025" / "SY" / "AAA" / "HHZ.D"
    d.mkdir(parents=True, exist_ok=True)
    parts = [tr] if keep is None else [tr.slice(T0 + a, T0 + b) for a, b in keep]
    for day in (1, 2):
        s = T0 + 86400 * (day - 1)
        st = Stream([p.slice(s, s + 86400 - 1 / fs) for p in parts])
        st = Stream([p for p in st if p.stats.npts > 1])
        if st:
            st.write(str(d / f"SY.AAA.00.HHZ.D.2025.{day:03d}"), format="MSEED")


def _run(tmp_path, x, fs, keep=None, **config):
    from msnoise.project import MSNoiseProject
    _sds(tmp_path / "sds", x, fs, keep)
    p = MSNoiseProject.create(
        tmp_path / "p", tmp_path / "sds", stations={"SY.AAA": (6.0, 50.5)}, overwrite=True,
        startdate="2025-01-01", enddate="2025-01-02",
        config={"psd.psd_components": "Z", "psd.psd_response": "counts",
                "preprocess.cc_sampling_rate": "10", "preprocess.preprocess_lowpass": "4",
                "preprocess.preprocess_components": "Z", **config})
    p.run_workflow("--no-check", "--from", "psd", "--until", "psd_rms")
    f = glob.glob(f"{p.project_dir}/OUTPUT/**/psd_rms_1/_output/SY.AAA.00.HHZ/*.nc", recursive=True)
    assert len(f) == 2                                     # one file per day
    return xr.concat([xr.open_dataset(x).load() for x in sorted(f)], dim="times")


def test_every_window_of_the_day_and_no_zeros_in_gaps(tmp_path):
    """23:30-00:30 was lost every day, and gaps gave windows with RMS 0."""
    fs = 10.0
    x = 1000 * np.random.default_rng(0).standard_normal(int(2 * 86400 * fs))
    out = _run(tmp_path, x, fs, keep=[(0, 86400 + 10.5 * 3600), (86400 + 15 * 3600, 2 * 86400)],
               **{"psd_rms.psd_rms_frequency_ranges": "[(1.0, 3.0)]"})
    t = out.times.values.astype("datetime64[m]")
    first = t < np.datetime64("2025-01-02")
    assert first.sum() == 24                              # a full day: 24 windows
    assert str(t[0])[11:16] == "00:00" and str(t[first][-1])[11:16] == "23:00"
    second = t[~first]
    assert len(second) == 10 + 9                          # none in the outage
    r = out.RMS.values
    assert np.nanmin(r) > 0.8 * np.nanmedian(r)


def test_rms_band_stops_below_nyquist_and_interpolates_its_edges():
    per = 2.0 ** np.arange(-4.2, 4, 0.125)                # coarse bins
    acc = xr.Dataset({"PSD": (("times", "periods"), np.full((2, per.size), -120.0))},
                     coords={"times": [0, 1], "periods": per})
    flat = 10 ** (-120 / 10)
    full = psd_df_rms(acc, [(1.0, 5.0)], "ACC").RMS.values
    assert full == pytest.approx(np.sqrt(flat * 4.0), rel=1e-3)      # exact edges
    # 20 Hz data: divided by the anti-alias filter, the top of the PSD explodes
    acc["PSD"] = acc.PSD.where(1 / acc.periods < 9, -40.0)
    acc.attrs["sampling_rate"] = 20.0
    assert psd_top_frequency(acc) == PSD_NYQUIST_SHARE * 10
    r = psd_df_rms(acc, [(4.0, 14.0), (8.5, 14.0)], "ACC")
    assert list(r.bands.values) == ["4.0-14.0"]           # nothing usable above 8 Hz
    assert r.RMS.values[:, 0] == pytest.approx(np.sqrt(flat * 4.0), rel=1e-3)


def test_windows_keep_one_grid_across_gaps():
    """Z, E, N with different gaps must share their windows (H/V)."""
    from msnoise.s20_psd_compute import whole_windows
    fs = 2.0
    tr = Trace(np.zeros(int(2 * 86400 * fs)), header=dict(sampling_rate=fs, starttime=T0))
    day = T0 + 86400
    st = Stream([tr.slice(T0, day + 5000), tr.slice(day + 5010, T0 + 2 * 86400)])
    got = [round(w.stats.starttime - day) for w in whole_windows(st, day, 3600.0, 0.0)]
    assert got == [3600 * k for k in range(24) if k != 1]
    assert len(whole_windows(Stream([tr]), T0, 3600.0, 0.5)) == 48
