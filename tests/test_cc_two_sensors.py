"""CC step on synthetic SDS files: two location codes of one station are two
sensors, and partial windows are correlated only when they start together."""
import glob
import os

import numpy as np
import pytest
import xarray as xr
from obspy import Stream, Trace, UTCDateTime

FS, T0 = 20.0, UTCDateTime("2025-01-01")


def _noise(rng, n):
    f = np.fft.rfftfreq(n, 1 / FS)
    return np.fft.irfft(np.fft.rfft(rng.standard_normal(n)) * ((f > 0.1) & (f < 4)), n)


def _sds(root, traces):
    by_file = {}
    for sta, loc, x, start in traces:
        tr = Trace((x * 1e5).astype(np.int32), header=dict(
            network="SY", station=sta, location=loc, channel="HHZ", sampling_rate=FS,
            starttime=T0 + start))
        by_file.setdefault((sta, loc), []).append(tr)
    for (sta, loc), trs in by_file.items():
        d = root / "2025" / "SY" / sta / "HHZ.D"
        d.mkdir(parents=True, exist_ok=True)
        Stream(trs).write(str(d / f"SY.{sta}.{loc}.HHZ.D.2025.001"), format="MSEED")


def _peak_lags(tmp_path, traces, stations, **config):
    """Lag (s) of the largest |CCF| per pair and window."""
    from msnoise.project import MSNoiseProject
    _sds(tmp_path / "sds", traces)
    p = MSNoiseProject.create(
        tmp_path / "p", tmp_path / "sds", stations=stations, overwrite=True,
        startdate="2025-01-01", enddate="2025-01-01",
        config={"cc.keep_all": "Y", "cc.components_to_compute": "ZZ",
                "preprocess.preprocess_components": "Z", **config})
    p.run_workflow("--until", "cc")
    out = {}
    for f in glob.glob(f"{p.project_dir}/OUTPUT/**/all/ZZ/*/2025-01-01.nc", recursive=True):
        with xr.open_dataset(f) as ds:
            c = ds.CCF.load()
        out[os.path.basename(os.path.dirname(f))] = c.taxis.values[np.abs(c.values).argmax(axis=1)]
    return out


def test_two_location_codes_keep_their_cross_correlation(tmp_path):
    rng = np.random.default_rng(0)
    n = int(2 * 3600 * FS)
    x = _noise(rng, n + 200)
    # the wave reaches 00, then 10 two seconds later; a common in-phase hum
    hum = 1.5 * np.sin(2 * np.pi * 0.6 * np.arange(n) / FS)
    traces = [("AAA", "00", x[100:100 + n] + hum, 0),
              ("AAA", "10", x[100 - 40:100 - 40 + n] + hum, 0)]
    lags = _peak_lags(tmp_path, traces, {"SY.AAA": (6.0, 50.5)},
                      **{"filter.AC": "Y", "cc.components_to_compute_single_station": "ZZ"})
    assert "SY.AAA.00_SY.AAA.10" in lags
    assert lags["SY.AAA.00_SY.AAA.10"] == pytest.approx(2.0, abs=0.051)
    assert lags["SY.AAA.00_SY.AAA.00"] == pytest.approx(0.0, abs=0.051)   # AC untouched


def test_partial_windows_of_equal_length_but_other_start(tmp_path):
    """A stops 60 s before the end of a window, B starts 60 s after its
    start: same number of samples, not the same times."""
    rng = np.random.default_rng(1)
    n = int(2 * 3600 * FS)
    x = _noise(rng, n + 200)
    a, b = x[100:100 + n], x[100 - 60:100 - 60 + n]       # B 3 s later
    w, cut = int(1800 * FS), int(60 * FS)
    traces = [("AAA", "00", a[:2 * w - cut], 0), ("AAA", "00", a[2 * w:], 3600),
              ("BBB", "00", b[:w], 0), ("BBB", "00", b[w + cut:], 1860)]
    lags = _peak_lags(tmp_path, traces, {"SY.AAA": (6.0, 50.5), "SY.BBB": (6.1, 50.5)})
    got = lags["SY.AAA.00_SY.BBB.00"]
    assert len(got) >= 3
    np.testing.assert_allclose(got, 3.0, atol=0.051)
