"""S3 data source: URI parsing, key templates, bulk fetch (HTTP mocked)."""
import io

import numpy as np
import pytest
from obspy import Stream, Trace, UTCDateTime
from obspy.clients.fdsn.header import FDSNNoDataException

from msnoise.core.fdsn import build_client, is_remote_source, parse_datasource_scheme
from msnoise.core.s3 import PRESETS, S3Client, parse_s3_uri


def _mseed(net, sta, loc, chans, t0, seconds=86400, sr=1.0):
    st = Stream([Trace(np.arange(int(seconds * sr), dtype="int32"),
                       header={"network": net, "station": sta, "location": loc,
                               "channel": c, "starttime": t0, "sampling_rate": sr})
                 for c in chans])
    buf = io.BytesIO()
    st.write(buf, format="MSEED")
    return buf.getvalue()


def test_scheme():
    assert parse_datasource_scheme("s3://earthscope") == "s3"
    assert is_remote_source("s3://scedc")


def test_presets_and_custom():
    base, tpl = parse_s3_uri("s3://earthscope")
    assert base.startswith("https://earthscope-geophysical-data")
    assert tpl == PRESETS["earthscope"][2]
    base, tpl = parse_s3_uri("s3://https://s3.gfz.de/gc.cx?layout=sds")
    assert base == "https://s3.gfz.de/gc.cx"
    assert tpl.startswith("{year}/{net}/{sta}/")
    with pytest.raises(ValueError):
        parse_s3_uri("s3://nope")
    with pytest.raises(ValueError):
        parse_s3_uri("s3://https://host/bucket")


def test_keys():
    d = UTCDateTime("2020-01-05")
    assert S3Client("s3://earthscope").keys_for("AK", "BPAW", "", "BHZ", d) == \
        ["miniseed/AK/2020/005/BPAW.AK.2020.005"]
    assert S3Client("s3://scedc").keys_for("CI", "PAS", "", "BHZ", d) == \
        ["continuous_waveforms/2020/2020_005/CIPAS__BHZ___2020005.ms"]


def test_wildcard_lists(monkeypatch):
    c = S3Client("s3://ncedc")
    seen = {}

    def fake_list(prefix):
        seen["prefix"] = prefix
        return [prefix + f"{ch}.00.D.2020.001" for ch in ("BHZ", "BHN", "HHZ")]
    monkeypatch.setattr(c, "list", fake_list)
    keys = c.keys_for("BK", "BARR", "00", "BH?", UTCDateTime("2020-01-01"))
    assert seen["prefix"] == "continuous_waveforms/BK/2020/2020.001/BARR.BK."
    assert sorted(k.rsplit("/", 1)[1].split(".")[2] for k in keys) == ["BHN", "BHZ"]


def test_bulk_station_day_once_and_midnight(monkeypatch):
    c = S3Client("s3://earthscope")
    calls = []

    def fake_get(key):
        calls.append(key)
        doy = int(key.rsplit(".", 1)[1])
        return _mseed("IU", "KBS", "00", ["BHZ", "BHN", "BHE"],
                      UTCDateTime(2016, julday=doy))
    monkeypatch.setattr(c, "get", fake_get)
    t1, t2 = UTCDateTime("2016-06-08T23:00"), UTCDateTime("2016-06-09T01:00")
    st = c.get_waveforms_bulk([("IU", "KBS", "00", ch, t1, t2) for ch in ("BHZ", "BHN")])
    assert sorted(calls) == ["miniseed/IU/2016/160/KBS.IU.2016.160",
                             "miniseed/IU/2016/161/KBS.IU.2016.161"]
    st.merge()        # one trace per day file, contiguous across midnight
    assert sorted(tr.stats.channel for tr in st) == ["BHN", "BHZ"]
    for tr in st:
        assert tr.stats.starttime == t1 and tr.stats.endtime == t2


def test_bulk_jittered_rates_no_merge(monkeypatch):
    """Records with jittered sampling rates must not raise (no merge)."""
    c = S3Client("s3://earthscope")
    t0 = UTCDateTime("2021-01-01")
    files = {1: _mseed("AK", "C26K", "", ["BHE"], t0, sr=50.0),
             2: _mseed("AK", "C26K", "", ["BHE"], t0 + 86400, sr=49.9999885559082)}
    monkeypatch.setattr(c, "get", lambda key: files[int(key.rsplit(".", 1)[1])])
    t1, t2 = t0 + 86400 - 3600, t0 + 86400 + 3600     # across midnight
    st = c.get_waveforms_bulk([("AK", "C26K", "", "BHE", t1, t2),
                               ("AK", "C26K", "", "BH?", t1, t2)])
    assert len(st) == 2       # one segment per day file; BH? duplicates dropped


def test_no_data(monkeypatch):
    c = S3Client("s3://earthscope")
    monkeypatch.setattr(c, "get", lambda key: None)
    d = UTCDateTime("2020-01-01")
    with pytest.raises(FDSNNoDataException):
        c.get_waveforms_bulk([("AK", "XXX", "", "BHZ", d, d + 3600)])


def test_build_client():
    class DS:
        uri = "s3://earthscope"
        auth_env = None
    assert isinstance(build_client(DS()), S3Client)
