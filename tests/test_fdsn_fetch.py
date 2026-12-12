"""FDSN fetching with fake clients: retries, errors, bulk request, raw cache."""
import types

import numpy as np
import pytest
from obspy import Stream, Trace, UTCDateTime

import msnoise.core.fdsn as fdsn


class FakeClient:
    """``get_waveforms_bulk`` raising the queued errors, then returning *st*."""
    def __init__(self, errors=(), st=None):
        self.errors, self.st, self.calls = list(errors), st or Stream(), []

    def get_waveforms_bulk(self, bulk):
        self.calls.append(bulk)
        if self.errors:
            raise self.errors.pop(0)
        return self.st


@pytest.fixture(autouse=True)
def _no_sleep(monkeypatch):
    monkeypatch.setattr(fdsn.time, "sleep", lambda s: None)


def test_bulk_retries_then_succeeds():
    st = Stream([Trace(np.zeros(10))])
    c = FakeClient([RuntimeError("HTTP 500")], st)
    assert fdsn.fetch_waveforms_bulk(c, [("XX",)], retries=3) is st
    assert len(c.calls) == 2


def test_bulk_errors():
    from obspy.clients.fdsn.header import FDSNNoDataException
    with pytest.raises(FDSNNoDataException):
        fdsn.fetch_waveforms_bulk(FakeClient([FDSNNoDataException("none")]), [])
    c = FakeClient([RuntimeError("401 Unauthorized")])
    with pytest.raises(RuntimeError):                 # auth: no retry
        fdsn.fetch_waveforms_bulk(c, [], retries=3)
    assert len(c.calls) == 1
    with pytest.raises(fdsn.FDSNConnectionError):
        fdsn.fetch_waveforms_bulk(FakeClient([RuntimeError("timed out")] * 2), [],
                                  retries=2)
    with pytest.raises(RuntimeError):     # server error after retries: raised
        fdsn.fetch_waveforms_bulk(FakeClient([RuntimeError("HTTP 500")] * 2), [],
                                  retries=2)


def test_build_client(monkeypatch):
    import obspy.clients.fdsn as ofdsn
    made = []
    monkeypatch.setattr(ofdsn, "Client", lambda url, **kw: made.append(("fdsn", url, kw)))
    monkeypatch.setattr(ofdsn, "RoutingClient",
                        lambda url, **kw: made.append(("eida", url, kw)))
    monkeypatch.setenv("TEST_FDSN_USER", "u")
    monkeypatch.setenv("TEST_FDSN_PASSWORD", "p")
    ds = types.SimpleNamespace(uri="fdsn:///https://x.org", auth_env="TEST")
    fdsn.build_client(ds)
    ds.uri = "eida://eida-federator"
    fdsn.build_client(ds)
    assert made[0] == ("fdsn", "https://x.org", {"user": "u", "password": "p"})
    assert made[1] == ("eida", "eida-federator", {})
    ds.uri = "/data/SDS"
    with pytest.raises(ValueError):
        fdsn.build_client(ds)


def test_fetch_raw_waveforms_bulk_and_cache(project, tmp_path):
    from msnoise.core.stations import get_station
    from msnoise.msnoise_table_def import DataSource
    db = project
    ds = DataSource(name="es", uri="fdsn://https://x.org", data_structure="SDS",
                    auth_env="MSNOISE", network_code="*", channels="*")
    db.add(ds)
    db.commit()
    sta = get_station(db, "XX", "AAA")
    sta.data_source_id = ds.ref
    sta.used_channel_names = "HHE,HHZ"
    db.commit()
    tr = Trace(np.arange(100.0), header=dict(network="XX", station="AAA",
                                             channel="HHZ", sampling_rate=1.0))
    client = FakeClient(st=Stream([tr]))
    params = types.SimpleNamespace(
        global_=types.SimpleNamespace(fdsn_keep_raw=True, fdsn_retries=2, fdsn_bulk_channels=0,
                                      output_folder=str(tmp_path / "OUT")),
        step_name="preprocess_1")
    jobs = [types.SimpleNamespace(pair="XX.AAA.--")]
    out = fdsn.fetch_raw_waveforms(db, jobs, "2020-01-01", params, client=client)
    assert len(out) == 1
    t1 = UTCDateTime("2020-01-01")
    assert client.calls[0] == [("XX", "AAA", "", c, t1, t1 + 86400)
                               for c in ("HHE", "HHZ")]
    assert (tmp_path / "OUT/preprocess_1/_output/raw/2020-01-01/XX.AAA..HHZ.mseed").is_file()
    # only the wanted components are requested (a Z-only project fetched
    # and preprocessed every channel)
    client = FakeClient(st=Stream([tr]))
    fdsn.fetch_raw_waveforms(db, jobs, "2020-01-01", params, client=client,
                             components="Z")
    assert client.calls[0] == [("XX", "AAA", "", "HHZ", t1, t1 + 86400)]
    sta.used_channel_names = ""
    db.commit()
    client = FakeClient(st=Stream([tr]))
    fdsn.fetch_raw_waveforms(db, jobs, "2020-01-01", params, client=client,
                             components=["E", "Z"])
    assert client.calls[0] == [("XX", "AAA", "", "??" + c, t1, t1 + 86400)
                               for c in ("E", "Z")]
    sta.used_channel_names = "HHE,HHZ"
    db.commit()
    client = FakeClient([RuntimeError("403 Forbidden")])
    with pytest.raises(RuntimeError):     # logged, then the batch fails
        fdsn.fetch_raw_waveforms(db, jobs, "2020-01-01", params, client=client)
    # fdsn_bulk_channels: the channels are fetched in several requests; a
    # part with no data does not drop the others
    from obspy.clients.fdsn.header import FDSNNoDataException
    params.global_.fdsn_bulk_channels = 1
    params.global_.fdsn_keep_raw = False
    client = FakeClient([FDSNNoDataException("none")], st=Stream([tr]))
    out = fdsn.fetch_raw_waveforms(db, jobs, "2020-01-01", params, client=client)
    assert [len(c) for c in client.calls] == [1, 1] and len(out) == 1
