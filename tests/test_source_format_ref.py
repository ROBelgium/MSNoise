"""Data source archive_format reaches preprocessing; xr_get_ref(ignore_network)
uses each station's own location code."""
import types

import numpy as np
import xarray as xr
from obspy import Stream


def test_preprocess_reads_with_the_data_source_format(monkeypatch):
    import msnoise.core.preprocessing as P
    import msnoise.core.stations as S
    seen = []
    da = types.SimpleNamespace(sta="AAA", chan="HHZ", data_source_id=7, path="p", file="f")
    monkeypatch.setattr(P, "connect", lambda: types.SimpleNamespace(close=lambda: None))
    monkeypatch.setattr(P, "get_data_availability", lambda *a, **k: [da])
    monkeypatch.setattr(P, "get_waveform_path", lambda db, f: "/x/f")
    monkeypatch.setattr(S, "get_data_source",
                        lambda db, id=None, name=None: types.SimpleNamespace(archive_format="SAC"))
    monkeypatch.setattr(P, "read", lambda fn, **k: seen.append(k.get("format")) or Stream())
    P.preprocess(["XX.AAA.00"], ["Z"], "2020-01-01", types.SimpleNamespace())
    assert seen == ["SAC"]


def test_get_ref_ignore_network_uses_station2_location(tmp_path):
    from msnoise.core.io import xr_get_ref
    taxis = np.linspace(-1, 1, 5)
    d = tmp_path / "lin" / "_output" / "REF" / "ZZ"
    d.mkdir(parents=True)
    xr.Dataset({"REF": (("taxis",), np.ones(5))}, coords={"taxis": taxis}).to_netcdf(
        d / "AA.STA1.00_AA.STA2.10.nc")
    ref = xr_get_ref(str(tmp_path), ["lin"], "BB.STA1.00", "BB.STA2.10", "ZZ", taxis,
                     ignore_network=True)
    assert ref.values.size == 5
