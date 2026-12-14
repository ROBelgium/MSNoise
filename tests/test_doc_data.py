"""Doc data (msnoise.demo.data.fetch_doc_data), offline: the release is mocked."""
import io
import os
import tarfile
import warnings

import pytest

from msnoise.demo import data as D


def _tar(path, members):
    with tarfile.open(path, "w") as t:
        for name, payload in members.items():
            info = tarfile.TarInfo(name)
            info.size = len(payload)
            t.addfile(info, io.BytesIO(payload))


@pytest.fixture
def release(tmp_path, monkeypatch):
    assets = {}
    rc = tmp_path / "ridgecrest_CI.JRC2_BHZ_2019.tar"
    _tar(rc, {"2019/CI/JRC2/BHZ.D/CI.JRC2..BHZ.D.2019.171": b"x" * 10})
    assets[rc.name] = str(rc)
    mrp = tmp_path / "mrp__2016_Taira_Lassen__level_dvv_b98b53d75d7d.tar.zst"
    mrp.write_bytes(b"zst")
    assets[mrp.name] = str(mrp)
    monkeypatch.setattr(D, "_doc_files", lambda: {k: "0" * 64 for k in assets})
    monkeypatch.setattr(D, "_doc_asset", lambda name, files: assets[name])
    return assets


def test_fetch_doc_data_ridgecrest_and_mrp(tmp_path, release):
    sds = D.fetch_doc_data("ridgecrest", str(tmp_path / "SDS"))
    f = os.path.join(sds, "2019/CI/JRC2/BHZ.D/CI.JRC2..BHZ.D.2019.171")
    assert os.path.getsize(f) == 10
    cache = D.fetch_doc_data("mrp", str(tmp_path / "mrp"))
    assert os.path.exists(os.path.join(cache, "2016_Taira_Lassen",
                                       "level_dvv_b98b53d75d7d.tar.zst"))
    with pytest.raises(ValueError):
        D.fetch_doc_data("nope")


def test_fetch_ridgecrest_uses_doc_data_inside_and_falls_back(tmp_path, release, monkeypatch):
    sds = str(tmp_path / "SDS")
    calls = []
    monkeypatch.setattr(D, "fetch_doc_data", lambda name, dest=None: calls.append(dest))
    # inside the doc data: no data-centre client for days already on disk
    os.makedirs(f"{sds}/2019/CI/JRC2/BHZ.D", exist_ok=True)
    open(f"{sds}/2019/CI/JRC2/BHZ.D/CI.JRC2..BHZ.D.2019.171", "w").close()
    D.fetch_ridgecrest("2019-06-20", "2019-06-20", stations=["CI.JRC2"], sds=sds)
    assert calls == [sds]
    # outside (other channel): no doc data; "doc" refuses
    with pytest.raises(ValueError):
        D.fetch_ridgecrest("2019-06-20", "2019-06-20", stations=["CI.JRC2"], sds=sds,
                           channel="BHN", source="doc")

    def boom(name, dest=None):
        raise OSError("offline")
    monkeypatch.setattr(D, "fetch_doc_data", boom)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        D.fetch_ridgecrest("2019-06-20", "2019-06-20", stations=["CI.JRC2"], sds=sds)
    assert any("documentation data not available" in str(x.message) for x in w)
    with pytest.raises(OSError):
        D.fetch_ridgecrest("2019-06-20", "2019-06-20", stations=["CI.JRC2"], sds=sds,
                           source="doc")
