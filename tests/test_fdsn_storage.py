"""MassDownloader StationXML storage callback (called with 5 arguments)."""
from obspy import UTCDateTime
from obspy.clients.fdsn.mass_downloader.utils import get_stationxml_filename


def test_stationxml_storage(tmp_path):
    from msnoise.core.fdsn import _stationxml_storage
    fn = _stationxml_storage(tmp_path)
    t0, t1 = UTCDateTime(2015, 1, 1), UTCDateTime(2015, 1, 2)
    chans = [("", "MHZ")]
    path = get_stationxml_filename(fn, "OO", "AXAS1", chans, t0, t1)
    assert path == str(tmp_path / "OO.AXAS1.xml")
    (tmp_path / "OO.AXAS1.xml").write_text("<x/>")
    kept = get_stationxml_filename(fn, "OO", "AXAS1", chans, t0, t1)
    assert kept["missing_channels"] == [] and kept["available_channels"] == chans


def test_download_assigns_stations_to_archive(project, tmp_path, monkeypatch):
    from click.testing import CliRunner
    from msnoise.msnoise_table_def import DataSource, Station
    from msnoise.scripts.msnoise import cli
    import msnoise.core.fdsn as fdsn
    db = project
    remote = DataSource(name="es", uri="fdsn://https://service.earthscope.org",
                        data_structure="SDS", auth_env="MSNOISE",
                        network_code="*", channels="*")
    db.add(remote)
    db.commit()
    for s in db.query(Station):
        s.data_source_id = remote.ref
    db.commit()
    monkeypatch.setattr(fdsn, "mass_download", lambda *a, **k: tmp_path / "DL")
    out = CliRunner().invoke(cli, ["utils", "download"], obj={}).output
    db.expire_all()
    ds = db.query(DataSource).filter_by(name="local2").one()   # "local" exists
    assert ds.uri == str(tmp_path / "DL")
    assert {s.data_source_id for s in db.query(Station)} == {ds.ref}
    assert "2 station(s) now read from 'local2'" in out
    # second download: already assigned, nothing to say or change
    out = CliRunner().invoke(cli, ["utils", "download"], obj={}).output
    assert "now read from" not in out
    # -c is passed on as the connections per data source
    seen = {}
    monkeypatch.setattr(fdsn, "mass_download",
                        lambda *a, **k: seen.update(k) or tmp_path / "DL")
    CliRunner().invoke(cli, ["utils", "download", "-c", "6"], obj={})
    assert seen["connections"] == 6
