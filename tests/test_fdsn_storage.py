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


def test_download_prints_next_steps(project, tmp_path, monkeypatch):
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
    assert f"msnoise datasource add local --uri {tmp_path / 'DL'}" in out
    assert 'msnoise station set "XX.AAA,XX.BBB" source=local' in out
    assert "msnoise scan-archive --init" in out
