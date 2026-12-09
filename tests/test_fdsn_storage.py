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
