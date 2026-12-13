"""utils download asks only for the channels of the preprocessed components."""
from msnoise.core import fdsn
from msnoise.core.config import update_config
from msnoise.core.stations import add_data_source
from msnoise.msnoise_table_def import Station, declare_tables


def test_channel_union_follows_preprocess_components(project, monkeypatch, tmp_path):
    ds = add_data_source(project, "remote", uri="fdsn://http://example.org")
    for s in project.query(Station):
        s.used_location_codes = "00"
        s.used_channel_names = "HHE,HHN,HHZ,HDF"
        s.data_source_id = ds.ref
    update_config(project, "preprocess_components", "Z", category="preprocess", set_number=1)
    project.commit()
    seen = {}

    class FakeMDL:
        def __init__(self, providers):
            pass

        def download(self, domain, restr, **kw):
            seen["channel"] = restr.channel
            seen["threads"] = kw.get("threads_per_client")

    import obspy.clients.fdsn.mass_downloader as md
    monkeypatch.setattr(md, "MassDownloader", FakeMDL)
    monkeypatch.setattr(fdsn, "build_client", lambda ds: None)
    fdsn.mass_download(project, declare_tables(), sds_root=tmp_path / "SDS")
    assert seen["channel"] == "HHZ" and seen["threads"] == 3
    fdsn.mass_download(project, declare_tables(), sds_root=tmp_path / "SDS", connections=6)
    assert seen["threads"] == 6
